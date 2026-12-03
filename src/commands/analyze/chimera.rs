//! `analyze chimera`: which of the reported sequences are chimeras.
//!
//! While the fragments of a well are amplified, a copy that was left
//! unfinished can be finished on another fragment. The result starts like
//! one sequence of the well and ends like another: a chimera. It is made
//! in the well, from two sequences that are there, and in small amounts.
//!
//! That gives the three questions asked here of every sequence:
//!
//! 1. Is it, in a donor, the start of one sequence with more reads joined
//!    to the end of another, with a stretch between them where the two
//!    are alike (the place where the copying can have changed over)? The
//!    two may be of any gene.
//! 2. Do all donors that have the sequence also have two such sequences?
//!    A donor that has it without them shows that it exists on its own.
//! 3. How many reads does it have beside the rarer of the two? A chimera
//!    has a small share; an allele has about as many as other alleles.
//!
//! Every sequence gets one answer, `yes`, `no` or `unclear`, with the
//! numbers behind it and a sentence that says why. A sequence that
//! exists on its own in some donors can still be a chimera in others, so
//! every row also says what holds in its donor.

use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;

use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_tsv, write_tsv_gz};

#[derive(Debug, Clone)]
pub struct ChimeraParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Bases that the two sequences must have in common where they join.
    pub min_overlap: usize,
    /// A chimera has at most this share of the reads of the rarer of its
    /// two sequences; with twice the share or more it is none.
    pub max_parent_ratio: f64,
}

/// The columns the command adds, in the order of the table.
pub const COLUMNS: [&str; 9] = [
    "chimera",
    "chimera_reason",
    "chimera_in_donor",
    "chimera_start",
    "chimera_end",
    "chimera_overlap",
    "chimera_donors",
    "chimera_other_donors",
    "chimera_parent_ratio",
];

/// A sequence of a donor, as the table reports it.
#[derive(Debug, Clone)]
pub struct Reported<'a> {
    pub name: &'a str,
    pub sequence: &'a [u8],
    pub reads: i64,
}

/// The two sequences a third could be joined from, in one donor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Parents {
    /// The sequence it starts like and the one it ends like, as numbers
    /// in the list of the donor.
    pub start: usize,
    pub end: usize,
    /// The bases where it is like both: the stretch in which the join lies.
    pub overlap: usize,
}

fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

fn common_suffix(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(x, y)| x == y)
        .count()
}

/// The two sequences of a donor that sequence `of` could be joined from:
/// both have more reads, it starts like the one and ends like the other,
/// and the two stretches share at least `min_overlap` bases. Of several
/// pairs, the one with the longest shared stretch. `None` when there is
/// no such pair.
pub fn parents_of(donor: &[Reported<'_>], of: usize, min_overlap: usize) -> Option<Parents> {
    let own = &donor[of];
    let length = own.sequence.len();
    // How far each sequence with more reads fits from the start, and from
    // the end. One that fits all the way holds the sequence whole: that
    // is no join.
    let mut from_start: Vec<(usize, usize)> = Vec::new();
    let mut from_end: Vec<(usize, usize)> = Vec::new();
    for (number, other) in donor.iter().enumerate() {
        if number == of || other.reads <= own.reads || other.sequence == own.sequence {
            continue;
        }
        let prefix = common_prefix(own.sequence, other.sequence);
        let suffix = common_suffix(own.sequence, other.sequence);
        if prefix < length {
            from_start.push((prefix, number));
        }
        if suffix < length {
            from_end.push((suffix, number));
        }
    }
    // Longest first; among equals the one with more reads.
    let order = |list: &mut Vec<(usize, usize)>| {
        list.sort_by_key(|&(fit, number)| (std::cmp::Reverse(fit), -donor[number].reads, number))
    };
    order(&mut from_start);
    order(&mut from_end);
    let mut best: Option<Parents> = None;
    // The best pair is among the two longest of either side: the longest
    // of both, unless that is one and the same sequence.
    for &(prefix, start) in from_start.iter().take(2) {
        for &(suffix, end) in from_end.iter().take(2) {
            if start == end || prefix + suffix < length + min_overlap {
                continue;
            }
            let overlap = prefix + suffix - length;
            if best.is_none_or(|held| overlap > held.overlap) {
                best = Some(Parents {
                    start,
                    end,
                    overlap,
                });
            }
        }
    }
    best
}

/// The answer for a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Answer {
    Yes,
    No,
    Unclear,
}

impl Answer {
    pub fn label(self) -> &'static str {
        match self {
            Answer::Yes => "yes",
            Answer::No => "no",
            Answer::Unclear => "unclear",
        }
    }
}

/// What the plate shows of one sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Verdict {
    pub answer: Answer,
    pub reason: String,
    /// The two sequences it could be joined from in most donors, by name.
    pub parents: Option<(String, String)>,
    /// The shared stretch of that pair, where it is longest.
    pub overlap: Option<usize>,
    /// Donors in which it could be a chimera of two sequences with more
    /// reads, and donors that have it without such two.
    pub donors: usize,
    pub other_donors: usize,
    /// Its reads beside those of the rarer of the two: the median over
    /// the donors in which it could be a chimera.
    pub parent_ratio: Option<f64>,
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    Some(if values.len() % 2 == 1 {
        values[middle]
    } else {
        (values[middle - 1] + values[middle]) / 2.0
    })
}

fn donors(count: usize) -> String {
    format!("{count} donor{}", if count == 1 { "" } else { "s" })
}

fn percent(share: f64) -> String {
    let percent = 100.0 * share;
    if percent >= 10.0 {
        format!("{percent:.0} %")
    } else {
        format!("{percent:.1} %")
    }
}

/// Judge a sequence from what was found in its donors. `joined` holds,
/// for every donor in which it could be a chimera, the names of the two
/// sequences, their shared stretch, and its reads beside those of the
/// rarer of the two; `alone` is the number of donors that have it
/// without two such sequences.
pub fn judge(joined: &[(String, String, usize, f64)], alone: usize, max_ratio: f64) -> Verdict {
    if joined.is_empty() {
        return Verdict {
            answer: Answer::No,
            reason: "In no donor is it the start of one sequence with more reads joined to the end of another.".to_string(),
            parents: None,
            overlap: None,
            donors: 0,
            other_donors: alone,
            parent_ratio: None,
        };
    }
    // The pair found in most donors names it.
    let mut pairs: BTreeMap<(&str, &str), (usize, usize)> = BTreeMap::new();
    for (start, end, overlap, _) in joined {
        let entry = pairs.entry((start, end)).or_default();
        entry.0 += 1;
        entry.1 = entry.1.max(*overlap);
    }
    let (&(start, end), &(_, overlap)) = pairs
        .iter()
        .max_by_key(|(names, (count, _))| (*count, std::cmp::Reverse(**names)))
        .expect("joined is not empty");
    let mut ratios: Vec<f64> = joined.iter().map(|(_, _, _, ratio)| *ratio).collect();
    let ratio = median(&mut ratios).expect("joined is not empty");
    let all = joined.len() + alone;
    let two = format!("{start} and {end}");
    let (answer, reason) = if alone > 0 {
        (
            Answer::No,
            format!(
                "{} of its {} have it without two sequences with more reads that it could be joined from. A chimera is made from two sequences in the same well, so it exists on its own. In the other {} it could be joined from {two}; whether it is one there is in the column chimera_in_donor.",
                alone,
                donors(all),
                donors(joined.len())
            ),
        )
    } else if ratio >= 2.0 * max_ratio {
        (
            Answer::No,
            format!(
                "It could be joined from {two}, which have more reads in {}, but it has {} of the reads of the rarer of the two (the median). That is as much as an allele has, and more than a chimera reaches.",
                if all == 1 { "its donor".to_string() } else { format!("all its {}", donors(all)) },
                percent(ratio)
            ),
        )
    } else if ratio <= max_ratio {
        (
            Answer::Yes,
            format!(
                "It starts like {start} and ends like {end}. Both are in {} with more reads, and it has {} of the reads of the rarer of the two (the median): the small share of a chimera.",
                if all == 1 { "its only donor".to_string() } else { format!("every one of its {}", donors(all)) },
                percent(ratio)
            ),
        )
    } else {
        (
            Answer::Unclear,
            format!(
                "It could be joined from {two}, which are in {} with more reads. It has {} of the reads of the rarer of the two (the median): more than a chimera usually reaches, fewer than an allele usually has.",
                if all == 1 { "its only donor".to_string() } else { format!("every one of its {}", donors(all)) },
                percent(ratio)
            ),
        )
    };
    Verdict {
        answer,
        reason,
        parents: Some((start.to_string(), end.to_string())),
        overlap: Some(overlap),
        donors: joined.len(),
        other_donors: alone,
        parent_ratio: Some(ratio),
    }
}

/// What holds for a sequence in one donor, from its reads beside the
/// rarer of the two it could be joined from there (`None` without two).
pub fn in_donor(ratio: Option<f64>, max_ratio: f64) -> Answer {
    match ratio {
        Some(ratio) if ratio <= max_ratio => Answer::Yes,
        Some(ratio) if ratio < 2.0 * max_ratio => Answer::Unclear,
        _ => Answer::No,
    }
}

/// Judge every sequence of a table of sequences per donor. Returns, for
/// every row, the verdict of its sequence and what holds in its donor.
pub fn judge_table(
    table: &Frame,
    min_overlap: usize,
    max_ratio: f64,
) -> Result<Vec<(Verdict, Answer)>> {
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(table
            .column(name)?
            .iter()
            .map(|value| {
                if value.is_missing() {
                    String::new()
                } else {
                    value.julia_string()
                }
            })
            .collect())
    };
    let cases = text("case")?;
    // A donor in two wells is two donors: results are kept per well.
    let wells = if table.has_column("well") {
        text("well")?
    } else {
        vec![String::new(); cases.len()]
    };
    let names = text("allele_name")?;
    let sequences: Vec<String> = text("sequence")?
        .into_iter()
        .map(|sequence| sequence.to_ascii_uppercase())
        .collect();
    let reads: Vec<i64> = text("count")?
        .iter()
        .map(|count| count.parse::<f64>().map_or(0, |count| count as i64))
        .collect();

    let mut rows_of_donor: BTreeMap<(&str, &str), Vec<usize>> = BTreeMap::new();
    for row in 0..table.nrows() {
        rows_of_donor
            .entry((wells[row].as_str(), cases[row].as_str()))
            .or_default()
            .push(row);
    }
    // Per sequence: the donors in which it could be a chimera, and the
    // number of those that have it without two such sequences.
    type Found = (Vec<(String, String, usize, f64)>, usize);
    let mut found: HashMap<&str, Found> = HashMap::new();
    let mut ratio_of_row: Vec<Option<f64>> = vec![None; table.nrows()];
    for rows in rows_of_donor.values() {
        let donor: Vec<Reported<'_>> = rows
            .iter()
            .map(|&row| Reported {
                name: &names[row],
                sequence: sequences[row].as_bytes(),
                reads: reads[row],
            })
            .collect();
        for (number, &row) in rows.iter().enumerate() {
            let entry = found.entry(sequences[row].as_str()).or_default();
            match parents_of(&donor, number, min_overlap) {
                Some(parents) => {
                    let (start, end) = (&donor[parents.start], &donor[parents.end]);
                    let rarer = start.reads.min(end.reads).max(1) as f64;
                    let ratio = donor[number].reads as f64 / rarer;
                    ratio_of_row[row] = Some(ratio);
                    entry.0.push((
                        start.name.to_string(),
                        end.name.to_string(),
                        parents.overlap,
                        ratio,
                    ));
                }
                None => entry.1 += 1,
            }
        }
    }
    let verdicts: HashMap<&str, Verdict> = found
        .iter()
        .map(|(sequence, (joined, alone))| (*sequence, judge(joined, *alone, max_ratio)))
        .collect();
    Ok(sequences
        .iter()
        .zip(&ratio_of_row)
        .map(|(sequence, ratio)| {
            (
                verdicts[sequence.as_str()].clone(),
                in_donor(*ratio, max_ratio),
            )
        })
        .collect())
}

/// Run the command: the table with the answer for every sequence.
pub fn run(params: &ChimeraParams) -> Result<()> {
    let needed = ["case", "allele_name", "sequence", "count"];
    inputs::check(&[Input::table(&params.input, "sequences per donor").columns(&needed)])?;
    inputs::check_output(&params.output, &[&params.input])?;
    info!(
        "Chimeras: which sequences were joined from two others while the fragments were amplified?"
    );
    let mut table = read_tsv(&params.input)?;
    let judged = judge_table(&table, params.min_overlap, params.max_parent_ratio)?;
    let here: Vec<Answer> = judged.iter().map(|(_, here)| *here).collect();
    let verdicts: Vec<Verdict> = judged.into_iter().map(|(verdict, _)| verdict).collect();

    let texts = |value: &dyn Fn(&Verdict) -> Option<String>| {
        Column::Str(verdicts.iter().map(value).collect())
    };
    let numbers = |value: &dyn Fn(&Verdict) -> Option<usize>| {
        Column::Int(
            verdicts
                .iter()
                .map(|verdict| value(verdict).map(|n| n as i64))
                .collect(),
        )
    };
    for name in COLUMNS {
        let column = match name {
            "chimera" => texts(&|v| Some(v.answer.label().to_string())),
            "chimera_reason" => texts(&|v| Some(v.reason.clone())),
            "chimera_in_donor" => {
                Column::Str(here.iter().map(|a| Some(a.label().to_string())).collect())
            }
            "chimera_start" => texts(&|v| v.parents.as_ref().map(|(start, _)| start.clone())),
            "chimera_end" => texts(&|v| v.parents.as_ref().map(|(_, end)| end.clone())),
            "chimera_overlap" => numbers(&|v| v.overlap),
            "chimera_donors" => numbers(&|v| Some(v.donors)),
            "chimera_other_donors" => numbers(&|v| Some(v.other_donors)),
            _ => Column::Float(
                verdicts
                    .iter()
                    .map(|v| v.parent_ratio.map(|ratio| round_digits(ratio, 4)))
                    .collect(),
            ),
        };
        table.set_column(name, column)?;
    }

    // One count per different sequence, not per row.
    let mut by_sequence: HashMap<String, Answer> = HashMap::new();
    let sequences = table.column("sequence")?;
    for (row, verdict) in verdicts.iter().enumerate() {
        by_sequence.insert(sequences.get(row).julia_string(), verdict.answer);
    }
    let count = |answer: Answer| by_sequence.values().filter(|held| **held == answer).count();
    info!(
        "{} different sequences: {} chimeras, {} unclear, {} that are none",
        by_sequence.len(),
        count(Answer::Yes),
        count(Answer::Unclear),
        count(Answer::No)
    );
    info!(
        "A chimera starts like one sequence with more reads in the donor and ends like another, with at least {} bases where the two are alike; no donor has it without two such sequences; and it has at most {} of the reads of the rarer of the two",
        params.min_overlap,
        percent(params.max_parent_ratio)
    );
    let output = always_gz(&params.output);
    write_tsv_gz(&output, &table)?;
    info!("Result saved in {}", output.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reported<'a>(name: &'a str, sequence: &'a str, reads: i64) -> Reported<'a> {
        Reported {
            name,
            sequence: sequence.as_bytes(),
            reads,
        }
    }

    // Two sequences that differ at bases 3 and 28 of 30, and the two
    // ways of joining them.
    const FIRST: &str = "ACGTACGTACGTACGTACGTACGTACGTAC";
    const SECOND: &str = "ACTTACGTACGTACGTACGTACGTACGAAC";
    const FIRST_THEN_SECOND: &str = "ACGTACGTACGTACGTACGTACGTACGAAC";

    #[test]
    fn a_join_needs_two_sequences_with_more_reads_and_a_shared_stretch() {
        let donor = [
            reported("A*01", FIRST, 500),
            reported("A*02", SECOND, 400),
            reported("A*01_S1", FIRST_THEN_SECOND, 20),
        ];
        // Like the first up to base 27, like the second from base 4 on:
        // 24 bases fit both.
        assert_eq!(
            parents_of(&donor, 2, 10),
            Some(Parents {
                start: 0,
                end: 1,
                overlap: 24
            })
        );
        // The two it is made of are no joins themselves.
        assert_eq!(parents_of(&donor, 0, 10), None);
        assert_eq!(parents_of(&donor, 1, 10), None);
        // A longer shared stretch than there is cannot be asked for.
        assert_eq!(parents_of(&donor, 2, 25), None);
        // With more reads than one of the two it is no join of them.
        let strong = [
            reported("A*01", FIRST, 500),
            reported("A*02", SECOND, 400),
            reported("A*01_S1", FIRST_THEN_SECOND, 450),
        ];
        assert_eq!(parents_of(&strong, 2, 10), None);
        // Without one of the two there is nothing to join.
        assert_eq!(
            parents_of(
                &donor[..1]
                    .iter()
                    .chain(&donor[2..])
                    .cloned()
                    .collect::<Vec<_>>(),
                1,
                10
            ),
            None
        );
    }

    #[test]
    fn the_two_may_be_of_different_genes_and_lengths() {
        // The start of one gene and the end of a longer one, alike over
        // twelve bases in the middle.
        let shared = "GGGTTTAAACCC";
        let one = format!("ACACACACAC{shared}TGTGTGTG");
        let other = format!("CTCTCTCTCTCTCT{shared}AGAGAGAGAG");
        let joined = format!("ACACACACAC{shared}AGAGAGAGAG");
        let donor = [
            reported("G1*01", &one, 300),
            reported("G2*01", &other, 200),
            reported("G1*01_S1", &joined, 9),
        ];
        assert_eq!(
            parents_of(&donor, 2, 10),
            Some(Parents {
                start: 0,
                end: 1,
                overlap: 12
            })
        );
    }

    fn joined(ratios: &[f64]) -> Vec<(String, String, usize, f64)> {
        ratios
            .iter()
            .map(|&ratio| ("A*01".to_string(), "A*02".to_string(), 24, ratio))
            .collect()
    }

    #[test]
    fn one_answer_from_where_it_is_found_and_how_much_there_is() {
        // Everywhere with its two, and a small share of them: a chimera.
        let chimera = judge(&joined(&[0.03, 0.05, 0.04]), 0, 0.25);
        assert_eq!(chimera.answer, Answer::Yes);
        assert_eq!(
            chimera.parents,
            Some(("A*01".to_string(), "A*02".to_string()))
        );
        assert_eq!((chimera.donors, chimera.other_donors), (3, 0));
        assert_eq!(chimera.parent_ratio, Some(0.04));
        assert!(
            chimera.reason.contains("every one of its 3 donors"),
            "{}",
            chimera.reason
        );
        // One donor has it without the two: it exists on its own.
        let alone = judge(&joined(&[0.03, 0.05]), 1, 0.25);
        assert_eq!(alone.answer, Answer::No);
        assert!(
            alone.reason.starts_with("1 of its 3 donors"),
            "{}",
            alone.reason
        );
        // As many reads as the two: an allele beside two others.
        assert_eq!(judge(&joined(&[0.8, 0.9]), 0, 0.25).answer, Answer::No);
        // Between the two amounts nothing is said.
        assert_eq!(judge(&joined(&[0.3, 0.4]), 0, 0.25).answer, Answer::Unclear);
        // Never a join: no chimera, and no two sequences to name.
        let never = judge(&[], 4, 0.25);
        assert_eq!(never.answer, Answer::No);
        assert_eq!((never.parents, never.parent_ratio), (None, None));
    }
}
