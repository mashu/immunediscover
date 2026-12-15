//! `analyze chimera`: which of the reported sequences are chimeras.
//!
//! While the fragments of a well are amplified, a copy that was left
//! unfinished can be finished on another fragment. The result starts like
//! one sequence of the well and ends like another: a chimera. It is made
//! in the well, from two sequences that are there, and in small amounts.
//!
//! That gives the four questions asked here of every sequence:
//!
//! 1. Is it, in a well, the start of one sequence with more reads joined
//!    to the end of another, with a stretch between them where the two
//!    are alike (the place where the copying can have changed over)? The
//!    two may be of any gene.
//! 2. Do all donors that have the sequence also have two such sequences?
//!    A donor that has it without them shows that it exists on its own.
//! 3. How many reads does it have beside the rarer of the two? A chimera
//!    has a small share; an allele has about as many as other alleles.
//! 4. Do its bases say chimera? Two alleles of a gene differ at few
//!    bases, so a sequence that is one base from an allele is also the
//!    start of that allele joined to the end of another that has the
//!    base. The model of CHMMera (see `chimera_hmm`) weighs a join of
//!    two sequences of the well against copying errors in one of them.
//!
//! Every sequence gets one answer, `yes`, `no` or `unclear`, with the
//! numbers behind it and a sentence that says why. A sequence that
//! exists on its own in some donors can still be a chimera in others, so
//! every row also says what holds in its well.
//!
//! The table is taken as wells with their sequences, every sequence of a
//! well once ([`super::chimera_plate`]). A donor is a `case`: one in two
//! wells is counted once.

use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;

use super::chimera_errors::MIN_COPIES;
use super::chimera_hmm::{chimera_probability, Mutation, BASE_MUTATION, PRIOR};
use super::chimera_plate::Plate;
use super::results::{self, Needs, COUNT, SEQUENCE, WELL};
use super::same_base;
use super::wells;
use crate::distance::differences_text;
use crate::error::Result;
use crate::frame::{round_digits, Column};
use crate::info;
use crate::io::index_sheet::{read_sheet, INDEX_COLUMNS};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;

#[derive(Debug, Clone)]
pub struct ChimeraParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Bases that the two sequences must have in common where they join.
    pub min_overlap: usize,
    /// A chimera has at most this share of the reads of the rarer of its
    /// two sequences; with twice the share or more it is none.
    pub max_parent_ratio: f64,
    /// A chimera has at least this probability of being one from its
    /// bases alone.
    pub min_probability: f64,
    /// Take the mutation rate of the model from the errors of the plate
    /// instead of estimating it per sequence as CHMMera does.
    pub error_rate_from_plate: bool,
    /// The index sheet of the plate. With it the table also says of
    /// every row whether its reads could have come from another well
    /// ([`super::wells`]).
    pub indices: Option<PathBuf>,
}

/// The columns the command adds, in the order of the table.
pub const COLUMNS: [&str; 14] = [
    "chimera",
    "chimera_reason",
    "chimera_in_donor",
    "chimera_start",
    "chimera_end",
    "chimera_overlap",
    "chimera_overlap_first",
    "chimera_overlap_last",
    "chimera_start_differences",
    "chimera_end_differences",
    "chimera_donors",
    "chimera_other_donors",
    "chimera_parent_ratio",
    "chimera_probability",
];

/// The column that is added with `--error-rate-from-plate`.
pub const ERROR_RATE_COLUMN: &str = "chimera_error_rate";

/// A sequence of a well, as the table reports it.
#[derive(Debug, Clone)]
pub struct Reported<'a> {
    pub name: &'a str,
    pub sequence: &'a [u8],
    pub reads: i64,
}

/// The two sequences a third could be joined from, in one well.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Parents {
    /// The sequence it starts like and the one it ends like, as numbers
    /// in the list of the well.
    pub start: usize,
    pub end: usize,
    /// The bases where it is like both: the stretch in which the join lies.
    pub overlap: usize,
}

/// The bases at the start of `a` that are like those of `b`: up to the
/// first base that differs. An unread base differs from nothing.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .take_while(|(&x, &y)| same_base(x, y) != Some(false))
        .count()
}

/// The bases at the end of `a` that are like those of `b`.
fn common_suffix(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(&x, &y)| same_base(x, y) != Some(false))
        .count()
}

/// The two sequences of a well that sequence `of` could be joined from:
/// both have more reads, it starts like the one and ends like the other,
/// and the two stretches share at least `min_overlap` bases. Of several
/// pairs, the one with the longest shared stretch. `None` when there is
/// no such pair.
///
/// Sequences that fit equally far are taken by their reads, most first,
/// then by name and by their bases: the place of a sequence in the list
/// decides nothing.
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
    // Longest first; among equals the one with more reads, then the
    // first by name, then by its bases.
    let order = |list: &mut Vec<(usize, usize)>| {
        list.sort_by_key(|&(fit, number)| {
            let other = &donor[number];
            (
                std::cmp::Reverse(fit),
                std::cmp::Reverse(other.reads),
                other.name,
                other.sequence,
            )
        })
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

/// How likely the bases of sequence `of` are those of a chimera of the
/// sequences of its well that have more reads: the model of CHMMera,
/// with those sequences as references.
pub fn probability_in(donor: &[Reported<'_>], of: usize, mutation: Mutation) -> f64 {
    let own = &donor[of];
    let references: Vec<&[u8]> = donor
        .iter()
        .filter(|other| other.reads > own.reads && other.sequence != own.sequence)
        .map(|other| other.sequence)
        .collect();
    chimera_probability(own.sequence, &references, PRIOR, mutation)
}

/// At how many bases `sequence` differs from `other` when the two are
/// laid flush at the start (`at_start`) or flush at the end. A base
/// that has none of the other over it differs; an unread base differs
/// from nothing.
fn bases_apart(sequence: &[u8], other: &[u8], at_start: bool) -> usize {
    let differ = |(&a, &b): (&u8, &u8)| same_base(a, b) == Some(false);
    let differing = if at_start {
        sequence
            .iter()
            .zip(other)
            .filter(|&pair| differ(pair))
            .count()
    } else {
        sequence
            .iter()
            .rev()
            .zip(other.iter().rev())
            .filter(|&pair| differ(pair))
            .count()
    };
    differing + sequence.len().saturating_sub(other.len())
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

/// What question 4 asks of the bases of a sequence that is built like a
/// chimera, in a well with its two.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bases {
    /// The least probability of a chimera that its bases must give
    /// (`--min-probability`). With 0 the bases are not asked.
    pub min_probability: f64,
    /// Whether a sequence a single base from one of the two is unclear
    /// whatever the probability. So it is with the mutation rates that
    /// CHMMera estimates from the sequence itself: under them the
    /// probability of such a sequence rises with the distance between
    /// its base of the one and its base of the other, and passes one
    /// half where the two lie about 150 bases apart, which tells nothing
    /// of how it was made. With the error rate of the plate a single
    /// base is weighed against how often the plate has a base wrong, and
    /// the probability decides.
    pub one_base_unclear: bool,
}

impl Bases {
    /// What the bases are asked with this least probability and these
    /// mutation rates.
    pub fn new(min_probability: f64, mutation: Mutation) -> Self {
        Bases {
            min_probability,
            one_base_unclear: min_probability > 0.0 && matches!(mutation, Mutation::Estimated(_)),
        }
    }

    /// Whether the bases leave unclear a sequence `apart` bases from the
    /// nearer of its two, to which the model gives `probability`.
    fn undecided(&self, apart: usize, probability: f64) -> bool {
        (self.one_base_unclear && apart <= 1) || probability < self.min_probability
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
    /// The join in the donor where that stretch is longest.
    pub join: Option<Join>,
    /// Donors in which it could be a chimera of two sequences with more
    /// reads, and donors that have it without such two.
    pub donors: usize,
    pub other_donors: usize,
    /// Its reads beside those of the rarer of the two: the median over
    /// the donors in which it could be a chimera.
    pub parent_ratio: Option<f64>,
    /// How likely its bases are those of a chimera of sequences with more
    /// reads: the median over the same donors.
    pub probability: Option<f64>,
}

/// Where a sequence changes from the one it starts like to the one it
/// ends like, and what it does not share with either.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Join {
    /// The first and the last base of the stretch where it is like both,
    /// counted from 1: the join lies somewhere in it. Where the two parts
    /// only touch, the first is one more than the last, and the join lies
    /// between these two bases.
    pub stretch: (usize, usize),
    /// Where it differs from the one it starts like, and from the one it
    /// ends like, by position in each ([`crate::distance::differences`]).
    pub from_start: String,
    pub from_end: String,
}

impl Join {
    /// The join of `own`, which starts like `start` and ends like `end`.
    pub fn of(own: &[u8], start: &[u8], end: &[u8]) -> Join {
        let prefix = common_prefix(own, start);
        let suffix = common_suffix(own, end);
        let first = own.len().saturating_sub(suffix) + 1;
        Join {
            stretch: (first, prefix),
            from_start: differences_text(start, own),
            from_end: differences_text(end, own),
        }
    }
}

/// A sequence in a well in which it could be a chimera.
#[derive(Debug, Clone, PartialEq)]
pub struct Joined {
    /// The names of the two sequences it could be joined from.
    pub start: String,
    pub end: String,
    /// The bases where it is like both.
    pub overlap: usize,
    /// Where the join lies and how the sequence differs from the two.
    pub join: Join,
    /// Its reads beside those of the rarer of the two.
    pub ratio: f64,
    /// How likely its bases are those of a chimera.
    pub probability: f64,
    /// The one of the two it differs least from, and at how many bases.
    pub nearer: String,
    pub apart: usize,
}

/// Sequence `of` of a well as a join of two others of the well, with its
/// reads beside theirs and what its bases say. `None` when it is not
/// built like a join of two sequences with more reads.
pub fn join_in(
    well: &[Reported<'_>],
    of: usize,
    min_overlap: usize,
    mutation: Mutation,
) -> Option<Joined> {
    let parents = parents_of(well, of, min_overlap)?;
    let (start, end) = (&well[parents.start], &well[parents.end]);
    let rarer = start.reads.min(end.reads).max(1) as f64;
    let own = well[of].sequence;
    let (nearer, apart) = [
        (start.name, bases_apart(own, start.sequence, true)),
        (end.name, bases_apart(own, end.sequence, false)),
    ]
    .into_iter()
    .min_by_key(|&(_, apart)| apart)
    .expect("two sequences");
    Some(Joined {
        start: start.name.to_string(),
        end: end.name.to_string(),
        overlap: parents.overlap,
        join: Join::of(own, start.sequence, end.sequence),
        ratio: well[of].reads as f64 / rarer,
        probability: probability_in(well, of, mutation),
        nearer: nearer.to_string(),
        apart,
    })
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

/// A probability in words: nothing is ever 0 % or 100 % sure.
fn chance(probability: f64) -> String {
    if probability > 0.99 {
        "over 99 %".to_string()
    } else if probability < 0.01 {
        "under 1 %".to_string()
    } else {
        format!("{:.0} %", 100.0 * probability)
    }
}

fn percent(share: f64) -> String {
    let percent = 100.0 * share;
    if percent >= 10.0 {
        format!("{percent:.0} %")
    } else {
        format!("{percent:.1} %")
    }
}

/// What is said of a sequence that no donor has with two sequences it
/// could be joined from in every well, but one has so in some well.
pub fn alone_in_a_well(alone: usize) -> String {
    format!(
        "{} it in a well without two sequences with more reads that it could be joined from. A chimera is made from two sequences in the same well, so it exists on its own. In another well of the same donor it could be joined from two; whether it is one there is in the column chimera_in_donor.",
        if alone == 1 {
            "Its donor has".to_string()
        } else {
            format!("Its {} have", donors(alone))
        }
    )
}

/// Judge a sequence from what was found in its donors. `joined` holds
/// every donor in which it could be a chimera; `alone` is the number of
/// donors that have it without two sequences it could be joined from.
pub fn judge(joined: &[Joined], alone: usize, max_ratio: f64, bases: Bases) -> Verdict {
    if joined.is_empty() {
        return Verdict {
            answer: Answer::No,
            reason: "In no donor is it the start of one sequence with more reads joined to the end of another.".to_string(),
            parents: None,
            overlap: None,
            join: None,
            donors: 0,
            other_donors: alone,
            parent_ratio: None,
            probability: None,
        };
    }
    // The pair found in most donors names it.
    let mut pairs: BTreeMap<(&str, &str), (usize, usize)> = BTreeMap::new();
    for found in joined {
        let entry = pairs
            .entry((found.start.as_str(), found.end.as_str()))
            .or_default();
        entry.0 += 1;
        entry.1 = entry.1.max(found.overlap);
    }
    let (&(start, end), &(_, overlap)) = pairs
        .iter()
        .max_by_key(|(names, (count, _))| (*count, std::cmp::Reverse(**names)))
        .expect("joined is not empty");
    let mut ratios: Vec<f64> = joined.iter().map(|found| found.ratio).collect();
    let ratio = median(&mut ratios).expect("joined is not empty");
    let mut probabilities: Vec<f64> = joined.iter().map(|found| found.probability).collect();
    let probability = median(&mut probabilities).expect("joined is not empty");
    let all = joined.len() + alone;
    let two = format!("{start} and {end}");
    let everywhere = if all == 1 {
        "its only donor".to_string()
    } else {
        format!("every one of its {}", donors(all))
    };
    // What the bases say where they do not say chimera: in the donors
    // of the pair that names it, how close it is to one of the two.
    let close = joined
        .iter()
        .filter(|found| found.start == start && found.end == end)
        .min_by_key(|found| found.apart)
        .expect("the pair is of a donor");
    let how_close = match close.apart {
        1 => format!(
            "It differs from {0} at only 1 base: one copying error in {0} gives the same sequence, so its bases cannot tell a chimera from a copying error",
            close.nearer
        ),
        2 | 3 => format!(
            "It differs from {0} at only {1} bases: {1} copying errors in {0} give the same sequence, so its bases cannot tell a chimera from copying errors",
            close.nearer, close.apart
        ),
        _ => "Copying errors in one sequence with more reads explain its bases as well as a join of two does".to_string(),
    };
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
    } else if ratio > max_ratio {
        (
            Answer::Unclear,
            format!(
                "It could be joined from {two}, which are in {everywhere} with more reads. It has {} of the reads of the rarer of the two (the median): more than a chimera usually reaches, fewer than an allele usually has.",
                percent(ratio)
            ),
        )
    } else if bases.undecided(close.apart, probability) {
        (
            Answer::Unclear,
            format!(
                "It starts like {start} and ends like {end}. Both are in {everywhere} with more reads, and it has {} of the reads of the rarer of the two (the median): the small share of a chimera. But its bases do not decide. {how_close}. From the bases alone the probability of a chimera is {}.",
                percent(ratio),
                chance(probability)
            ),
        )
    } else {
        (
            Answer::Yes,
            format!(
                "It starts like {start} and ends like {end}. Both are in {everywhere} with more reads, and it has {} of the reads of the rarer of the two (the median): the small share of a chimera. Its bases agree: a join of two sequences of the donor explains them better than copying errors in one sequence do (probability of a chimera from the bases alone: {}).",
                percent(ratio),
                chance(probability)
            ),
        )
    };
    Verdict {
        answer,
        reason,
        parents: Some((start.to_string(), end.to_string())),
        overlap: Some(overlap),
        join: joined
            .iter()
            .find(|found| found.start == start && found.end == end && found.overlap == overlap)
            .map(|found| found.join.clone()),
        donors: joined.len(),
        other_donors: alone,
        parent_ratio: Some(ratio),
        probability: Some(probability),
    }
}

/// What holds for a sequence in one well, by the rules of [`judge`]:
/// from its reads beside the rarer of the two it could be joined from
/// there, from how close it is to one of them, and from how likely its
/// bases are those of a chimera (`None` without two such sequences).
pub fn in_donor(found: Option<&Joined>, max_ratio: f64, bases: Bases) -> Answer {
    match found {
        None => Answer::No,
        Some(found) if found.ratio >= 2.0 * max_ratio => Answer::No,
        Some(found) if found.ratio > max_ratio => Answer::Unclear,
        Some(found) if bases.undecided(found.apart, found.probability) => Answer::Unclear,
        Some(_) => Answer::Yes,
    }
}

/// Run the command: the table with the answer for every sequence.
pub fn run(params: &ChimeraParams) -> Result<()> {
    let needs = Needs {
        numbered_wells: params.indices.is_some(),
        ..Plate::NEEDS
    };
    let mut needed = vec![needs.case, needs.allele, SEQUENCE, COUNT];
    if needs.numbered_wells {
        needed.push(WELL);
    }
    let mut read = vec![Input::table(&params.input, "sequences per donor").columns(&needed)];
    if let Some(indices) = &params.indices {
        read.push(Input::table(indices, "index sheet").columns(&INDEX_COLUMNS));
    }
    inputs::check(&read)?;
    inputs::check_output(&params.output, &[&params.input])?;
    info!(
        "Chimeras: which sequences were joined from two others while the fragments were amplified?"
    );
    // Everything that is read is read and checked before any work.
    let (mut table, rows) = results::read(&params.input, &needs)?;
    let sheet = params.indices.as_deref().map(read_sheet).transpose()?;
    let plate = Plate::of(&rows);
    // Where the model takes its mutation rates from: CHMMera's own
    // estimate per sequence, or the error rate measured on the plate.
    let measured = params
        .error_rate_from_plate
        .then(|| plate.error_rate(&table, &params.input, params.max_parent_ratio))
        .transpose()?;
    let mutation = match measured {
        Some(Ok(rate)) => {
            info!(
                "Error rate of the plate: {} of the bases of a copy are wrong, measured on {} copies with one error in {}. The model takes this as its mutation rate",
                percent(rate.per_base),
                rate.copies,
                donors(rate.donors)
            );
            Mutation::Given(rate.per_base)
        }
        Some(Err(copies)) => {
            info!(
                "The error rate of the plate cannot be measured: the table holds {} sequence{} that differ at one base from a sequence with more reads in the same well and have enough reads to be reported for certain, and at least {MIN_COPIES} are needed. The mutation rates of CHMMera are used instead",
                copies,
                if copies == 1 { "" } else { "s" }
            );
            Mutation::Estimated(BASE_MUTATION)
        }
        None => Mutation::Estimated(BASE_MUTATION),
    };
    let judged = plate.judge(
        params.min_overlap,
        params.max_parent_ratio,
        params.min_probability,
        mutation,
    );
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
            "chimera_overlap_first" => numbers(&|v| v.join.as_ref().map(|join| join.stretch.0)),
            "chimera_overlap_last" => numbers(&|v| v.join.as_ref().map(|join| join.stretch.1)),
            "chimera_start_differences" => {
                texts(&|v| v.join.as_ref().map(|join| join.from_start.clone()))
            }
            "chimera_end_differences" => {
                texts(&|v| v.join.as_ref().map(|join| join.from_end.clone()))
            }
            "chimera_donors" => numbers(&|v| Some(v.donors)),
            "chimera_other_donors" => numbers(&|v| Some(v.other_donors)),
            "chimera_parent_ratio" => Column::Float(
                verdicts
                    .iter()
                    .map(|v| v.parent_ratio.map(|ratio| round_digits(ratio, 4)))
                    .collect(),
            ),
            _ => Column::Float(
                verdicts
                    .iter()
                    .map(|v| {
                        v.probability
                            .map(|probability| round_digits(probability, 4))
                    })
                    .collect(),
            ),
        };
        table.set_column(name, column)?;
    }

    // With the error rate of the plate asked for, the table says which
    // rate its probabilities rest on; empty where it was not measured.
    if let Some(measured) = measured {
        let rate = measured.ok().map(|rate| round_digits(rate.per_base, 6));
        table.set_column(ERROR_RATE_COLUMN, Column::Float(vec![rate; table.nrows()]))?;
    }

    // One count per different sequence, not per row. Small and capital
    // letters are the same bases, as they are to the plate.
    let mut by_sequence: HashMap<String, Answer> = HashMap::new();
    let sequences = table.column("sequence")?;
    for (row, verdict) in verdicts.iter().enumerate() {
        by_sequence.insert(
            sequences.get(row).text().to_ascii_uppercase(),
            verdict.answer,
        );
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
        "A chimera starts like one sequence with more reads in the well and ends like another, with at least {} bases where the two are alike; no donor has it without two such sequences; it has at most {} of the reads of the rarer of the two; and from its bases alone the probability of a chimera is at least {}",
        params.min_overlap,
        percent(params.max_parent_ratio),
        chance(params.min_probability)
    );
    info!(
        "The probability from the bases is that of the model of CHMMera (Chernyshev et al., Bioinformatics 2025, doi:10.1093/bioinformatics/btaf576), with the sequences that have more reads in the well as references{}",
        if matches!(mutation, Mutation::Given(_)) {
            " and the error rate of the plate as its mutation rate"
        } else {
            ""
        }
    );
    // With the index sheet: could the reads of a row have come from
    // another well?
    if let Some(sheet) = &sheet {
        let held: Vec<wells::Held<'_>> = rows
            .iter()
            .map(|row| wells::Held {
                well: row.well.parse().ok(),
                sequence: Some(row.sequence.as_str()),
                reads: row.count,
            })
            .collect();
        wells::add_columns(&mut table, &held, sheet)?;
        let cells = |name: &str| -> Result<Vec<bool>> {
            Ok(table
                .column(name)?
                .iter()
                .map(|v| !v.is_missing())
                .collect())
        };
        let with_more: usize = table
            .ints("plate_wells_with_more")?
            .iter()
            .filter(|n| n.is_some_and(|n| n > 0))
            .count();
        let tied = cells("plate_reads_could_come_from")?
            .iter()
            .filter(|t| **t)
            .count();
        info!(
            "Reads from other wells: of {} rows, {} have a sequence of which another well has at least {} times the reads; in {} of them such a well shares an index with the well of the row or lies beside it, so that the reads could have come from there",
            table.nrows(),
            with_more,
            wells::MUCH_MORE,
            tied
        );
    }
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

    #[test]
    fn the_join_lies_in_the_stretch_that_fits_both() {
        //           1234567890123456
        let start = b"AAAACCCCGGGGTTTT";
        let end = b"TAAACCCCGGGGTTTA";
        // Like `start` up to base 15, like `end` from base 2 on.
        let own = b"AAAACCCCGGGGTTTA";
        let join = Join::of(own, start, end);
        assert_eq!(join.stretch, (2, 15));
        assert_eq!(join.from_start, "16T>A");
        assert_eq!(join.from_end, "1T>A");
        // The stretch is as long as the overlap the parents are chosen by.
        let donor = [
            reported("own", "AAAACCCCGGGGTTTA", 5),
            reported("start", "AAAACCCCGGGGTTTT", 50),
            reported("end", "TAAACCCCGGGGTTTA", 60),
        ];
        let parents = parents_of(&donor, 0, 4).unwrap();
        assert_eq!(parents.overlap, 14);
        // Two that only touch share no base: the join lies between base 4
        // and base 5.
        let join = Join::of(b"AAAATTTT", b"AAAACCCC", b"GGGGTTTT");
        assert_eq!(join.stretch, (5, 4));
        assert_eq!(join.from_start, "5C>T;6C>T;7C>T;8C>T");
        // Of different lengths: the missing bases are named as such.
        let join = Join::of(b"AAAACCCCGGGG", b"AAAACCCCTTTTAA", b"TTCCCCGGGG");
        assert_eq!(join.stretch, (5, 8));
        assert!(join.from_end.contains("ins"), "{}", join.from_end);
    }

    /// What was found in every donor: a sequence that is four bases from
    /// the nearer of its two, unless `apart` says otherwise.
    fn joined_apart(found: &[(f64, f64)], apart: usize) -> Vec<Joined> {
        found
            .iter()
            .map(|&(ratio, probability)| Joined {
                start: "A*01".to_string(),
                end: "A*02".to_string(),
                overlap: 24,
                join: Join::default(),
                ratio,
                probability,
                nearer: "A*02".to_string(),
                apart,
            })
            .collect()
    }

    fn joined(found: &[(f64, f64)]) -> Vec<Joined> {
        joined_apart(found, 4)
    }

    /// The bases asked as by default, with the rates of CHMMera.
    const BASES: Bases = Bases {
        min_probability: 0.5,
        one_base_unclear: true,
    };

    #[test]
    fn one_answer_from_where_it_is_found_how_much_there_is_and_its_bases() {
        let judge_of = judge;
        let judge = |found: &[(f64, f64)], alone| judge(&joined(found), alone, 0.25, BASES);
        // Everywhere with its two, a small share of them, and bases that
        // say chimera: a chimera.
        let chimera = judge(&[(0.03, 0.99), (0.05, 0.97), (0.04, 0.999)], 0);
        assert_eq!(chimera.answer, Answer::Yes);
        assert_eq!(
            chimera.parents,
            Some(("A*01".to_string(), "A*02".to_string()))
        );
        assert_eq!((chimera.donors, chimera.other_donors), (3, 0));
        assert_eq!(chimera.parent_ratio, Some(0.04));
        assert_eq!(chimera.probability, Some(0.99));
        assert!(
            chimera.reason.contains("every one of its 3 donors"),
            "{}",
            chimera.reason
        );
        // The same, but copying errors explain the bases as well.
        let close = judge(&[(0.03, 0.2), (0.05, 0.3)], 0);
        assert_eq!(close.answer, Answer::Unclear);
        assert!(
            close.reason.contains("Copying errors in one sequence")
                && close.reason.contains("25 %"),
            "{}",
            close.reason
        );
        // One base from one of the two: a single copying error gives the
        // same sequence, so with the rates of CHMMera it is unclear
        // whatever the model says.
        for probability in [0.2, 0.55, 0.99] {
            let one_base = judge_of(
                &joined_apart(&[(0.03, probability), (0.05, probability)], 1),
                0,
                0.25,
                BASES,
            );
            assert_eq!(one_base.answer, Answer::Unclear, "{probability}");
            assert!(
                one_base.reason.contains(
                    "It differs from A*02 at only 1 base: one copying error in A*02 gives"
                ),
                "{}",
                one_base.reason
            );
        }
        // Two bases from it: the bases may decide.
        let two_bases = judge_of(&joined_apart(&[(0.03, 0.99)], 2), 0, 0.25, BASES);
        assert_eq!(two_bases.answer, Answer::Yes);
        // With the error rate of the plate the probability decides for a
        // single base too, and with no least probability the bases are
        // not asked.
        let one_base = joined_apart(&[(0.03, 0.99)], 1);
        let plate = Bases::new(0.5, Mutation::Given(0.005));
        assert_eq!(judge_of(&one_base, 0, 0.25, plate).answer, Answer::Yes);
        let low = joined_apart(&[(0.03, 0.2)], 1);
        assert_eq!(judge_of(&low, 0, 0.25, plate).answer, Answer::Unclear);
        let not_asked = Bases::new(0.0, Mutation::Estimated(BASE_MUTATION));
        assert_eq!(judge_of(&low, 0, 0.25, not_asked).answer, Answer::Yes);
        assert_eq!(Bases::new(0.5, Mutation::Estimated(BASE_MUTATION)), BASES);
        // One donor has it without the two: it exists on its own.
        let alone = judge(&[(0.03, 0.99), (0.05, 0.99)], 1);
        assert_eq!(alone.answer, Answer::No);
        assert!(
            alone.reason.starts_with("1 of its 3 donors"),
            "{}",
            alone.reason
        );
        // As many reads as the two: an allele beside two others, whatever
        // the bases say.
        assert_eq!(judge(&[(0.8, 0.99), (0.9, 0.99)], 0).answer, Answer::No);
        // Between the two amounts nothing is said.
        assert_eq!(
            judge(&[(0.3, 0.99), (0.4, 0.99)], 0).answer,
            Answer::Unclear
        );
        // Never a join: no chimera, and no two sequences to name.
        let never = judge(&[], 4);
        assert_eq!(never.answer, Answer::No);
        assert_eq!(
            (never.parents, never.parent_ratio, never.probability),
            (None, None, None)
        );
    }

    #[test]
    fn in_a_donor_the_same_things_decide() {
        let one = |ratio, probability, apart| joined_apart(&[(ratio, probability)], apart);
        let in_donor = |found: &[Joined]| in_donor(found.first(), 0.25, BASES);
        assert_eq!(in_donor(&one(0.04, 0.9, 4)), Answer::Yes);
        assert_eq!(in_donor(&one(0.04, 0.2, 4)), Answer::Unclear);
        assert_eq!(in_donor(&one(0.04, 0.9, 1)), Answer::Unclear);
        assert_eq!(in_donor(&one(0.3, 0.9, 4)), Answer::Unclear);
        assert_eq!(in_donor(&one(0.6, 0.9, 4)), Answer::No);
        assert_eq!(in_donor(&[]), Answer::No);
        let plate = Bases::new(0.5, Mutation::Given(0.005));
        assert_eq!(
            super::in_donor(one(0.04, 0.9, 1).first(), 0.25, plate),
            Answer::Yes
        );
    }

    #[test]
    fn the_bases_are_weighed_against_the_sequences_with_more_reads() {
        // Two alleles that differ at six bases, three near either end.
        let first = "ACGTTGCA".repeat(12);
        let mut second = first.clone().into_bytes();
        for place in [5, 14, 23, 60, 70, 88] {
            second[place] = if second[place] == b'A' { b'C' } else { b'A' };
        }
        let second = String::from_utf8(second).unwrap();
        let join = format!("{}{}", &first[..48], &second[48..]);
        // One base from the first allele: the base the second has at 88.
        let mut near = first.clone().into_bytes();
        near[88] = second.as_bytes()[88];
        let near = String::from_utf8(near).unwrap();
        let donor = [
            reported("A*01", &first, 500),
            reported("A*02", &second, 400),
            reported("A*01_S1", &join, 20),
            reported("A*01_S2", &near, 20),
        ];
        let chmmera = Mutation::Estimated(BASE_MUTATION);
        // Both are, base for base, a join of the two alleles.
        assert!(parents_of(&donor, 2, 10).is_some());
        assert!(parents_of(&donor, 3, 10).is_some());
        // Three bases of each say chimera; one base does not.
        assert!(probability_in(&donor, 2, chmmera) > 0.9);
        assert!(probability_in(&donor, 3, chmmera) < 0.5);
        // The alleles have nothing above them to be joined from.
        assert_eq!(probability_in(&donor, 0, chmmera), 0.0);
    }
}
