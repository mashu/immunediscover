//! What the model of the D genes is learned from: the known D alleles
//! that were found unchanged in the reads, with the signals around them.
//!
//! What the model is asked is what the signals of a D gene look like that
//! it has not seen. For that, one D gene is one example. All who carry an
//! allele have its signals from one common origin, and so, mostly, have
//! the alleles of a gene: that a hundred donors carry a gene says nothing
//! of the signals of another. Counted once for every donor, the genes of
//! a large plate would leave no room for a base that none of them has,
//! and a new gene with a few such bases would be found on a small plate
//! and missed on a large one.
//!
//! So every gene counts once. Where its reads show several alleles, or
//! several versions of its signals, these share the one count: by the
//! reads in a donor, and donor by donor alike. A misread base in a signal
//! so counts for as little as it is rare.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use super::numbered;
use super::scan::TrainingExample;
use super::signals::Signals;
use super::FLANK_COLUMNS;
use crate::error::Result;
use crate::frame::Frame;
use crate::info;

/// The parts of the signals around a gene, in the order of
/// [`FLANK_COLUMNS`].
type Parts = [String; 6];

/// The sequences of a gene that are learned from in one donor, at most:
/// the alleles on its two chromosomes.
const ALLELES: usize = 2;

/// A known allele in a well, with one version of its signals.
struct Seen {
    case: String,
    gene: String,
    well: String,
    sequence: String,
    /// The reads of the allele in the well, whatever stands around it.
    count: i64,
    /// Those with these signals.
    full_count: i64,
    signals: Parts,
}

impl Seen {
    /// The rows of the table of the search of the known alleles.
    fn rows(known: &Frame) -> Result<Vec<Seen>> {
        let text = |name: &str| known.written(name);
        let (case, gene, well) = (text("case")?, text("gene")?, text("well")?);
        let sequence = text("sequence")?;
        let (count, full_count) = (known.ints("count")?, known.ints("full_count")?);
        let signals: Vec<Vec<String>> = FLANK_COLUMNS
            .iter()
            .map(|name| text(name))
            .collect::<Result<_>>()?;
        Ok((0..known.nrows())
            .map(|row| Seen {
                case: case[row].clone(),
                gene: gene[row].clone(),
                well: well[row].clone(),
                sequence: sequence[row].clone(),
                count: count[row].unwrap_or(0),
                full_count: full_count[row].unwrap_or(0),
                signals: std::array::from_fn(|part| signals[part][row].clone()),
            })
            .collect())
    }

    /// Whether no end of a read cuts its signals short. Only whole ones
    /// can be learned from: the parts of the model have the lengths of
    /// `lengths`.
    fn is_whole(&self, lengths: Signals) -> bool {
        self.signals
            .iter()
            .zip(lengths.part_lengths())
            .all(|(part, length)| part.len() == length)
    }
}

/// An allele with one version of its signals.
type Version<'a> = (&'a str, &'a Parts);

/// The versions of a gene that one donor shows, each with its share of
/// the reads. `rows` are those of the donor and the gene, and an allele
/// is learned from when it has at least `min_ratio` of the reads of the
/// best. Empty when no version of these has whole signals.
fn shares_in_donor<'a>(
    rows: &[&'a Seen],
    lengths: Signals,
    min_ratio: f64,
) -> BTreeMap<Version<'a>, f64> {
    // An allele can stand in several rows of a well, one for every
    // version of its signals and every name it goes by: its reads are
    // taken once.
    let mut of_well: BTreeMap<(&str, &str), i64> = BTreeMap::new();
    for row in rows {
        let reads = of_well.entry((&row.sequence, &row.well)).or_default();
        *reads = (*reads).max(row.count);
    }
    let mut reads: BTreeMap<&str, i64> = BTreeMap::new();
    for ((sequence, _), count) in of_well {
        *reads.entry(sequence).or_default() += count;
    }
    let mut best: Vec<(&str, i64)> = reads.into_iter().collect();
    best.sort_by_key(|&(sequence, reads)| (Reverse(reads), sequence));
    let most = best.first().map_or(1, |&(_, reads)| reads.max(1)) as f64;
    let learned: Vec<&str> = best
        .into_iter()
        .take(ALLELES)
        .filter(|&(_, reads)| reads as f64 / most >= min_ratio)
        .map(|(sequence, _)| sequence)
        .collect();

    let mut of_version: BTreeMap<(Version<'a>, &str), i64> = BTreeMap::new();
    for row in rows
        .iter()
        .filter(|row| row.is_whole(lengths) && learned.contains(&row.sequence.as_str()))
    {
        let version = (row.sequence.as_str(), &row.signals);
        let reads = of_version.entry((version, &row.well)).or_default();
        *reads = (*reads).max(row.full_count);
    }
    let all: i64 = of_version.values().sum();
    let mut shares: BTreeMap<Version<'a>, f64> = BTreeMap::new();
    for ((version, _), reads) in of_version {
        *shares.entry(version).or_default() += reads as f64 / all.max(1) as f64;
    }
    shares
}

/// What the model is learned from.
pub struct Training {
    /// The known alleles with their signals. The weights of those of one
    /// gene add up to one.
    pub examples: Vec<TrainingExample>,
    /// The genes they are of.
    pub genes: usize,
}

impl Training {
    /// From the table of the search of the known alleles: of every donor
    /// and gene, the two best alleles with at least `min_ratio` of the
    /// reads of the best. `lengths` are those of the signals, `unlike`
    /// the genes that have others and are not learned from.
    pub fn of(
        known: &Frame,
        lengths: Signals,
        unlike: &BTreeSet<String>,
        min_ratio: f64,
    ) -> Result<Training> {
        let mut rows = Seen::rows(known)?;
        rows.retain(|row| !unlike.contains(&row.gene));
        let mut by_gene: BTreeMap<&str, BTreeMap<&str, Vec<&Seen>>> = BTreeMap::new();
        for row in &rows {
            by_gene
                .entry(&row.gene)
                .or_default()
                .entry(&row.case)
                .or_default()
                .push(row);
        }
        let mut training = Training {
            examples: Vec::new(),
            genes: 0,
        };
        for by_donor in by_gene.values() {
            let donors: Vec<BTreeMap<Version<'_>, f64>> = by_donor
                .values()
                .map(|rows| shares_in_donor(rows, lengths, min_ratio))
                .filter(|shares| !shares.is_empty())
                .collect();
            let mut weights: BTreeMap<Version<'_>, f64> = BTreeMap::new();
            for (version, share) in donors.iter().flatten() {
                *weights.entry(*version).or_default() += share / donors.len() as f64;
            }
            training.genes += usize::from(!weights.is_empty());
            let examples = weights.into_iter().map(|((gene, signals), weight)| {
                let [pre_nonamer, pre_spacer, pre_heptamer, post_heptamer, post_spacer, post_nonamer] =
                    signals.clone();
                TrainingExample {
                    pre_nonamer,
                    pre_spacer,
                    pre_heptamer,
                    gene: gene.to_string(),
                    post_heptamer,
                    post_spacer,
                    post_nonamer,
                    weight,
                }
            });
            training.examples.extend(examples);
        }
        say_cut_short(&rows, lengths);
        Ok(training)
    }
}

/// Say how many versions of the signals no end of a read should have cut.
fn say_cut_short(rows: &[Seen], lengths: Signals) {
    let cut: BTreeSet<Version<'_>> = rows
        .iter()
        .filter(|row| !row.is_whole(lengths))
        .map(|row| (row.sequence.as_str(), &row.signals))
        .collect();
    if !cut.is_empty() {
        info!(
            "{} not learned from: the end of a read cuts a signal short",
            numbered(
                cut.len(),
                "known D allele with a version of its signals is",
                "known D alleles with a version of their signals are"
            )
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::search::exact::SpacerEvidence;
    use crate::frame::Column;

    const HEPTAMER: &str = "CACTGTG";

    /// A row of the search: well and donor, gene, sequence, reads, reads
    /// with these signals, and the heptamer before the gene.
    type Row = (i64, &'static str, &'static str, i64, i64, &'static str);

    fn learned(rows: &[Row]) -> Training {
        let text = |of: &dyn Fn(&Row) -> String| Column::from_strings(rows.iter().map(of));
        let always = |part: &str| Column::from_strings(vec![part.to_string(); rows.len()]);
        let known = Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|row| row.0))),
            ("case", text(&|row| format!("D{}", row.0))),
            ("gene", text(&|row| row.1.to_string())),
            ("sequence", text(&|row| row.2.to_string())),
            ("count", Column::from_ints(rows.iter().map(|row| row.3))),
            (
                "full_count",
                Column::from_ints(rows.iter().map(|row| row.4)),
            ),
            ("pre_nonamer", always("GGTTTTTGT")),
            ("pre_spacer", always("ACTGATCGATCA")),
            ("pre_heptamer", text(&|row| row.5.to_string())),
            ("post_heptamer", always("CACAGTG")),
            ("post_spacer", always("TTGACCGATGAC")),
            ("post_nonamer", always("ACAAAAACC")),
        ])
        .unwrap();
        let heavy = Signals::of_most(&SpacerEvidence::default());
        Training::of(&known, heavy, &BTreeSet::new(), 0.2).unwrap()
    }

    /// Every example: its gene, the heptamer before it, and its weight.
    fn weights(training: &Training) -> Vec<(&str, &str, f64)> {
        training
            .examples
            .iter()
            .map(|example| {
                let weight = (example.weight * 1e6).round() / 1e6;
                (example.gene.as_str(), example.pre_heptamer.as_str(), weight)
            })
            .collect()
    }

    #[test]
    fn a_gene_counts_once_however_many_donors_carry_it() {
        let mut rows: Vec<Row> = vec![(1, "G1", "AAAA", 50, 50, HEPTAMER)];
        let one = learned(&rows);
        assert_eq!(weights(&one), [("AAAA", HEPTAMER, 1.0)]);
        // Forty donors more with the gene, and one with another.
        rows.extend((2..42).map(|well| -> Row { (well, "G1", "AAAA", 90, 90, HEPTAMER) }));
        rows.push((42, "G2", "CCCC", 20, 20, HEPTAMER));
        let many = learned(&rows);
        assert_eq!(many.genes, 2);
        assert_eq!(
            weights(&many),
            [("AAAA", HEPTAMER, 1.0), ("CCCC", HEPTAMER, 1.0)]
        );
    }

    #[test]
    fn the_versions_of_a_gene_share_its_count_by_their_reads_donor_by_donor() {
        let training = learned(&[
            // Two alleles, one with more reads.
            (1, "G1", "AAAA", 60, 60, HEPTAMER),
            (1, "G1", "AAAC", 40, 40, HEPTAMER),
            // One allele with a misread base in a tenth of its heptamers.
            (2, "G1", "AAAA", 1000, 900, HEPTAMER),
            (2, "G1", "AAAA", 1000, 100, "CACTGTT"),
        ]);
        assert_eq!(
            weights(&training),
            [
                ("AAAA", HEPTAMER, 0.75),
                ("AAAA", "CACTGTT", 0.05),
                ("AAAC", HEPTAMER, 0.2)
            ]
        );
    }

    #[test]
    fn only_the_two_best_alleles_of_a_donor_with_whole_signals_are_learned_from() {
        let training = learned(&[
            (1, "G1", "AAAA", 60, 60, HEPTAMER),
            (1, "G1", "AAAC", 40, 40, HEPTAMER),
            (1, "G1", "AAAG", 30, 30, HEPTAMER),
            // Fewer than a fifth of the reads of the best.
            (2, "G2", "CCCC", 100, 100, HEPTAMER),
            (2, "G2", "CCCA", 19, 19, HEPTAMER),
            // No whole signal: the gene is not learned from.
            (3, "G3", "GGGG", 100, 100, "CACT"),
        ]);
        assert_eq!(training.genes, 2);
        assert_eq!(
            weights(&training),
            [
                ("AAAA", HEPTAMER, 0.6),
                ("AAAC", HEPTAMER, 0.4),
                ("CCCC", HEPTAMER, 1.0)
            ]
        );
    }
}
