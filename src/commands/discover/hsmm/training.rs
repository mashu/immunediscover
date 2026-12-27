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
//! The same holds for the genes of a family. They were copied from one
//! gene, signals and all: the seven genes of the human family IGHD3 have
//! nearly the same signals, spacers included, and say of the signals of
//! another family no more than one of them. Counted one by one, 25 human
//! D genes would pass for 25 witnesses where there are seven, and what
//! none of them has for all but impossible.
//!
//! So the genes of one origin count once, and share the count alike.
//! Where the reads of a gene show several alleles, or several versions of
//! its signals, these share what the gene has: by the reads in a donor,
//! and donor by donor alike. A misread base in a signal so counts for as
//! little as it is rare.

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
    donor: String,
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
        let (donor, gene, well) = (text("donor")?, text("gene")?, text("well")?);
        let sequence = text("sequence")?;
        let (count, full_count) = (known.ints("count")?, known.ints("full_count")?);
        let signals: Vec<Vec<String>> = FLANK_COLUMNS
            .iter()
            .map(|name| text(name))
            .collect::<Result<_>>()?;
        Ok((0..known.nrows())
            .map(|row| Seen {
                donor: donor[row].clone(),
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

/// The signals of two genes that agree in at least this share of their
/// bases, spacers included, are copies of one another. Between what two
/// genes of one family share and what two of different ones do, the human
/// D genes leave a gap: 0.80 and more, and 0.71 and less.
const OF_ONE_ORIGIN: f64 = 0.75;

/// Whether two signals of the same lengths are copies of one another.
fn of_one_origin(one: &Parts, other: &Parts) -> bool {
    let bases = |parts: &Parts| parts.concat().into_bytes();
    let (one, other) = (bases(one), bases(other));
    let same = one.iter().zip(&other).filter(|(a, b)| a == b).count();
    same as f64 >= OF_ONE_ORIGIN * one.len() as f64
}

/// For every gene, by its signals, the number of the origin it is of:
/// genes with like signals are of one, and so are two that are each like
/// a third.
fn origins(signals: &[&Parts]) -> Vec<usize> {
    let mut origin: Vec<usize> = (0..signals.len()).collect();
    for gene in 0..signals.len() {
        for earlier in 0..gene {
            let (from, to) = (origin[gene], origin[earlier]);
            if from != to && of_one_origin(signals[gene], signals[earlier]) {
                origin
                    .iter_mut()
                    .filter(|number| **number == from)
                    .for_each(|number| *number = to);
            }
        }
    }
    origin
}

/// What the model is learned from.
pub struct Training {
    /// The known alleles with their signals. The weights of those of the
    /// genes of one origin add up to one.
    pub examples: Vec<TrainingExample>,
    /// The genes they are of.
    pub genes: usize,
    /// The origins of these genes.
    pub origins: usize,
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
                .entry(&row.donor)
                .or_default()
                .push(row);
        }
        // Of every gene, its versions with their shares of it.
        let mut genes: Vec<BTreeMap<Version<'_>, f64>> = Vec::new();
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
            if !weights.is_empty() {
                genes.push(weights);
            }
        }

        // The signals of a gene are those of its version with the largest
        // share, the first in the alphabet of several.
        let signals: Vec<&Parts> = genes
            .iter()
            .filter_map(|versions| {
                (versions.iter())
                    .max_by(|(a, x), (b, y)| x.total_cmp(y).then_with(|| b.cmp(a)))
                    .map(|((_, signals), _)| *signals)
            })
            .collect();
        let origin = origins(&signals);
        let mut genes_of: BTreeMap<usize, usize> = BTreeMap::new();
        for number in &origin {
            *genes_of.entry(*number).or_default() += 1;
        }
        let mut training = Training {
            examples: Vec::new(),
            genes: genes.len(),
            origins: genes_of.len(),
        };
        for (versions, number) in genes.into_iter().zip(&origin) {
            let together = genes_of[number] as f64;
            let examples = versions.into_iter().map(|((gene, signals), share)| {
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
                    weight: share / together,
                }
            });
            training.examples.extend(examples);
        }
        if let Some(cut) = cut_short(&rows, lengths) {
            info!("{cut}");
        }
        Ok(training)
    }
}

/// What is said of known alleles with a version of their signals that is not
/// learned from because the end of a read cuts it; `None` without one.
fn cut_short(rows: &[Seen], lengths: Signals) -> Option<String> {
    let cut: BTreeSet<Version<'_>> = rows
        .iter()
        .filter(|row| !row.is_whole(lengths))
        .map(|row| (row.sequence.as_str(), &row.signals))
        .collect();
    (!cut.is_empty()).then(|| {
        format!(
            "{} not learned from: the end of a read cuts a signal short",
            numbered(
                cut.len(),
                "known D allele with a version of its signals is",
                "known D alleles with a version of their signals are"
            )
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::search::exact::SpacerEvidence;
    use crate::frame::Column;

    const HEPTAMER: &str = "CACTGTG";

    /// A row of the search: well and donor, gene, sequence, reads, reads
    /// with these signals, and the heptamer before the gene. Genes whose
    /// names begin alike up to a point, as `G1` and `G1.b`, have the same
    /// spacers.
    type Row = (i64, &'static str, &'static str, i64, i64, &'static str);

    fn learned(rows: &[Row]) -> Training {
        let text = |of: &dyn Fn(&Row) -> String| Column::from_strings(rows.iter().map(of));
        let always = |part: &str| Column::from_strings(vec![part.to_string(); rows.len()]);
        let spacer = |of: [&str; 3]| {
            text(&|row| match row.1.split('.').next() {
                Some("G1") => of[0].to_string(),
                Some("G2") => of[1].to_string(),
                _ => of[2].to_string(),
            })
        };
        let known = Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|row| row.0))),
            ("donor", text(&|row| format!("D{}", row.0))),
            ("gene", text(&|row| row.1.to_string())),
            ("sequence", text(&|row| row.2.to_string())),
            ("count", Column::from_ints(rows.iter().map(|row| row.3))),
            (
                "full_count",
                Column::from_ints(rows.iter().map(|row| row.4)),
            ),
            ("pre_nonamer", always("GGTTTTTGT")),
            (
                "pre_spacer",
                spacer(["ACTGATCGATCA", "CGACTGATCGAT", "GTGTCATCTCTG"]),
            ),
            ("pre_heptamer", text(&|row| row.5.to_string())),
            ("post_heptamer", always("CACAGTG")),
            (
                "post_spacer",
                spacer(["TTGACCGATGAC", "GACTTGCACTGA", "CCTGAATGCATT"]),
            ),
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
    fn versions_that_a_read_cuts_short_are_counted_and_none_is_not_said() {
        let of = |heptamer: &str| Seen {
            donor: "D1".to_string(),
            gene: "G1".to_string(),
            well: "1".to_string(),
            sequence: "AAAA".to_string(),
            count: 50,
            full_count: 50,
            signals: [
                "GGTTTTTGT",
                "ACTGATCGATCA",
                heptamer,
                "CACAGTG",
                "TTGACCGATGAC",
                "ACAAAAACC",
            ]
            .map(str::to_string),
        };
        let heavy = Signals::of_most(&SpacerEvidence::default());
        assert_eq!(cut_short(&[of(HEPTAMER)], heavy), None);
        assert_eq!(cut_short(&[], heavy), None);
        // The same version in two rows is one.
        let said = cut_short(&[of(HEPTAMER), of("TGTG"), of("TGTG")], heavy).unwrap();
        assert!(
            said.starts_with("1 known D allele with a version of its signals is not learned from"),
            "{said}"
        );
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

    #[test]
    fn the_genes_of_one_origin_share_one_count() {
        let training = learned(&[
            (1, "G1", "AAAA", 50, 50, HEPTAMER),
            (1, "G1.b", "AAAT", 50, 50, HEPTAMER),
            // Of the same origin, with a changed base in the heptamer in
            // half of its reads.
            (1, "G1.c", "AATT", 50, 25, HEPTAMER),
            (1, "G1.c", "AATT", 50, 25, "CATTGTG"),
            (1, "G2", "CCCC", 50, 50, HEPTAMER),
        ]);
        assert_eq!((training.genes, training.origins), (4, 2));
        let third = 0.333333;
        assert_eq!(
            weights(&training),
            [
                ("AAAA", HEPTAMER, third),
                ("AAAT", HEPTAMER, third),
                ("AATT", HEPTAMER, 0.166667),
                ("AATT", "CATTGTG", 0.166667),
                ("CCCC", HEPTAMER, 1.0)
            ]
        );
    }

    #[test]
    fn genes_like_a_third_are_of_one_origin_with_it() {
        // A spacer is 12 of the 56 bases of two signals: with one unlike,
        // more than three quarters are the same; with two, fewer.
        let with_spacers = |before: &str, after: &str| -> Parts {
            [
                "GGTTTTTGT".to_string(),
                before.repeat(12),
                HEPTAMER.to_string(),
                "CACAGTG".to_string(),
                after.repeat(12),
                "ACAAAAACC".to_string(),
            ]
        };
        let (first, last) = (with_spacers("A", "A"), with_spacers("C", "C"));
        let (between, unlike) = (with_spacers("C", "A"), with_spacers("G", "T"));
        assert!(of_one_origin(&first, &between) && of_one_origin(&between, &last));
        assert!(!of_one_origin(&first, &last));
        let origin = origins(&[&first, &unlike, &last, &between]);
        assert_eq!(origin[0], origin[2]);
        assert_eq!(origin[0], origin[3]);
        assert_ne!(origin[0], origin[1]);
        // Without the one between them, the two are of two origins.
        let origin = origins(&[&first, &last]);
        assert_ne!(origin[0], origin[1]);
    }
}
