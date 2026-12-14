//! Which sequences outside the database are alleles of their gene.
//!
//! A chromosome carries one allele of a gene. A donor who holds an
//! allele the database lacks therefore holds fewer reads of the known
//! alleles: none where both chromosomes carry it, half where one does.
//! Across the plate the reads of such a sequence go up where the reads
//! of the alleles already counted go down. That is asked here of every
//! sequence outside the database that is a main sequence of its gene in
//! several wells, by a rank correlation of the two over the donors, each
//! divided by the reads the first fit expects of the gene in the well.
//!
//! The question does not use the dosage of the sequence, and the answer
//! does not decide whether the sequence is real: it decides only whose
//! reads make up the two copies of the gene. Other sequences answer it
//! differently. A sequence of another locus that the search gave to the
//! gene is there whatever alleles the donor holds: no relation. A copy
//! with errors and a join of two rise and fall with what they were
//! copied from: a relation the other way.
//!
//! Sequences are tried most abundant first, and one that is counted
//! joins the alleles the next is compared with. Two alleles outside the
//! database hide each other: where a donor holds neither known allele
//! it may hold either of them. Sequences that lean the right way but
//! fail alone are therefore tried once more together, and stay only if
//! each of them takes the place of all the others.

use std::collections::{HashMap, HashSet};

use super::amplification::{MAIN_RATIO, MIN_GENE_READS, MIN_WELLS_PER_GENE};
use super::{Observation, Wells};

/// Standard errors below zero the rank correlation of a sequence with
/// the alleles already counted must lie for it to count with them. With
/// fewer than ten donors no correlation reaches it.
pub const CLEARLY: f64 = 3.0;
/// Standard errors below zero from which a sequence that failed alone is
/// tried together with the others.
const LEANING: f64 = 1.0;

/// The sequences of one gene, and their reads in every well.
struct Gene<'a> {
    /// Distinct sequences, in their order.
    sequences: Vec<&'a str>,
    database: Vec<bool>,
    /// `[well]`: sequence number and reads.
    in_well: Vec<Vec<(usize, f64)>>,
    /// The wells deep enough to show the gene, with the reads the fit
    /// expects of it there, by donor.
    donors: Vec<Vec<(usize, f64)>>,
}

impl Gene<'_> {
    /// Reads of the main sequences among `counted` in a well.
    fn total(&self, well: usize, counted: &[bool]) -> f64 {
        let of_counted = || {
            self.in_well[well]
                .iter()
                .filter(|(sequence, _)| counted[*sequence])
                .map(|(_, reads)| *reads)
        };
        let best = of_counted().fold(0.0, f64::max);
        of_counted()
            .filter(|reads| *reads >= MAIN_RATIO * best)
            .sum()
    }

    /// Reads of `sequences` in a well.
    fn reads(&self, well: usize, sequences: &[usize]) -> f64 {
        self.in_well[well]
            .iter()
            .filter(|(sequence, _)| sequences.contains(sequence))
            .map(|(_, reads)| *reads)
            .sum()
    }

    /// How clearly `sequences` take the place of the `counted` ones: the
    /// rank correlation of the two over the donors, in standard errors.
    /// Negative where the one goes up as the other goes down.
    fn relation(&self, sequences: &[usize], counted: &[bool]) -> Option<f64> {
        let per_donor = |of_well: &dyn Fn(usize) -> f64| -> Vec<f64> {
            self.donors
                .iter()
                .map(|wells| {
                    wells
                        .iter()
                        .map(|(well, expected)| of_well(*well) / expected)
                        .sum::<f64>()
                        / wells.len() as f64
                })
                .collect()
        };
        let theirs = per_donor(&|well| self.reads(well, sequences));
        let counted = per_donor(&|well| self.total(well, counted));
        let n = theirs.len();
        (n >= 2)
            .then(|| correlation(&ranks(&theirs), &ranks(&counted)))
            .flatten()
            .map(|r| r * ((n - 1) as f64).sqrt())
    }

    /// Sequences outside the database that are a main sequence of the
    /// gene in enough wells, most reads on the plate first.
    fn candidates(&self) -> Vec<usize> {
        let mut main_in = vec![0usize; self.sequences.len()];
        let mut reads_of = vec![0.0; self.sequences.len()];
        for cell in &self.in_well {
            let best = cell.iter().map(|(_, reads)| *reads).fold(0.0, f64::max);
            for (sequence, reads) in cell {
                reads_of[*sequence] += reads;
                main_in[*sequence] += usize::from(*reads >= MAIN_RATIO * best);
            }
        }
        let mut candidates: Vec<usize> = (0..self.sequences.len())
            .filter(|s| !self.database[*s] && main_in[*s] >= MIN_WELLS_PER_GENE)
            .collect();
        // Sequences are numbered in their order: it breaks the ties.
        candidates.sort_by(|a, b| reads_of[*b].total_cmp(&reads_of[*a]).then(a.cmp(b)));
        candidates
    }

    /// Whether every sequence takes the place of the gene's alleles.
    fn alleles(&self) -> Vec<bool> {
        let mut counted = self.database.clone();
        let candidates = self.candidates();
        let clearly = |relation: Option<f64>| relation.is_some_and(|z| z <= -CLEARLY);
        loop {
            // One at a time, until none is added.
            let mut added = false;
            for &candidate in &candidates {
                if !counted[candidate] && clearly(self.relation(&[candidate], &counted)) {
                    counted[candidate] = true;
                    added = true;
                }
            }
            if added {
                continue;
            }
            // Those that lean the right way, together.
            let mut together: Vec<usize> = candidates
                .iter()
                .copied()
                .filter(|c| !counted[*c])
                .filter(|c| {
                    self.relation(&[*c], &counted)
                        .is_some_and(|z| z <= -LEANING)
                })
                .collect();
            // Each must take the place of the counted ones and the others;
            // the one that does so least goes first.
            while together.len() >= 2 {
                let with = |without: usize| {
                    let mut with = counted.clone();
                    for &other in together.iter().filter(|other| **other != without) {
                        with[other] = true;
                    }
                    with
                };
                let (worst, relation) = together
                    .iter()
                    .map(|c| (*c, self.relation(&[*c], &with(*c)).unwrap_or(0.0)))
                    .max_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
                    .expect("two or more");
                if relation <= -CLEARLY {
                    break;
                }
                together.retain(|c| *c != worst);
            }
            if together.len() < 2 || !clearly(self.relation(&together, &counted)) {
                return counted;
            }
            for candidate in together {
                counted[candidate] = true;
            }
        }
    }
}

/// Ranks from 1, equal values sharing the mean of their ranks.
///
/// The values are quotients of reads and of what a fit expects. Two
/// donors with the same reads at the same depth have the same value but
/// for the last digits of the arithmetic, and those must not put one of
/// them before the other: values that agree to nine digits are equal.
fn ranks(values: &[f64]) -> Vec<f64> {
    let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|a, b| values[*a].total_cmp(&values[*b]));
    let mut ranks = vec![0.0; values.len()];
    let mut first = 0;
    while first < order.len() {
        let mut last = first;
        while last + 1 < order.len() && same(values[order[last + 1]], values[order[first]]) {
            last += 1;
        }
        for at in first..=last {
            ranks[order[at]] = (first + last) as f64 / 2.0 + 1.0;
        }
        first = last + 1;
    }
    ranks
}

/// The correlation of two lists; `None` where one of them does not vary.
fn correlation(a: &[f64], b: &[f64]) -> Option<f64> {
    let n = a.len() as f64;
    let (mean_a, mean_b) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut both, mut of_a, mut of_b) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        both += (x - mean_a) * (y - mean_b);
        of_a += (x - mean_a).powi(2);
        of_b += (y - mean_b).powi(2);
    }
    (of_a > 0.0 && of_b > 0.0).then(|| both / (of_a * of_b).sqrt())
}

/// The sequences outside the database that take the place of the
/// database alleles of their gene, as gene and sequence.
///
/// `expected` gives the reads the fit on the database alleles expects of
/// a gene in a well, or `None` for a gene that was not fitted on them.
/// A well enters where it expects at least [`MIN_GENE_READS`]: whether
/// the well shows the gene is not asked, for a well left out because it
/// shows neither the sequence nor the alleles would make the rest look
/// as if the one took the place of the other. The wells of a donor are
/// one point, their mean.
pub fn in_place_of_alleles<'a>(
    observations: &'a [Observation],
    expected: &dyn Fn(usize, &str) -> Option<f64>,
    wells: &Wells,
) -> HashSet<(&'a str, &'a str)> {
    let mut by_gene: HashMap<&str, Vec<&Observation>> = HashMap::new();
    for o in observations {
        by_gene.entry(o.gene.as_str()).or_default().push(o);
    }
    let mut found = HashSet::new();
    for (name, of_gene) in by_gene {
        if of_gene.iter().all(|o| o.is_database_allele()) {
            continue;
        }
        let donors: Vec<Vec<(usize, f64)>> = wells
            .by_donor()
            .into_iter()
            .map(|of_donor| {
                of_donor
                    .into_iter()
                    .filter_map(|well| Some((well, expected(well, name)?)))
                    .filter(|(_, reads)| *reads >= MIN_GENE_READS)
                    .collect::<Vec<_>>()
            })
            .filter(|of_donor| !of_donor.is_empty())
            .collect();
        if donors.is_empty() {
            continue;
        }
        let mut sequences: Vec<&str> = of_gene.iter().map(|o| o.sequence.as_str()).collect();
        sequences.sort_unstable();
        sequences.dedup();
        let number: HashMap<&str, usize> = sequences
            .iter()
            .enumerate()
            .map(|(number, sequence)| (*sequence, number))
            .collect();
        let mut gene = Gene {
            database: vec![false; sequences.len()],
            in_well: vec![Vec::new(); wells.len()],
            sequences,
            donors,
        };
        for o in of_gene {
            let sequence = number[o.sequence.as_str()];
            gene.database[sequence] |= o.is_database_allele();
            gene.in_well[o.well].push((sequence, o.count as f64));
        }
        let alleles = gene.alleles();
        found.extend(
            (0..gene.sequences.len())
                .filter(|s| alleles[*s] && !gene.database[*s])
                .map(|s| (name, gene.sequences[s])),
        );
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;

    const KNOWN: &str = "AAAA";

    fn outside(well: usize, sequence: &str, count: u64) -> Observation {
        let mut o = observation(well, "G", sequence, count);
        o.db_distance = 1;
        o
    }

    /// A plate of one gene at 100 reads per copy, a well per donor.
    /// `holds` gives the sequences of a donor with their copies; `KNOWN`
    /// is the database allele.
    fn plate(donors: usize, holds: impl Fn(usize) -> Vec<(&'static str, f64)>) -> Vec<Observation> {
        (0..donors)
            .flat_map(|donor| {
                // Between 0.8 and 1.25 times the reads, by turns.
                let depth = [0.8, 1.0, 1.25][donor % 3];
                holds(donor).into_iter().map(move |(sequence, copies)| {
                    let count = (100.0 * depth * copies).round() as u64;
                    if sequence == KNOWN {
                        observation(donor, "G", sequence, count)
                    } else {
                        outside(donor, sequence, count)
                    }
                })
            })
            .collect()
    }

    fn found(observations: &[Observation], wells: &Wells) -> Vec<String> {
        let depth = |well: usize| [0.8, 1.0, 1.25][well % 3];
        let mut found: Vec<String> =
            in_place_of_alleles(observations, &|well, _| Some(200.0 * depth(well)), wells)
                .into_iter()
                .map(|(_, sequence)| sequence.to_string())
                .collect();
        found.sort();
        found
    }

    /// Two alleles of one gene in a donor, by the number of the donor.
    fn genotype(
        donor: usize,
        of: &[(&'static str, &'static str, usize)],
    ) -> Vec<(&'static str, f64)> {
        let mut left = donor % of.iter().map(|(_, _, donors)| donors).sum::<usize>();
        for (one, other, donors) in of {
            if left < *donors {
                return if one == other {
                    vec![(*one, 2.0)]
                } else {
                    vec![(*one, 1.0), (*other, 1.0)]
                };
            }
            left -= donors;
        }
        unreachable!()
    }

    #[test]
    fn ranks_share_the_mean_of_equal_values() {
        assert_eq!(ranks(&[3.0, 1.0, 3.0, 2.0]), [3.5, 1.0, 3.5, 2.0]);
        // Equal but for the last digits of the arithmetic.
        let third = 0.1 + 0.2;
        assert_ne!(third, 0.3);
        assert_eq!(ranks(&[third, 0.0, 0.3, 0.0]), [3.5, 1.5, 3.5, 1.5]);
        assert_eq!(correlation(&[1.0, 2.0, 3.0], &[3.0, 2.0, 1.0]), Some(-1.0));
        assert_eq!(correlation(&[1.0, 1.0, 1.0], &[3.0, 2.0, 1.0]), None);
    }

    #[test]
    fn a_common_allele_outside_the_database_counts_with_its_gene() {
        // 14 donors hold it twice, 8 beside the known allele, 2 not at all.
        let of = [("AAAT", "AAAT", 14), ("AAAT", KNOWN, 8), (KNOWN, KNOWN, 2)];
        let observations = plate(24, |donor| genotype(donor, &of));
        assert_eq!(found(&observations, &Wells::one_per_donor(24)), ["AAAT"]);
    }

    #[test]
    fn a_sequence_of_another_locus_does_not() {
        // In every donor, ten times the reads of the known allele.
        let observations = plate(24, |_| vec![(KNOWN, 2.0), ("TTTT", 20.0)]);
        assert!(found(&observations, &Wells::one_per_donor(24)).is_empty());
        // In some donors once, in some twice, in some not at all, whatever
        // the donor holds of the gene (every second donor lacks one copy
        // of it): no relation.
        let observations = plate(24, |donor| {
            let mut holds = vec![(KNOWN, [2.0, 1.0][donor % 2])];
            holds.push(("TTTT", [2.0, 0.0, 1.0, 1.0][(donor / 3) % 4]));
            holds.retain(|(_, copies)| *copies > 0.0);
            holds
        });
        assert!(found(&observations, &Wells::one_per_donor(24)).is_empty());
    }

    #[test]
    fn a_copy_that_follows_an_allele_does_not() {
        // A quarter of the known allele wherever that one is.
        let of = [(KNOWN, KNOWN, 2), (KNOWN, "CCCC", 1)];
        let observations = plate(24, |donor| {
            let mut holds = genotype(donor, &of);
            let known = holds.iter().find(|(s, _)| *s == KNOWN).unwrap().1;
            holds.push(("AAAT", known / 4.0));
            holds
        });
        // CCCC, in a third of the donors beside the known allele, does.
        assert_eq!(found(&observations, &Wells::one_per_donor(24)), ["CCCC"]);
    }

    #[test]
    fn two_alleles_outside_the_database_are_found_together() {
        // The known allele is the rare one. Alone, neither of the two
        // others is clearly in its place: where a donor lacks the known
        // allele it may hold either.
        let of = [
            ("AAAT", "AAAT", 4),
            ("AAAT", "AATT", 8),
            ("AATT", "AATT", 4),
            (KNOWN, "AAAT", 3),
            (KNOWN, "AATT", 4),
            (KNOWN, KNOWN, 1),
        ];
        let observations = plate(24, |donor| genotype(donor, &of));
        let wells = Wells::one_per_donor(24);
        assert_eq!(found(&observations, &wells), ["AAAT", "AATT"]);
        // A sequence of another locus beside them is not taken along.
        let mut with_other = observations.clone();
        with_other.extend((0..24).map(|well| outside(well, "TTTT", 150 + 7 * (well as u64 % 5))));
        assert_eq!(found(&with_other, &wells), ["AAAT", "AATT"]);
    }

    #[test]
    fn the_wells_of_a_donor_are_one_point() {
        // Six donors in four wells each: 24 wells, but six points, and
        // six say nothing clearly.
        let of = [("AAAT", "AAAT", 14), ("AAAT", KNOWN, 8), (KNOWN, KNOWN, 2)];
        let observations: Vec<Observation> = plate(24, |well| genotype(well / 4 * 4, &of));
        let keys: Vec<(String, String)> = (0..24)
            .map(|well| (well.to_string(), format!("D{}", well / 4)))
            .collect();
        assert!(found(&observations, &Wells::of(&keys)).is_empty());
        assert_eq!(found(&observations, &Wells::one_per_donor(24)), ["AAAT"]);
    }
}
