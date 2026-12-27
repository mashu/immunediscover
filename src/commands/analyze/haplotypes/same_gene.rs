//! Two alleles of one gene in the same donors.
//!
//! A chromosome is taken to have one allele of a gene. A donor with two
//! alleles then has one on each chromosome, and how often two alleles
//! meet in a donor follows from how common they are: the chromosomes of
//! the cohort are paired at random, two to a donor. When they meet more
//! often, either the gene is there twice on a chromosome, or one of the
//! two is no allele of the gene but rides with one.
//!
//! Donors who show nothing of the gene have no part in this: that a
//! gene failed in some wells, or is lacking on some chromosomes, says
//! nothing of how its alleles go together, and must not make every two
//! of them look as if they did.

use std::collections::HashSet;

use super::cohort::{Gene, State};
use super::limits;
use crate::stats::multiple_testing::benjamini_hochberg;
use crate::stats::pairing::{expected_mixed_pairs, mixed_pairs_upper_tail};

/// Two alleles of one gene that are seen in the same donor.
#[derive(Debug, Clone, PartialEq)]
pub struct OneGene<'a> {
    pub gene: &'a Gene,
    pub states: (State, State),
    /// The donors with the first allele, with the second, with both.
    pub donors: (usize, usize, usize),
    /// The donors with both, if chromosomes with one allele each were
    /// paired at random.
    pub expected: f64,
    /// The probability of this many donors with both, or more, by chance.
    pub p_value: f64,
    /// The same, adjusted for the number of pairs compared.
    pub q_value: f64,
}

impl OneGene<'_> {
    pub fn more_than_chance(&self) -> bool {
        limits::more_than_chance(self.q_value)
    }

    pub fn far_more_than_chance(&self) -> bool {
        limits::far_more_than_chance(self.q_value)
    }

    /// The two alleles, and in how many of the donors who could have both
    /// they are together: `A*01 and A*02 (40 of the 41 donors with the
    /// rarer one have both)`.
    pub fn in_words(&self) -> String {
        let (with_a, with_b, with_both) = self.donors;
        format!(
            "{} and {} ({with_both} of the {} donors with the rarer one have both)",
            self.gene.name_of(self.states.0),
            self.gene.name_of(self.states.1),
            with_a.min(with_b),
        )
    }
}

/// Of every gene among `pairs` the pair that is the least by chance, the
/// clearest first.
pub fn clearest_of_each_gene<'p, 'a: 'p>(
    pairs: impl Iterator<Item = &'p OneGene<'a>>,
) -> Vec<&'p OneGene<'a>> {
    let mut clearest: Vec<&OneGene> = pairs.collect();
    clearest.sort_by(|x, y| x.p_value.total_cmp(&y.p_value));
    let mut genes = HashSet::new();
    clearest.retain(|pair| genes.insert(pair.gene.name.as_str()));
    clearest
}

/// The chromosomes that the alleles seen of a gene account for: both of
/// a donor who shows a single allele, one for each of several.
///
/// Where the other chromosome of a donor with one allele lacks the gene,
/// or its allele was missed, this counts the allele once too often. The
/// two then seem more common than they are, and more donors with both
/// are taken to be chance: a gene is not called doubled because of it.
struct Copies<'a> {
    gene: &'a Gene,
    all: usize,
}

impl<'a> Copies<'a> {
    fn of(gene: &'a Gene) -> Self {
        let all: usize = gene.seen.iter().map(|seen| Self::in_donor(seen).1).sum();
        Copies {
            gene,
            // Two to a donor: a donor with three alleles leaves one over.
            all: all.next_multiple_of(2),
        }
    }

    /// The chromosomes of a donor for each allele seen, and for all.
    fn in_donor(seen: &[State]) -> (usize, usize) {
        match seen.len() {
            1 => (2, 2),
            alleles => (1, alleles),
        }
    }

    fn with(&self, state: State) -> usize {
        let with = self.gene.seen.iter().filter(|seen| seen.contains(&state));
        with.map(|seen| Self::in_donor(seen).0).sum()
    }
}

/// Every two alleles of one gene that are seen in the same donor, gene
/// by gene in the order given. The q-values count every two alleles of
/// a gene, those that share no donor too.
pub fn of_one_gene<'a>(genes: impl IntoIterator<Item = &'a Gene>) -> Vec<OneGene<'a>> {
    let mut list = Vec::new();
    for gene in genes {
        let copies = Copies::of(gene);
        let count =
            |with: &dyn Fn(&[State]) -> bool| gene.seen.iter().filter(|seen| with(seen)).count();
        let alleles: Vec<(State, usize, usize)> = (1..=gene.alleles.len() as State)
            .map(|state| {
                let donors = count(&|seen| seen.contains(&state));
                (state, donors, copies.with(state))
            })
            .collect();
        for (at, &(a, of_a, copies_a)) in alleles.iter().enumerate() {
            for &(b, of_b, copies_b) in &alleles[at + 1..] {
                let both = count(&|seen| seen.contains(&a) && seen.contains(&b));
                list.push(OneGene {
                    gene,
                    states: (a, b),
                    donors: (of_a, of_b, both),
                    expected: expected_mixed_pairs(copies.all, copies_a, copies_b),
                    p_value: mixed_pairs_upper_tail(copies.all, copies_a, copies_b, both),
                    q_value: 1.0,
                });
            }
        }
    }
    let p_values: Vec<f64> = list.iter().map(|pair| pair.p_value).collect();
    for (pair, q_value) in list.iter_mut().zip(benjamini_hochberg(&p_values)) {
        pair.q_value = q_value;
    }
    list.retain(|pair| pair.donors.2 > 0);
    list
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gene(alleles: usize, seen: Vec<Vec<State>>) -> Gene {
        Gene {
            name: "A".to_string(),
            alleles: (1..=alleles).map(|k| format!("A*{k:02}")).collect(),
            seen,
        }
    }

    /// Eighty donors whose chromosomes have one of two alleles each, both
    /// as common: a quarter of the donors with each alone, half with both.
    fn one_on_each_chromosome() -> Vec<Vec<State>> {
        (0..80)
            .map(|donor| match donor % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            })
            .collect()
    }

    #[test]
    fn two_alleles_on_the_two_chromosomes_of_a_donor_are_not_more_than_chance() {
        let one = gene(2, one_on_each_chromosome());
        let pairs = of_one_gene([&one]);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].donors, (60, 60, 40));
        // Eighty chromosomes with each allele, of 160: half the donors
        // have both by chance, and half do.
        assert!((pairs[0].expected - 80.0 * 80.0 / 159.0).abs() < 1e-12);
        assert!(pairs[0].p_value > 0.4, "{pairs:?}");
        assert!(!pairs[0].more_than_chance());
    }

    #[test]
    fn a_gene_that_failed_in_some_wells_does_not_put_its_alleles_together() {
        // The same donors, and twenty-five more of whom nothing of the
        // gene was seen: a poor well, or no such gene.
        let mut seen = one_on_each_chromosome();
        seen.extend(vec![vec![]; 25]);
        let one = gene(2, seen);
        let pairs = of_one_gene([&one]);
        assert!(!pairs[0].more_than_chance(), "{pairs:?}");
        // They say nothing of the two alleles, and change nothing.
        let without = gene(2, one_on_each_chromosome());
        let without = of_one_gene([&without]);
        assert_eq!(
            (pairs[0].p_value, pairs[0].expected),
            (without[0].p_value, without[0].expected)
        );
    }

    #[test]
    fn two_that_are_always_together_are_more_than_chance_however_common_they_are() {
        // Half of the donors have both, the others nothing of the gene:
        // it is there twice on the chromosomes that have it.
        let always = gene(2, [vec![vec![1, 2]; 40], vec![vec![]; 40]].concat());
        let pairs = of_one_gene([&always]);
        assert_eq!(pairs[0].donors, (40, 40, 40));
        assert!(pairs[0].p_value < 1e-9, "{pairs:?}");
        assert!(pairs[0].more_than_chance());
    }

    #[test]
    fn a_sequence_that_rides_with_an_allele_is_more_than_chance() {
        // Twenty donors. The second is seen only with the first, in eight
        // of the ten donors with it; the third is on the other
        // chromosomes.
        let seen: Vec<Vec<State>> = (0..20)
            .map(|donor| match donor {
                0..=7 => vec![1, 2],
                8 | 9 => vec![1],
                10..=13 => vec![3],
                _ => vec![],
            })
            .collect();
        let one = gene(3, seen);
        let pairs = of_one_gene([&one]);
        // Only the pair that shares a donor is listed.
        assert_eq!(pairs.len(), 1);
        let pair = &pairs[0];
        assert_eq!(pair.states, (1, 2));
        assert_eq!(pair.donors, (10, 8, 8));
        // Twelve chromosomes with the first, eight with the second, eight
        // with the third: 96 of 27 pairs a chromosome can be in.
        assert!((pair.expected - 96.0 / 27.0).abs() < 1e-12);
        assert!(pair.p_value < 0.01, "{pair:?}");
        // Three pairs were compared.
        assert!((pair.q_value - 3.0 * pair.p_value).abs() < 1e-12);
        assert!(pair.more_than_chance());
    }

    #[test]
    fn a_donor_with_three_alleles_counts_with_one_chromosome_for_each() {
        let one = gene(3, vec![vec![1, 2, 3], vec![1], vec![]]);
        let copies = Copies::of(&one);
        // Three and two make five; six are three pairs.
        assert_eq!(copies.all, 6);
        assert_eq!((copies.with(1), copies.with(2), copies.with(3)), (3, 1, 1));
    }
}
