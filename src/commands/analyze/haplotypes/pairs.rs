//! Two alleles at a time: what the haplotypes say of every two alleles
//! of a stretch.
//!
//! The haplotypes of a stretch answer the question that is asked most
//! often of them: of the chromosomes with this allele, how many have
//! that allele of a neighbouring gene as well? The answer is a sum over
//! the haplotypes with both.

use std::collections::BTreeMap;

use super::cohort::{Gene, State};
use super::limits::{self, Chromosomes, Share};
use super::run::Run;

/// What the haplotypes of a stretch say of two states of two of its
/// genes.
#[derive(Debug, Clone, PartialEq)]
pub struct Together {
    /// The places of the two genes in the stretch, the first before the second.
    pub genes: (usize, usize),
    pub states: (State, State),
    /// The chromosomes with the first state, with the second, with both.
    pub chromosomes: (f64, f64, f64),
    /// The donors in whom both are seen. `None` when one of the two is
    /// "no allele", which is not seen.
    pub donors_both: Option<usize>,
    /// The donors in whom the two are sure to be on one chromosome. Of
    /// two alleles, these are donors in whom both are seen: one in whom
    /// an allele is only taken to have been missed is not sure to carry
    /// it.
    pub donors_sure: usize,
}

impl Together {
    /// The chromosomes that would carry both if the two had nothing to
    /// do with each other, of `all` chromosomes.
    pub fn expected(&self, all: f64) -> f64 {
        self.chromosomes.0 * self.chromosomes.1 / all
    }

    /// The chromosomes with both, as they are written.
    pub fn both(&self) -> Chromosomes {
        limits::chromosomes(self.chromosomes.2)
    }

    /// The share of the chromosomes with the first that carry the second
    /// as well, and of those with the second that carry the first.
    pub fn shares(&self) -> (Share, Share) {
        let (of_a, of_b, both) = self.chromosomes;
        (limits::share(both, of_a), limits::share(both, of_b))
    }

    /// Whether the first comes with the second, and the second with the
    /// first. One comes with the other when nearly all chromosomes with
    /// it carry the other, few of the chromosomes without it do, and
    /// enough carry both for a haplotype to count (`min_chromosomes`).
    /// Each of the three is decided on the number as it is written
    /// ([`limits`]).
    pub fn comes_with(&self, all: f64, min_chromosomes: usize) -> (bool, bool) {
        let (of_a, of_b, both) = self.chromosomes;
        let enough = self.both().on_at_least(min_chromosomes);
        let comes = |of_one: f64, of_other: f64| {
            let without = all - of_one;
            enough
                && limits::share(both, of_one).nearly_all()
                && limits::chromosomes(without).any()
                && limits::share(of_other - both, without).few()
        };
        (comes(of_a, of_b), comes(of_b, of_a))
    }
}

/// Every two states of two of the genes of a run that lie together on a
/// chromosome, gene pair by gene pair along the run, those on most
/// chromosomes first.
pub fn together(run: &Run, genes: &[Gene]) -> Vec<Together> {
    let size = genes.len();
    let mut list = Vec::new();
    for first in 0..size {
        let mut of_first: BTreeMap<State, f64> = BTreeMap::new();
        for (haplotype, &chromosomes) in run.haplotypes.iter().zip(&run.chromosomes) {
            *of_first.entry(haplotype[first]).or_default() += chromosomes;
        }
        for second in (first + 1)..size {
            let mut of_second: BTreeMap<State, f64> = BTreeMap::new();
            let mut both: BTreeMap<(State, State), f64> = BTreeMap::new();
            for (haplotype, &chromosomes) in run.haplotypes.iter().zip(&run.chromosomes) {
                *of_second.entry(haplotype[second]).or_default() += chromosomes;
                *both
                    .entry((haplotype[first], haplotype[second]))
                    .or_default() += chromosomes;
            }
            let (gene_a, gene_b) = (&genes[first], &genes[second]);
            // Whether a donor shows both: "no allele" is never shown.
            let shows = |donor: usize, (x, y): (State, State)| {
                gene_a.seen[donor].contains(&x) && gene_b.seen[donor].contains(&y)
            };
            // For every donor, how likely it is that one of its two
            // chromosomes has both.
            let mut sure: BTreeMap<(State, State), usize> = BTreeMap::new();
            for (donor, (pairs, likely)) in run.pairs.iter().zip(&run.likely).enumerate() {
                let mut chance: BTreeMap<(State, State), f64> = BTreeMap::new();
                for (pair, &weight) in pairs.iter().zip(likely) {
                    let a = &run.haplotypes[pair.a as usize];
                    let b = &run.haplotypes[pair.b as usize];
                    let (on_a, on_b) = ((a[first], a[second]), (b[first], b[second]));
                    *chance.entry(on_a).or_default() += weight;
                    if on_b != on_a {
                        *chance.entry(on_b).or_default() += weight;
                    }
                }
                for (states, chance) in chance {
                    let alleles = states.0 != 0 && states.1 != 0;
                    if limits::probability(chance).sure() && (!alleles || shows(donor, states)) {
                        *sure.entry(states).or_default() += 1;
                    }
                }
            }
            let mut found: Vec<Together> = both
                .into_iter()
                .filter(|&(_, chromosomes)| limits::chromosomes(chromosomes).lie_together())
                .map(|((x, y), chromosomes)| Together {
                    genes: (first, second),
                    states: (x, y),
                    chromosomes: (of_first[&x], of_second[&y], chromosomes),
                    donors_both: (x != 0 && y != 0).then(|| {
                        (0..gene_a.seen.len())
                            .filter(|&donor| shows(donor, (x, y)))
                            .count()
                    }),
                    donors_sure: sure.get(&(x, y)).copied().unwrap_or(0),
                })
                .collect();
            // By the chromosomes as they are written; of two on as many,
            // the one whose alleles come first.
            found.sort_by(|x, y| {
                y.both()
                    .value()
                    .total_cmp(&x.both().value())
                    .then_with(|| x.states.cmp(&y.states))
            });
            list.extend(found);
        }
    }
    list
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::analyze::haplotypes::stretches::{stretches, Settings};

    fn gene(name: &str, alleles: usize, seen: Vec<Vec<State>>) -> Gene {
        Gene {
            name: name.to_string(),
            alleles: (1..=alleles).map(|k| format!("{name}*{k:02}")).collect(),
            seen,
        }
    }

    #[test]
    fn two_alleles_that_always_lie_together_are_with_each_other_on_all_their_chromosomes() {
        // Forty donors, two versions of two genes: A*01 with B*01, A*02
        // with B*02. A quarter of the donors has two of the first, a
        // quarter two of the second, half one of each.
        let mut a = Vec::new();
        for donor in 0..40 {
            a.push(match donor % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            });
        }
        let genes = vec![gene("A", 2, a.clone()), gene("B", 2, a)];
        let found = stretches(&genes, &Settings::new(0.03, 4));
        assert_eq!(found.len(), 1);
        let pairs = together(&found[0].run, &genes);
        let of = |states: (State, State)| pairs.iter().find(|pair| pair.states == states);
        for states in [(1, 1), (2, 2)] {
            let pair = of(states).expect("the two lie together");
            let (of_a, of_b, both) = pair.chromosomes;
            assert!(
                (of_a - 40.0).abs() < 1.5 && (of_b - 40.0).abs() < 1.5,
                "{pair:?}"
            );
            assert!(both / of_a > 0.97 && both / of_b > 0.97, "{pair:?}");
            // Thirty donors show both; in all of them the two are sure to be on one chromosome.
            assert_eq!(pair.donors_both, Some(30));
            assert_eq!(pair.donors_sure, 30);
            // Each comes with the other: on all its chromosomes, and on none without it.
            assert!((pair.expected(80.0) - 20.0).abs() < 1.5);
            assert_eq!(pair.comes_with(80.0, 4), (true, true));
        }
        // The other combinations are on no chromosome, and not listed.
        assert!(of((1, 2)).is_none() && of((2, 1)).is_none(), "{pairs:?}");
        // The most common first.
        assert!(pairs
            .windows(2)
            .all(|two| two[0].chromosomes.2 >= two[1].chromosomes.2));
    }

    #[test]
    fn no_allele_is_a_state_like_any_other_but_it_is_not_seen() {
        // Thirty donors with A*01 and B*01; thirty with A*02 and nothing
        // of B; thirty with all three.
        let mut a = Vec::new();
        let mut b = Vec::new();
        for donor in 0..90 {
            let (of_a, of_b): (Vec<State>, Vec<State>) = match donor % 3 {
                0 => (vec![1], vec![1]),
                1 => (vec![2], vec![]),
                _ => (vec![1, 2], vec![1]),
            };
            a.push(of_a);
            b.push(of_b);
        }
        let genes = vec![gene("A", 2, a), gene("B", 1, b)];
        let found = stretches(&genes, &Settings::new(0.03, 4));
        assert_eq!(found.len(), 1);
        let pairs = together(&found[0].run, &genes);
        let none = pairs
            .iter()
            .find(|pair| pair.states == (2, 0))
            .expect("A*02 lies on chromosomes without B");
        assert_eq!(none.donors_both, None);
        assert!(none.chromosomes.2 / none.chromosomes.0 > 0.95, "{none:?}");
        assert!(none.donors_sure >= 55, "{none:?}");
    }

    #[test]
    fn the_sure_donors_of_two_alleles_are_among_those_who_show_both() {
        // Forty donors, two versions of two genes as above; the last of
        // the twenty with one of each shows only the first allele of the
        // second gene. Its B*02 is taken to have been missed, and A*02
        // with B*02 on one chromosome is its most likely reading: but it
        // does not show the two.
        let mut a: Vec<Vec<State>> = Vec::new();
        a.extend(vec![vec![1]; 10]);
        a.extend(vec![vec![2]; 10]);
        a.extend(vec![vec![1, 2]; 20]);
        let mut b = a.clone();
        b[39] = vec![1];
        let genes = vec![gene("A", 2, a), gene("B", 2, b)];
        let found = stretches(&genes, &Settings::new(0.03, 4));
        assert_eq!(found.len(), 1);
        // The reading of the donor is sure in the model.
        let run = &found[0].run;
        let (pair, likely) = run.best_pairs()[39].expect("the donor has pairs");
        assert_eq!(
            [
                run.haplotypes[pair.a as usize].clone(),
                run.haplotypes[pair.b as usize].clone()
            ],
            [vec![1, 1], vec![2, 2]]
        );
        assert!(likely.sure(), "{likely:?}");
        let pairs = together(&found[0].run, &genes);
        let pair = pairs
            .iter()
            .find(|pair| pair.states == (2, 2))
            .expect("the two lie together");
        assert_eq!(pair.donors_both, Some(29));
        assert_eq!(pair.donors_sure, 29);
        for pair in &pairs {
            assert!(
                pair.donors_both.is_none_or(|both| pair.donors_sure <= both),
                "{pair:?}"
            );
        }
    }

    #[test]
    fn an_allele_comes_with_another_when_nearly_all_its_chromosomes_carry_it_and_chance_does_not() {
        let pair = |of_a: f64, of_b: f64, both: f64| Together {
            genes: (0, 1),
            states: (1, 1),
            chromosomes: (of_a, of_b, both),
            donors_both: None,
            donors_sure: 0,
        };
        // A rare allele always beside one on a third of the chromosomes:
        // it comes with that one, which is mostly found without it.
        assert_eq!(pair(10.0, 60.0, 10.0).comes_with(180.0, 4), (true, false));
        // The allele that nearly every chromosome has is beside it, and beside all else.
        assert_eq!(pair(10.0, 170.0, 10.0).comes_with(180.0, 4), (false, false));
        // On three quarters of its chromosomes: not nearly all.
        assert_eq!(pair(20.0, 30.0, 15.0).comes_with(180.0, 4), (false, false));
        assert_eq!(pair(20.0, 20.0, 18.0).comes_with(180.0, 4), (true, true));
        // The two common alleles of two genes that always go together.
        assert_eq!(pair(108.0, 108.0, 108.0).comes_with(180.0, 4), (true, true));
        // An allele that every chromosome has comes with nothing, and nothing with it.
        assert_eq!(pair(180.0, 60.0, 60.0).comes_with(180.0, 4), (false, false));
        // Two alleles on one chromosome of the cohort: too few to say.
        assert_eq!(pair(1.0, 1.0, 1.0).comes_with(180.0, 4), (false, false));
        assert_eq!(pair(1.0, 1.0, 1.0).comes_with(180.0, 1), (true, true));
    }

    #[test]
    fn what_comes_with_what_is_decided_on_the_numbers_as_they_are_written() {
        let pair = |of_a: f64, of_b: f64, both: f64| Together {
            genes: (0, 1),
            states: (1, 1),
            chromosomes: (of_a, of_b, both),
            donors_both: None,
            donors_sure: 0,
        };
        // Four chromosomes carry both, and the sums come out a hair
        // under: written as 4.0 of 4.0, the two are on four chromosomes
        // and each is on all chromosomes of the other.
        let hair = 1e-9;
        let on_four = pair(4.0 - hair, 4.0 - 2.0 * hair, 4.0 - 3.0 * hair);
        assert_eq!(on_four.both().value(), 4.0);
        assert_eq!(
            (on_four.shares().0.value(), on_four.shares().1.value()),
            (1.0, 1.0)
        );
        assert_eq!(on_four.comes_with(40.0, 4), (true, true));
        // 3.94 are written as 3.9: not on four.
        assert_eq!(pair(3.94, 3.94, 3.94).comes_with(40.0, 4), (false, false));
        // Nine of ten chromosomes with the first carry the second: 0.9,
        // nearly all, whether the division gives 0.9 or a hair less.
        assert_eq!(pair(10.0, 9.0, 9.0).comes_with(40.0, 4), (true, true));
        assert_eq!(
            pair(10.0, 9.0, 9.0 - hair).comes_with(40.0, 4),
            (true, true)
        );
        assert_eq!(pair(10.0, 9.0, 8.99).comes_with(40.0, 4), (false, true));
        // Of the thirty chromosomes without the first, twelve carry the
        // second: 0.4, few; a hair more is still written as 0.4.
        assert_eq!(pair(10.0, 22.0, 10.0).comes_with(40.0, 4), (true, false));
        assert_eq!(
            pair(10.0, 22.0 + hair, 10.0).comes_with(40.0, 4),
            (true, false)
        );
        assert_eq!(pair(10.0, 22.1, 10.0).comes_with(40.0, 4), (false, false));
        // An allele that all chromosomes carry, to the digit that is
        // written, is found without nothing.
        let on_all = pair(40.0 - hair, 40.0 - hair, 40.0 - hair);
        assert_eq!(on_all.comes_with(40.0, 4), (false, false));
    }
}
