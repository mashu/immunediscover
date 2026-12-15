//! Two alleles at a time: what the haplotypes say of every two alleles
//! of a stretch, and the alleles of one gene that are found in the same
//! donors.
//!
//! The haplotypes of a stretch answer the question that is asked most
//! often of them: of the chromosomes with this allele, how many have
//! that allele of a neighbouring gene as well? The answer is a sum over
//! the haplotypes with both.
//!
//! Two alleles of one gene are another matter. A chromosome is taken to
//! have one allele of a gene, so no haplotype has both. When they are
//! found in the same donors more often than chance brings about, either
//! the gene is there twice on a chromosome, or one of the two is no
//! allele of the gene.

use std::collections::BTreeMap;

use super::limits::{self, Chromosomes, Share, Support};
use super::model::{Gene, State};
use super::stretches::Stretch;
use super::Found;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::stats::hypergeometric::upper_tail;
use crate::stats::multiple_testing::benjamini_hochberg;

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

/// Every two states of two genes of a stretch that lie together on a
/// chromosome, gene pair by gene pair along the stretch, those on most
/// chromosomes first.
pub fn together(stretch: &Stretch, genes: &[Gene]) -> Vec<Together> {
    let run = &stretch.run;
    let size = stretch.last - stretch.first + 1;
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
            let (gene_a, gene_b) = (
                &genes[stretch.first + first],
                &genes[stretch.first + second],
            );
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

/// One row for every two alleles of a stretch that lie together on a
/// chromosome.
pub(super) fn pairs_frame(found: &[Found], min_chromosomes: usize) -> Result<Frame> {
    let mut locus: Vec<&str> = Vec::new();
    let mut stretch_id: Vec<Option<i64>> = Vec::new();
    let mut gene_a: Vec<&str> = Vec::new();
    let mut allele_a: Vec<&str> = Vec::new();
    let mut gene_b: Vec<&str> = Vec::new();
    let mut allele_b: Vec<&str> = Vec::new();
    let mut chromosomes_a: Vec<Option<f64>> = Vec::new();
    let mut chromosomes_b: Vec<Option<f64>> = Vec::new();
    let mut chromosomes_both: Vec<Option<f64>> = Vec::new();
    let mut expected: Vec<Option<f64>> = Vec::new();
    let mut a_with_b: Vec<Option<f64>> = Vec::new();
    let mut b_with_a: Vec<Option<f64>> = Vec::new();
    let mut donors_both: Vec<Option<i64>> = Vec::new();
    let mut donors_sure: Vec<Option<i64>> = Vec::new();
    let mut a_comes_with_b: Vec<bool> = Vec::new();
    let mut b_comes_with_a: Vec<bool> = Vec::new();
    let mut support: Vec<&str> = Vec::new();
    let mut id = 0;
    for one in found {
        for stretch in &one.stretches {
            id += 1;
            let all = stretch.run.all_chromosomes();
            for pair in together(stretch, &one.genes) {
                let a = &one.genes[stretch.first + pair.genes.0];
                let b = &one.genes[stretch.first + pair.genes.1];
                let (of_a, of_b, _) = pair.chromosomes;
                let shares = pair.shares();
                locus.push(one.locus.as_deref().unwrap_or(""));
                stretch_id.push(Some(id));
                gene_a.push(&a.name);
                allele_a.push(a.name_of(pair.states.0));
                gene_b.push(&b.name);
                allele_b.push(b.name_of(pair.states.1));
                chromosomes_a.push(Some(limits::chromosomes(of_a).value()));
                chromosomes_b.push(Some(limits::chromosomes(of_b).value()));
                chromosomes_both.push(Some(pair.both().value()));
                expected.push(Some(limits::chromosomes(pair.expected(all)).value()));
                a_with_b.push(Some(shares.0.value()));
                b_with_a.push(Some(shares.1.value()));
                donors_both.push(pair.donors_both.map(|donors| donors as i64));
                donors_sure.push(Some(pair.donors_sure as i64));
                let comes = pair.comes_with(all, min_chromosomes);
                a_comes_with_b.push(comes.0);
                b_comes_with_a.push(comes.1);
                support.push(Support::of(pair.donors_sure).word());
            }
        }
    }
    Frame::from_columns([
        ("locus", Column::from_strings(locus)),
        ("stretch_id", Column::Int(stretch_id)),
        ("gene_a", Column::from_strings(gene_a)),
        ("allele_a", Column::from_strings(allele_a)),
        ("gene_b", Column::from_strings(gene_b)),
        ("allele_b", Column::from_strings(allele_b)),
        ("chromosomes_a", Column::Float(chromosomes_a)),
        ("chromosomes_b", Column::Float(chromosomes_b)),
        ("chromosomes_both", Column::Float(chromosomes_both)),
        ("chromosomes_both_expected", Column::Float(expected)),
        ("a_with_b", Column::Float(a_with_b)),
        ("b_with_a", Column::Float(b_with_a)),
        ("donors_both", Column::Int(donors_both)),
        ("donors_sure", Column::Int(donors_sure)),
        ("a_comes_with_b", Column::from_bools(a_comes_with_b)),
        ("b_comes_with_a", Column::from_bools(b_comes_with_a)),
        ("support", Column::from_strings(support)),
    ])
}

/// Two alleles of one gene that are seen in the same donor.
#[derive(Debug, Clone, PartialEq)]
pub struct OneGene {
    /// The place of the gene among the genes given.
    pub gene: usize,
    pub states: (State, State),
    /// The donors with the first allele, with the second, with both.
    pub donors: (usize, usize, usize),
    /// The donors with both, if the two had nothing to do with each other.
    pub expected: f64,
    /// The probability of this many donors with both, or more, by chance.
    pub p_value: f64,
    /// The same, adjusted for the number of pairs compared.
    pub q_value: f64,
}

impl OneGene {
    pub fn more_than_chance(&self) -> bool {
        limits::more_than_chance(self.q_value)
    }
}

/// The probability that two alleles in `of_a` and `of_b` of `all` donors
/// are together in `both` donors or more by chance (the upper tail of
/// the hypergeometric distribution).
fn by_chance(all: usize, of_a: usize, of_b: usize, both: usize) -> f64 {
    if both == 0 {
        return 1.0;
    }
    upper_tail(of_a as u64, (all - of_a) as u64, of_b as u64, both as i64)
}

/// Every two alleles of one gene that are seen in the same donor, gene
/// by gene in the order given. The q-values count every two alleles of
/// a gene, those that share no donor too.
pub fn of_one_gene(genes: &[&Gene]) -> Vec<OneGene> {
    let mut list = Vec::new();
    for (at, gene) in genes.iter().enumerate() {
        let all = gene.seen.len();
        let count =
            |with: &dyn Fn(&[State]) -> bool| gene.seen.iter().filter(|seen| with(seen)).count();
        let alleles = gene.alleles.len() as State;
        for a in 1..=alleles {
            let of_a = count(&|seen| seen.contains(&a));
            for b in (a + 1)..=alleles {
                let of_b = count(&|seen| seen.contains(&b));
                let both = count(&|seen| seen.contains(&a) && seen.contains(&b));
                list.push(OneGene {
                    gene: at,
                    states: (a, b),
                    donors: (of_a, of_b, both),
                    expected: of_a as f64 * of_b as f64 / all.max(1) as f64,
                    p_value: by_chance(all, of_a, of_b, both),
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

/// One row for every two alleles of one gene that are seen in the same
/// donor.
pub(super) fn same_gene_frame(genes: &[&Gene], pairs: &[OneGene]) -> Result<Frame> {
    let name = |pair: &OneGene, state: State| genes[pair.gene].name_of(state);
    let count = |of: &dyn Fn(&OneGene) -> usize| {
        Column::Int(pairs.iter().map(|pair| Some(of(pair) as i64)).collect())
    };
    Frame::from_columns([
        (
            "gene",
            Column::from_strings(pairs.iter().map(|pair| genes[pair.gene].name.as_str())),
        ),
        (
            "allele_a",
            Column::from_strings(pairs.iter().map(|pair| name(pair, pair.states.0))),
        ),
        (
            "allele_b",
            Column::from_strings(pairs.iter().map(|pair| name(pair, pair.states.1))),
        ),
        ("donors_a", count(&|pair| pair.donors.0)),
        ("donors_b", count(&|pair| pair.donors.1)),
        ("donors_both", count(&|pair| pair.donors.2)),
        (
            "donors_both_expected",
            Column::Float(
                pairs
                    .iter()
                    .map(|pair| Some(crate::frame::round_digits(pair.expected, 1)))
                    .collect(),
            ),
        ),
        (
            "p_value",
            Column::Float(pairs.iter().map(|pair| Some(pair.p_value)).collect()),
        ),
        (
            "q_value",
            Column::Float(pairs.iter().map(|pair| Some(pair.q_value)).collect()),
        ),
        (
            "more_than_chance",
            Column::from_bools(pairs.iter().map(OneGene::more_than_chance)),
        ),
    ])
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
        let pairs = together(&found[0], &genes);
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
        let pairs = together(&found[0], &genes);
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
        let pairs = together(&found[0], &genes);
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
    fn two_alleles_of_a_gene_in_the_same_donors() {
        // Twenty donors. The second allele is seen only with the first,
        // in eight of the ten donors with it; the third is on the other
        // chromosome of some.
        let seen: Vec<Vec<State>> = (0..20)
            .map(|donor| match donor {
                0..=7 => vec![1, 2],
                8 | 9 => vec![1],
                10..=13 => vec![3],
                _ => vec![],
            })
            .collect();
        let one = gene("A", 3, seen);
        let pairs = of_one_gene(&[&one]);
        // Only the pair that shares a donor is listed.
        assert_eq!(pairs.len(), 1);
        let pair = &pairs[0];
        assert_eq!((pair.gene, pair.states), (0, (1, 2)));
        assert_eq!(pair.donors, (10, 8, 8));
        assert!((pair.expected - 4.0).abs() < 1e-12);
        // 8 of 8 among the 10 of 20: C(10,8) / C(20,8).
        assert!(
            (pair.p_value - 45.0 / 125970.0).abs() < 1e-12,
            "{}",
            pair.p_value
        );
        // Three pairs were compared.
        assert!((pair.q_value - 3.0 * pair.p_value).abs() < 1e-12);
        assert!(pair.more_than_chance());

        let frame = same_gene_frame(&[&one], &pairs).unwrap();
        assert_eq!(
            frame.names(),
            [
                "gene",
                "allele_a",
                "allele_b",
                "donors_a",
                "donors_b",
                "donors_both",
                "donors_both_expected",
                "p_value",
                "q_value",
                "more_than_chance"
            ]
        );
        assert_eq!(frame.nrows(), 1);
    }

    #[test]
    fn two_alleles_on_the_two_chromosomes_of_a_donor_are_not_more_than_chance() {
        // Two alleles of a gene, a quarter of the donors with each alone
        // and half with both: what one allele on each chromosome gives.
        let seen: Vec<Vec<State>> = (0..40)
            .map(|donor| match donor % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            })
            .collect();
        let pairs = of_one_gene(&[&gene("A", 2, seen)]);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].donors, (30, 30, 20));
        assert!(!pairs[0].more_than_chance());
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
