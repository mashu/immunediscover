//! What the donors of a cohort probably carry, found by sampling.
//!
//! What one donor carries is weighed by what all others do
//! ([`super::pool`]), and what they carry is not known either. So the
//! donors are gone through again and again, and each is given one of the
//! pairs of haplotypes it can have, drawn by how probable it is as the
//! others stand (Gibbs sampling). After a while, the donors are found in
//! every state as often as that state is probable, and how probable a
//! pair is for a donor is its mean weight over the sweeps.
//!
//! Donor by donor, a haplotype that many of them carry does not change:
//! the first to go over to another version of it would be alone with a
//! new haplotype. But when all who carry it have a second chromosome
//! with a gene, nothing seen of them says whether the haplotype has the
//! gene too. So the haplotypes are gone through as well, and each is
//! given one of its versions, which differ from it at one gene, for all
//! its chromosomes at once ([`Pool::rewrite`]).
//!
//! The numbers are drawn from a fixed seed: the same table gives the
//! same result. Nothing here depends on the order in which donors are
//! named; donors of whom the same was seen are told the same, the mean
//! of what was found for each.

use std::collections::BTreeMap;

use rayon::prelude::*;

use super::cohort::State;
use super::pool::{Novelty, Pair, Pool};
use crate::stats::random::Random;

/// How long the donors are gone through.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Effort {
    /// Sweeps over all donors before anything is counted.
    pub lead: usize,
    /// Sweeps that are counted while a run is still being built.
    pub building: usize,
    /// Sweeps of each of the [`SAMPLES`] of a finished run before they are
    /// held against one another; twice as many each time they do not agree,
    pub finishing: usize,
    /// and no more than this.
    pub most: usize,
}

impl Effort {
    /// What the command works with. Chosen: a run is built on from where
    /// it stood, so that few sweeps lead it back to what is usual. With
    /// half as many sweeps while building, and with three times as many,
    /// the donors of simulated cohorts that were said to be sure were
    /// right as often (91 and 92 in 100, and 92 with these). With a
    /// quarter of the most, the samples of 4 in 14 stretches had not come
    /// to agree, with this those of all had; what was said of the donors
    /// was right as often, so that no more is asked for.
    pub const USUAL: Effort = Effort {
        lead: 50,
        building: 200,
        finishing: 500,
        most: 16_000,
    };
}

/// Samples of a finished run, each begun elsewhere. Chosen: one that is
/// caught in a corner stands out against three others.
const SAMPLES: u64 = 4;

/// Samples agree when none says otherwise than the mean of all for more
/// than this share of the probability of any donor. Chosen: a donor who
/// is sure by all of them together, with nine in ten, then has that pair
/// with eight in ten or more by each.
const AGREE: f64 = 0.1;

/// Pools drawn from what the donors carry one by one, for the bits of a
/// run ([`Question::bits`]). Chosen: with forty, the bits of a run
/// scatter by 1 to 3 from one seed of the random numbers to another, and
/// those of a run of ten genes or more by 3 to 7 (96 donors; 500 bits
/// with two genes, 2500 with fourteen). Two ways to cut a locus that
/// differ by less describe it equally well.
const DRAWN_APART: usize = 40;

/// After so many sweeps over the donors, the haplotypes are gone through
/// once, and the probability of the pool is taken. Chosen: going through
/// the haplotypes takes about as long as a few sweeps, and from one
/// sweep to the next the probability hardly changes.
const EVERY: usize = 5;

/// The versions of haplotypes: those that differ from one another at a
/// single gene.
pub struct Versions {
    /// Gene by gene, for every haplotype, the number of its group,
    group: Vec<Vec<usize>>,
    /// and the groups: haplotypes that are the same everywhere else.
    groups: Vec<Vec<Vec<u32>>>,
}

impl Versions {
    pub fn among(haplotypes: &[Vec<State>]) -> Self {
        let genes = 0..haplotypes.first().map_or(0, Vec::len);
        let (group, groups) = genes
            .into_par_iter()
            .map(|gene| {
                let elsewhere = |at: u32| {
                    let states = &haplotypes[at as usize];
                    (&states[..gene], &states[gene + 1..])
                };
                let mut order: Vec<u32> = (0..haplotypes.len() as u32).collect();
                order.sort_by(|&x, &y| elsewhere(x).cmp(&elsewhere(y)));
                let groups: Vec<Vec<u32>> = order
                    .chunk_by(|&x, &y| elsewhere(x) == elsewhere(y))
                    .map(<[u32]>::to_vec)
                    .collect();
                let mut group = vec![0; haplotypes.len()];
                for (number, of_group) in groups.iter().enumerate() {
                    for &haplotype in of_group {
                        group[haplotype as usize] = number;
                    }
                }
                (group, groups)
            })
            .unzip();
        Versions { group, groups }
    }

    /// The versions of a haplotype at a gene, itself among them.
    fn of(&self, haplotype: u32, gene: usize) -> &[u32] {
        &self.groups[gene][self.group[gene][haplotype as usize]]
    }
}

/// The donors of a cohort, and what each can have over a run of genes.
#[derive(Clone, Copy)]
pub struct Question<'a> {
    pub haplotypes: &'a [Vec<State>],
    pub versions: &'a Versions,
    /// Gene by gene, the share of the chromosomes with each state.
    pub shares: &'a [&'a [f64]],
    pub novelty: &'a Novelty,
    /// For every donor, the pairs of haplotypes it can have, in the order
    /// of their haplotypes.
    pub pairs: &'a [Vec<Pair>],
    /// For every donor, a number that donors have in common of whom the
    /// same was seen: they can have the same pairs.
    pub alike: &'a [usize],
}

/// What was found for the donors.
#[derive(Debug, Clone)]
pub struct Found {
    /// For every donor, how probable each of its pairs is.
    pub likely: Vec<Vec<f64>>,
    /// The same as far as going through the haplotypes tells: a pair that
    /// is only reached when all who carry a haplotype go over to another
    /// version of it is as probable as this says, however seldom they
    /// did.
    pub together: Vec<Vec<f64>>,
    /// The pair each donor had in the end, for a sample to go on from.
    pub now: Vec<usize>,
    /// The bits it takes to describe the cohort over the run
    /// ([`Question::bits`]).
    pub bits: f64,
}

/// The donors as one sample has them.
struct Chain<'a> {
    question: Question<'a>,
    pool: Pool<'a>,
    now: Vec<usize>,
    random: Random,
    weights: Vec<f64>,
    /// For every pair of every donor, its share of the weight, added up
    /// over the sweeps that are counted,
    likely: Vec<Vec<f64>>,
    /// and over the times the haplotypes were gone through between them.
    together: Vec<Vec<f64>>,
    swept: usize,
    counted: usize,
    /// The logarithm of the probability of the cohort and of what its
    /// donors carry, added up.
    ln: f64,
    ln_counted: usize,
}

impl<'a> Chain<'a> {
    fn from(question: Question<'a>, now: Vec<usize>, random: Random) -> Self {
        let mut pool = Pool::empty(question.haplotypes, question.shares, question.novelty);
        for (pairs, &now) in question.pairs.iter().zip(&now) {
            pool.add(&pairs[now]);
        }
        let none: Vec<Vec<f64>> = question
            .pairs
            .iter()
            .map(|pairs| vec![0.0; pairs.len()])
            .collect();
        Chain {
            pool,
            now,
            random,
            weights: Vec::new(),
            likely: none.clone(),
            together: none,
            swept: 0,
            counted: 0,
            ln: 0.0,
            ln_counted: 0,
            question,
        }
    }

    /// Go through the haplotypes once: each is given, gene by gene, one
    /// of its versions there, for all its chromosomes at once.
    fn rewrite(&mut self, counted: bool) {
        let pairs = self.question.pairs;
        let mut carriers: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (donor, (pairs, &now)) in pairs.iter().zip(&self.now).enumerate() {
            let Pair { a, b, .. } = pairs[now];
            carriers.entry(a).or_default().push(donor);
            if a != b {
                carriers.entry(b).or_default().push(donor);
            }
        }
        for (mut haplotype, donors) in carriers {
            for gene in 0..self.question.shares.len() {
                let versions = self.question.versions.of(haplotype, gene);
                if versions.len() == 1 {
                    continue;
                }
                let seen: Vec<f64> = versions
                    .iter()
                    .map(|&version| self.seen_with(&donors, haplotype, version))
                    .collect();
                let mut weights = Vec::new();
                let random = &mut self.random;
                let next = self
                    .pool
                    .rewrite(haplotype, versions, &seen, |of_each, total| {
                        weights = of_each.iter().map(|weight| weight / total).collect();
                        random.place(of_each, total)
                    });
                if counted {
                    self.count_together(&donors, haplotype, versions, &weights);
                }
                let version = versions[next];
                for &donor in &donors {
                    if let Some(at) = self.instead(donor, haplotype, version) {
                        self.now[donor] = at;
                    }
                }
                haplotype = version;
            }
        }
    }

    /// Add up how probable the versions of a `haplotype` are for the
    /// donors who carry it.
    fn count_together(
        &mut self,
        donors: &[usize],
        haplotype: u32,
        versions: &[u32],
        weights: &[f64],
    ) {
        for (&version, &weight) in versions.iter().zip(weights) {
            if weight == 0.0 || version == haplotype {
                continue;
            }
            for &donor in donors {
                if let Some(at) = self.instead(donor, haplotype, version) {
                    self.together[donor][at] += weight;
                }
            }
        }
    }

    /// The pair a donor has when its `haplotype` is another version of
    /// it, if it can have that.
    fn instead(&self, donor: usize, haplotype: u32, version: u32) -> Option<usize> {
        let pairs = &self.question.pairs[donor];
        let Pair { a, b, .. } = pairs[self.now[donor]];
        let now = |one: u32| if one == haplotype { version } else { one };
        let pair = Pair::of(now(a), now(b), 0.0).place();
        pairs.binary_search_by_key(&pair, Pair::place).ok()
    }

    /// The chance of what was seen of these donors, who all have a
    /// `haplotype`, when it is another version of it: beside the chance
    /// as it is.
    fn seen_with(&self, donors: &[usize], haplotype: u32, version: u32) -> f64 {
        let mut seen = 1.0;
        for &donor in donors {
            let Some(at) = self.instead(donor, haplotype, version) else {
                return 0.0;
            };
            let pairs = &self.question.pairs[donor];
            seen *= pairs[at].chance / pairs[self.now[donor]].chance;
        }
        seen
    }

    /// Go through the donors once.
    fn sweep(&mut self, counted: bool) {
        for (donor, pairs) in self.question.pairs.iter().enumerate() {
            let (random, likely) = (&mut self.random, &mut self.likely[donor]);
            self.now[donor] = self.pool.exchange(
                pairs,
                self.now[donor],
                &mut self.weights,
                |weights, total| {
                    if counted {
                        for (sum, weight) in likely.iter_mut().zip(weights) {
                            *sum += weight / total;
                        }
                    }
                    random.place(weights, total)
                },
            );
        }
        self.swept += 1;
        self.counted += usize::from(counted);
        if self.swept.is_multiple_of(EVERY) {
            if counted {
                self.ln += ln_of(&self.pool, self.question.pairs, &self.now);
                self.ln_counted += 1;
            }
            self.rewrite(counted);
        }
    }

    fn sweeps(&mut self, sweeps: usize, counted: bool) {
        for _ in 0..sweeps {
            self.sweep(counted);
        }
    }

    /// For every donor, how probable each of its pairs is.
    fn likely(&self) -> Vec<Vec<f64>> {
        let sweeps = self.counted as f64;
        let mut likely = self.likely.clone();
        for sum in likely.iter_mut().flatten() {
            *sum /= sweeps;
        }
        self.question.told_the_same(likely)
    }
}

/// The logarithm of the probability that the chromosomes carry what the
/// pool has and that of every donor was seen what was.
fn ln_of(pool: &Pool<'_>, pairs: &[Vec<Pair>], now: &[usize]) -> f64 {
    let seen: f64 = pairs
        .iter()
        .zip(now)
        .map(|(pairs, &now)| Pool::ln_seen(&pairs[now]))
        .sum();
    pool.ln() + seen
}

impl<'a> Question<'a> {
    /// Go on from the pairs `now`, for as long as a run is given while
    /// it is being built.
    pub fn sampled(&self, now: Vec<usize>, effort: &Effort) -> Found {
        // The same numbers for every run: nothing about a run, such as
        // its place in the locus, has a say in them.
        let mut chain = Chain::from(*self, now, Random::from_seed(1));
        chain.sweeps(effort.lead, false);
        chain.sweeps(effort.building.max(EVERY), true);
        let likely = chain.likely();
        let gone_through = chain.ln_counted as f64;
        let mut together = chain.together;
        for sum in together.iter_mut().flatten() {
            *sum /= gone_through;
        }
        Found {
            bits: self.bits(chain.ln / gone_through, &likely),
            likely,
            together: self.told_the_same(together),
            now: chain.now,
        }
    }

    /// How probable each pair of every donor is, by several samples that
    /// each begin elsewhere, drawn from what is `likely` so far, and go
    /// on until they agree; and whether they did.
    pub fn agreed(&self, likely: &[Vec<f64>], effort: &Effort) -> (Vec<Vec<f64>>, bool) {
        let mut samples: Vec<Chain<'a>> = (1..=SAMPLES)
            .into_par_iter()
            .map(|sample| {
                let mut random = Random::from_seed(sample);
                let begin = drawn(likely, &mut random);
                let mut chain = Chain::from(*self, begin, random);
                chain.sweeps(effort.lead, false);
                chain
            })
            .collect();
        let mut more = effort.finishing.max(1);
        loop {
            let each: Vec<Vec<Vec<f64>>> = samples
                .par_iter_mut()
                .map(|chain| {
                    chain.sweeps(more, true);
                    chain.likely()
                })
                .collect();
            let mean = mean_of(&each);
            let agree = each.iter().all(|one| apart(one, &mean) <= AGREE);
            let so_far = samples[0].counted;
            if agree || 2 * so_far > effort.most {
                return (mean, agree);
            }
            more = so_far;
        }
    }

    /// Donors of whom the same was seen are told the same: the mean of
    /// what was found for each. Without this, which of them comes first
    /// would have a say.
    fn told_the_same(&self, mut likely: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
        let kinds = self.alike.iter().max().map_or(0, |most| most + 1);
        let mut sums: Vec<(Vec<f64>, f64)> = vec![(Vec::new(), 0.0); kinds];
        for (likely, &kind) in likely.iter().zip(self.alike) {
            let (sum, donors) = &mut sums[kind];
            sum.resize(likely.len(), 0.0);
            sum.iter_mut()
                .zip(likely)
                .for_each(|(sum, one)| *sum += one);
            *donors += 1.0;
        }
        for (likely, &kind) in likely.iter_mut().zip(self.alike) {
            let (sum, donors) = &sums[kind];
            for (one, sum) in likely.iter_mut().zip(sum) {
                *one = sum / donors;
            }
        }
        likely
    }

    /// The bits it takes to describe the cohort over the run: minus the
    /// logarithm (to the base 2) of its probability, whatever its donors
    /// carry.
    ///
    /// The probability of the cohort together with one thing its donors
    /// may carry is known ([`Pool::ln`]); what is wanted is the sum over
    /// all they may. Were the donors independent of one another, it
    /// would be the mean of the logarithm plus how uncertain the pairs
    /// of the donors are. They are not, and this comes out too probable
    /// when the mean is taken over what the donors carry together
    /// (`together`, the mean over the sweeps), and not probable enough
    /// when it is taken over pairs drawn for each donor apart. The first
    /// is off by the information the donors have of one another,
    /// measured one way (the divergence of the sample from the donors
    /// apart), the second by the same measured the other way. To the
    /// second order the two are the same, and the middle of both is
    /// right. Held against the exact way, each donor weighed by those
    /// before it, the middle was within 15 bits of about 2400.
    fn bits(&self, together: f64, likely: &[Vec<f64>]) -> f64 {
        let uncertain: f64 = likely
            .iter()
            .flatten()
            .filter(|&&likely| likely > 0.0)
            .map(|&likely| -likely * likely.ln())
            .sum();
        let mut random = Random::from_seed(2);
        let apart: f64 = (0..DRAWN_APART)
            .map(|_| {
                let now = drawn(likely, &mut random);
                let mut pool = Pool::empty(self.haplotypes, self.shares, self.novelty);
                for (pairs, &now) in self.pairs.iter().zip(&now) {
                    pool.add(&pairs[now]);
                }
                ln_of(&pool, self.pairs, &now)
            })
            .sum::<f64>()
            / DRAWN_APART as f64;
        -((together + apart) / 2.0 + uncertain) / std::f64::consts::LN_2
    }
}

/// One of the pairs of every donor, drawn for each apart by how likely
/// it is.
fn drawn(likely: &[Vec<f64>], random: &mut Random) -> Vec<usize> {
    likely
        .iter()
        .map(|likely| random.place(likely, 1.0))
        .collect()
}

/// The mean of what several samples say.
fn mean_of(each: &[Vec<Vec<f64>>]) -> Vec<Vec<f64>> {
    let mut mean = each[0].clone();
    for one in &each[1..] {
        for (sum, one) in mean.iter_mut().flatten().zip(one.iter().flatten()) {
            *sum += one;
        }
    }
    let samples = each.len() as f64;
    mean.iter_mut().flatten().for_each(|sum| *sum /= samples);
    mean
}

/// The largest share of the probability of a donor for which one sample
/// says otherwise than the mean of all.
fn apart(one: &[Vec<f64>], mean: &[Vec<f64>]) -> f64 {
    one.iter()
        .zip(mean)
        .map(|(one, mean)| {
            let differing: f64 = one.iter().zip(mean).map(|(x, y)| (x - y).abs()).sum();
            differing / 2.0
        })
        .fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tiny cohort: five donors over three genes with two alleles
    /// each, so few that all they can carry together can be gone through.
    struct Cohort {
        haplotypes: Vec<Vec<State>>,
        versions: Versions,
        shares: Vec<Vec<f64>>,
        novelty: Novelty,
        pairs: Vec<Vec<Pair>>,
        alike: Vec<usize>,
    }

    fn cohort() -> Cohort {
        // Two donors with one haplotype twice, one with another, and two
        // of whom the same was seen: both alleles everywhere.
        let either = vec![
            Pair::of(0, 3, 0.9),
            Pair::of(1, 2, 0.9),
            Pair::of(4, 5, 0.9),
        ];
        let haplotypes = vec![
            vec![1, 1, 1],
            vec![1, 1, 2],
            vec![2, 2, 1],
            vec![2, 2, 2],
            vec![1, 2, 1],
            vec![2, 1, 2],
        ];
        Cohort {
            versions: Versions::among(&haplotypes),
            haplotypes,
            shares: vec![vec![0.05, 0.5, 0.45]; 3],
            novelty: Novelty::of(5),
            pairs: vec![
                vec![Pair::of(0, 0, 0.99), Pair::of(0, 1, 0.03)],
                either.clone(),
                either,
                vec![Pair::of(2, 3, 0.03), Pair::of(3, 3, 0.99)],
                vec![Pair::of(0, 0, 0.99), Pair::of(0, 4, 0.03)],
            ],
            alike: vec![0, 1, 1, 2, 3],
        }
    }

    impl Cohort {
        fn asked<T>(&self, ask: impl FnOnce(Question<'_>) -> T) -> T {
            let shares: Vec<&[f64]> = self.shares.iter().map(Vec::as_slice).collect();
            ask(Question {
                haplotypes: &self.haplotypes,
                versions: &self.versions,
                shares: &shares,
                novelty: &self.novelty,
                pairs: &self.pairs,
                alike: &self.alike,
            })
        }

        /// How probable each pair of every donor is, and the bits of the
        /// cohort, by going through all that the donors can carry
        /// together.
        fn gone_through(&self) -> (Vec<Vec<f64>>, f64) {
            let ways: usize = self.pairs.iter().map(Vec::len).product();
            let mut likely: Vec<Vec<f64>> = self
                .pairs
                .iter()
                .map(|pairs| vec![0.0; pairs.len()])
                .collect();
            let mut all = 0.0;
            self.asked(|question| {
                for mut way in 0..ways {
                    let now: Vec<usize> = self
                        .pairs
                        .iter()
                        .map(|pairs| {
                            let at = way % pairs.len();
                            way /= pairs.len();
                            at
                        })
                        .collect();
                    let mut pool =
                        Pool::empty(question.haplotypes, question.shares, question.novelty);
                    for (pairs, &now) in self.pairs.iter().zip(&now) {
                        pool.add(&pairs[now]);
                    }
                    let probability = ln_of(&pool, &self.pairs, &now).exp();
                    all += probability;
                    for (likely, now) in likely.iter_mut().zip(now) {
                        likely[now] += probability;
                    }
                }
            });
            likely.iter_mut().flatten().for_each(|sum| *sum /= all);
            (likely, -all.log2())
        }
    }

    fn furthest(some: &[Vec<f64>], others: &[Vec<f64>]) -> f64 {
        some.iter()
            .flatten()
            .zip(others.iter().flatten())
            .fold(0.0, |most: f64, (x, y)| most.max((x - y).abs()))
    }

    #[test]
    fn the_samples_say_what_going_through_all_the_donors_can_carry_says() {
        let cohort = cohort();
        let (likely, bits) = cohort.gone_through();
        let long = Effort {
            building: 40_000,
            finishing: 10_000,
            most: 10_000,
            ..Effort::USUAL
        };
        let begin = vec![0; 5];
        let one = cohort.asked(|question| question.sampled(begin, &long));
        assert!(furthest(&one.likely, &likely) < 0.02, "{one:?} {likely:?}");
        let (several, agreed) = cohort.asked(|question| question.agreed(&one.likely, &long));
        assert!(agreed);
        assert!(furthest(&several, &likely) < 0.02, "{several:?} {likely:?}");
        // The middle of the two estimates is within half a bit of the
        // bits of the cohort.
        assert!((one.bits - bits).abs() < 0.5, "{} {bits}", one.bits);
    }

    /// What is found of twelve donors who carry the haplotype 1-1 and one
    /// that is 2 at the first gene, begun with that one lacking the
    /// second gene (0) or having it (1). All show the allele of the second
    /// gene, and it is on the first chromosome in any case: whether the
    /// other has it too is not known. `lacking` is the share of the
    /// chromosomes without the gene. The first pair of every donor is the
    /// one in which it lacks.
    fn of_a_gene_that_one_chromosome_hides(lacking: f64, begin: usize, effort: &Effort) -> Found {
        let haplotypes = vec![vec![1, 1], vec![2, 0], vec![2, 1]];
        Question {
            haplotypes: &haplotypes,
            versions: &Versions::among(&haplotypes),
            shares: &[&[0.01, 0.5, 0.49], &[lacking, 1.0 - lacking]],
            novelty: &Novelty::of(12),
            pairs: &vec![vec![Pair::of(0, 1, 0.9), Pair::of(0, 2, 0.9)]; 12],
            alike: &[0; 12],
        }
        .sampled(vec![begin; 12], effort)
    }

    #[test]
    fn a_gene_of_which_nothing_seen_tells_whether_a_haplotype_has_it_is_left_open() {
        // Were the donors only gone through one by one, all twelve would
        // keep what they began with.
        let long = Effort {
            building: 20_000,
            ..Effort::USUAL
        };
        for begin in [0, 1] {
            let found = of_a_gene_that_one_chromosome_hides(0.25, begin, &long);
            // One in four, by how common it is to lack the gene.
            let without = found.likely[0][0];
            assert!((0.2..0.3).contains(&without), "{without}");
        }
    }

    #[test]
    fn a_version_that_a_haplotype_hardly_ever_takes_is_weighed_all_the_same() {
        // One in a thousand: over the sweeps of a run that is being built
        // the donors may never have it. How probable it is, is known.
        for begin in [0, 1] {
            let found = of_a_gene_that_one_chromosome_hides(0.001, begin, &Effort::USUAL);
            let without = found.together[0][0];
            assert!((0.0002..0.002).contains(&without), "{without}");
        }
    }

    #[test]
    fn donors_of_whom_the_same_was_seen_are_told_the_same() {
        let cohort = cohort();
        let found = cohort.asked(|question| question.sampled(vec![0; 5], &Effort::USUAL));
        assert_eq!(found.likely[1], found.likely[2]);
        // Every donor has some pair.
        for likely in &found.likely {
            assert!((likely.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        }
        // The same question has the same answer.
        let again = cohort.asked(|question| question.sampled(vec![0; 5], &Effort::USUAL));
        assert_eq!(found.likely, again.likely);
        assert_eq!(found.bits, again.bits);
    }

    #[test]
    fn samples_that_are_stopped_before_they_agree_say_so() {
        let cohort = cohort();
        let begin: Vec<Vec<f64>> = cohort
            .pairs
            .iter()
            .map(|pairs| vec![1.0 / pairs.len() as f64; pairs.len()])
            .collect();
        let with = |finishing, most| Effort {
            lead: 0,
            finishing,
            most,
            ..Effort::USUAL
        };
        // After a single sweep they say different things of a donor.
        let (_, agreed) = cohort.asked(|question| question.agreed(&begin, &with(1, 1)));
        assert!(!agreed);
        // Allowed to go on, they come to agree.
        let (_, agreed) = cohort.asked(|question| question.agreed(&begin, &with(1, 4_000)));
        assert!(agreed);
    }
}
