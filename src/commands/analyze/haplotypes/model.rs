//! The haplotypes of a run of neighbouring genes, estimated from what
//! every donor carries.
//!
//! A chromosome has one state at a gene: one of its alleles, or none. A
//! haplotype is the states of one chromosome over a run of genes. A donor
//! has two chromosomes and the reads do not tell them apart, so what a
//! donor carries fits several pairs of haplotypes. The frequencies of the
//! haplotypes in the cohort are those that make what all donors carry
//! most likely (the EM algorithm, as for any haplotype frequencies from
//! unphased genotypes), with two additions:
//!
//! - An allele a donor carries may not have been seen. A pair of
//!   haplotypes with an allele the donor did not show is possible, at the
//!   price of the chance of missing it.
//! - A haplotype has to be needed. One expected chromosome is taken from
//!   every haplotype before the frequencies are set, so a haplotype that
//!   only one chromosome asks for is given up when that chromosome can be
//!   explained otherwise: by a missed allele, or by a haplotype that
//!   others carry too. Without this, every missed allele and every donor
//!   whose two chromosomes cannot be told apart brings a haplotype of its
//!   own.
//!
//! A run is built gene by gene: the haplotypes of the run so far are
//! joined with the states of the next gene, and of the pairs each donor
//! can have, only those that are not far less likely than its best are
//! carried on (partition-ligation).
//!
//! # What the numbers do not depend on
//!
//! The haplotypes of a run stand in the order of their states, the pairs
//! of a donor in the order of their haplotypes, and every sum is added
//! up in these orders. Of two pairs that the tables show as equally
//! likely, the one whose haplotypes come first counts as the better.
//! Nothing is decided by the place a haplotype or a pair happens to have
//! in a list. The donors are added up in the order they are given in;
//! [`super::stretches`] gives them in the order of what they carry, so
//! that their names and the order of the rows of the table decide
//! nothing.
//!
//! How far a fit is carried ([`Effort`]) is set so that carrying it
//! further changes no number that is written in the cohorts that the
//! tests of [`super::stretches`] try, nor in the stretches that settled
//! of a simulated cohort of 96 donors and 40 genes (pairs given up below
//! 10⁻⁵ or 10⁻⁶ of the best of a donor in place of 10⁻⁴, and up to a
//! thousand pairs a donor). It is not so in every cohort: in a few of a
//! hundred small simulated ones, a reading given up a little earlier or
//! later, or a haplotype given up as not needed, leads the fit to another
//! pool under which the cohort is about as probable, and a number
//! changes. A fit that could not be carried as far as it should says so
//! ([`Run::settled`]). The frequencies have to be carried far: stopped
//! at a step of 10⁻¹⁰ of the chromosomes, a fit of the cohort of 96
//! donors left a haplotype more than three chromosomes from where the
//! rounds lead. The fit leaps to where its rounds are heading
//! ([`fitted`]), so that this takes hundreds of rounds, not tens of
//! thousands.

use std::collections::{BTreeMap, BTreeSet};

use super::limits::{self, Probability};

/// The state of a chromosome at a gene: 0 for no allele, `k` for the
/// `k`-th allele of the gene.
pub type State = u16;

/// What the donors carry of one gene.
#[derive(Debug, Clone)]
pub struct Gene {
    pub name: String,
    /// The alleles seen in the cohort, in the order of their names.
    pub alleles: Vec<String>,
    /// For every donor, the alleles seen, as states, in rising order.
    pub seen: Vec<Vec<State>>,
}

impl Gene {
    /// The name of a state: the allele, or nothing.
    pub fn name_of(&self, state: State) -> &str {
        (state as usize)
            .checked_sub(1)
            .and_then(|at| self.alleles.get(at))
            .map_or("", String::as_str)
    }
}

/// What is taken from the expected chromosomes of every haplotype.
const NEEDED: f64 = 1.0;

/// How far a fit is carried: when the frequencies count as settled, and
/// which of the pairs a donor can have are followed into a longer run.
/// The command works with [`Effort::USUAL`]; carrying a fit further than
/// that changes no number that is written in the cohorts the tests try
/// (see the head of this module for the others).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Effort {
    /// The frequencies have settled when a round moves the expected
    /// chromosomes of no haplotype by more than this share of the
    /// chromosomes of the cohort.
    pub settled: f64,
    /// The rounds after which a fit is given up as not settled.
    pub rounds: usize,
    /// A pair less likely than this share of the donor's best is not
    /// carried on. The pairs a donor can have grow with every gene, and
    /// each round of a fit goes through all of them: this, with
    /// [`Effort::most_pairs`], is what keeps the fit of a long stretch in
    /// a large cohort to minutes.
    pub keep: f64,
    /// The most pairs carried on for a donor.
    pub most_pairs: usize,
    /// A haplotype is needed when more than the one chromosome that is
    /// taken from every haplotype asks for it, by more than this many
    /// expected chromosomes. A haplotype that one chromosome is sure to
    /// carry, and that the other chromosomes can do without, loses a
    /// share of what is left of it in every round and never comes to
    /// nothing: this is where it has.
    pub needed_by: f64,
}

impl Effort {
    /// What the command works with.
    pub const USUAL: Effort = Effort {
        settled: 1e-14,
        rounds: 100_000,
        keep: 1e-4,
        most_pairs: 1_000,
        needed_by: 1e-10,
    };

    /// Every limit ten times stricter or more, and twice the pairs.
    pub fn stricter(&self) -> Effort {
        Effort {
            settled: self.settled / 10.0,
            rounds: self.rounds * 10,
            keep: self.keep / 10.0,
            most_pairs: self.most_pairs * 2,
            needed_by: self.needed_by / 100.0,
        }
    }
}

/// The pairs of states a donor can have at a gene, each with the chance
/// of seeing of it what was seen: `(x, y, chance)` with `x <= y`.
fn options(seen: &[State], alleles: usize, missed: f64) -> Vec<(State, State, f64)> {
    let shown = 1.0 - missed;
    match seen {
        // Nothing seen: no allele on either chromosome, or one that was missed.
        [] => {
            let mut options = vec![(0, 0, 1.0)];
            if missed > 0.0 {
                options.extend((1..=alleles as State).map(|a| (0, a, missed)));
            }
            options
        }
        // One allele: on both chromosomes, on one beside none, or beside
        // another allele that was missed.
        &[a] => {
            let mut options = vec![(a, a, 1.0 - missed * missed), (0, a, shown)];
            if missed > 0.0 {
                options.extend(
                    (1..=alleles as State)
                        .filter(|&b| b != a)
                        .map(|b| (a.min(b), a.max(b), missed * shown)),
                );
            }
            options
        }
        // Two alleles: one on each chromosome. More than two cannot be,
        // with one allele on a chromosome: any two of them are taken to
        // be the two.
        many => {
            let mut options = Vec::new();
            for (i, &a) in many.iter().enumerate() {
                for &b in &many[i + 1..] {
                    options.push((a, b, shown * shown));
                }
            }
            options
        }
    }
}

/// A pair of haplotypes a donor can have, with the chance of seeing of
/// it what was seen. `a <= b`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pair {
    pub a: u32,
    pub b: u32,
    pub chance: f64,
}

impl Pair {
    /// The two haplotypes `x` and `y`, the one that comes first as `a`.
    fn of(x: u32, y: u32, chance: f64) -> Pair {
        Pair {
            a: x.min(y),
            b: x.max(y),
            chance,
        }
    }

    /// Its place among the pairs of a donor: by its haplotypes.
    fn place(&self) -> (u32, u32) {
        (self.a, self.b)
    }
}

/// The haplotypes of a run of genes.
#[derive(Debug, Clone, Default)]
pub struct Run {
    /// The states of every haplotype, gene by gene. The haplotypes stand
    /// in the order of their states (of a run that is seen from its
    /// other end, [`Run::from_the_other_end`], in the order they had).
    pub haplotypes: Vec<Vec<State>>,
    /// The weight of each haplotype in the pool the donors draw from, as
    /// the fit leaves it: its expected chromosomes less the one that is
    /// taken from every haplotype, as a share of what is left of all.
    /// This is what the pairs of a donor are weighed with. It is not the
    /// share of the chromosomes that carry the haplotype, which is
    /// [`Run::share`].
    pub frequency: Vec<f64>,
    /// The chromosomes expected to carry each haplotype, before one is
    /// taken from each.
    pub chromosomes: Vec<f64>,
    /// For every donor, the pairs it can have, in the order of their
    /// haplotypes.
    pub pairs: Vec<Vec<Pair>>,
    /// For every donor, how likely each of its pairs is.
    pub likely: Vec<Vec<f64>>,
    /// Whether the run was carried as far as [`Effort`] asks, at every
    /// gene on the way: the frequencies stopped moving within the rounds
    /// allowed, and no donor had more pairs worth keeping than are
    /// carried on. The numbers of a run that was not are where the fit
    /// was left, not where it would have come to rest.
    pub settled: bool,
}

impl Run {
    /// One gene by itself: its haplotypes are its states.
    pub fn of_gene(gene: &Gene, missed: f64, effort: &Effort) -> Run {
        let states = gene.alleles.len() + 1;
        let pairs: Vec<Vec<Pair>> = gene
            .seen
            .iter()
            .map(|seen| {
                let mut pairs: Vec<Pair> = options(seen, gene.alleles.len(), missed)
                    .into_iter()
                    .map(|(x, y, chance)| Pair::of(x as u32, y as u32, chance))
                    .collect();
                pairs.sort_by_key(Pair::place);
                pairs
            })
            .collect();
        let haplotypes = (0..states as State).map(|state| vec![state]).collect();
        fitted(haplotypes, pairs, vec![1.0 / states as f64; states], effort)
    }

    /// The run with the next gene added. `alone` is that gene by itself.
    pub fn with(&self, gene: &Gene, alone: &Run, missed: f64, effort: &Effort) -> Run {
        let options: Vec<Vec<(State, State, f64)>> = gene
            .seen
            .iter()
            .map(|seen| options(seen, gene.alleles.len(), missed))
            .collect();
        // The haplotypes of the longer run: every haplotype of the run
        // so far with every state of the next gene that some donor can
        // have beside it. A haplotype of the run so far and a state name
        // one of them; in their order, they stand in the order of their
        // states.
        let mut wanted: BTreeSet<(u32, State)> = BTreeSet::new();
        for (before, options) in self.pairs.iter().zip(&options) {
            for pair in before {
                for &(x, y, _) in options {
                    wanted.extend([(pair.a, x), (pair.b, y)]);
                    if x != y && pair.a != pair.b {
                        wanted.extend([(pair.a, y), (pair.b, x)]);
                    }
                }
            }
        }
        let ids: BTreeMap<(u32, State), u32> = wanted
            .iter()
            .enumerate()
            .map(|(id, &named)| (named, id as u32))
            .collect();
        let mut haplotypes: Vec<Vec<State>> = Vec::with_capacity(wanted.len());
        let mut start: Vec<f64> = Vec::with_capacity(wanted.len());
        for &(parent, state) in &wanted {
            let mut states = self.haplotypes[parent as usize].clone();
            states.push(state);
            haplotypes.push(states);
            // To begin with, the next gene has nothing to do with the run.
            start.push(self.frequency[parent as usize] * alone.frequency[state as usize]);
        }
        let mut pairs: Vec<Vec<Pair>> = Vec::with_capacity(self.pairs.len());
        for (before, options) in self.pairs.iter().zip(&options) {
            let mut joined = Vec::with_capacity(before.len() * options.len() * 2);
            for pair in before {
                for &(x, y, chance) in options {
                    let chance = pair.chance * chance;
                    let join =
                        |x: State, y: State| Pair::of(ids[&(pair.a, x)], ids[&(pair.b, y)], chance);
                    joined.push(join(x, y));
                    // Which chromosome has which state matters when both
                    // the haplotypes and the states differ.
                    if x != y && pair.a != pair.b {
                        joined.push(join(y, x));
                    }
                }
            }
            joined.sort_by_key(Pair::place);
            pairs.push(joined);
        }
        let total: f64 = start.iter().sum();
        if total > 0.0 {
            start.iter_mut().for_each(|share| *share /= total);
        }
        let all = fitted(haplotypes, pairs, start, effort);
        // Carry on only the pairs that are not far less likely than the
        // best of the donor, and set the frequencies by them.
        let mut all_kept = true;
        let mut kept: Vec<Vec<Pair>> = Vec::with_capacity(all.pairs.len());
        for (pairs, likely) in all.pairs.iter().zip(&all.likely) {
            let (of_donor, complete) = carried_on(pairs, likely, effort);
            all_kept &= complete;
            kept.push(of_donor);
        }
        let mut run = fitted(all.haplotypes, kept, all.frequency, effort);
        run.settled &= self.settled && alone.settled && all.settled && all_kept;
        run
    }

    /// A run that was built from its last gene, with its genes in their
    /// order: the states of every haplotype in the other order, and the
    /// haplotypes in the order of their states again.
    pub fn turned(self) -> Run {
        self.from_the_other_end().in_order()
    }

    /// The same run for a list of genes that begins at the other end:
    /// the states of every haplotype in the other order. The haplotypes
    /// keep their places, so that what is added up over them, and which
    /// of two equally likely pairs counts as the better, is the same
    /// from either end.
    pub fn from_the_other_end(mut self) -> Run {
        for states in &mut self.haplotypes {
            states.reverse();
        }
        self
    }

    /// The run with its haplotypes in the order of their states, and the
    /// pairs of every donor in the order of their haplotypes.
    fn in_order(mut self) -> Run {
        let mut order: Vec<usize> = (0..self.haplotypes.len()).collect();
        order.sort_by(|&x, &y| self.haplotypes[x].cmp(&self.haplotypes[y]));
        let mut now_at = vec![0u32; order.len()];
        for (now, &was) in order.iter().enumerate() {
            now_at[was] = now as u32;
        }
        self.haplotypes = order
            .iter()
            .map(|&was| std::mem::take(&mut self.haplotypes[was]))
            .collect();
        self.frequency = order.iter().map(|&was| self.frequency[was]).collect();
        self.chromosomes = order.iter().map(|&was| self.chromosomes[was]).collect();
        for (pairs, likely) in self.pairs.iter_mut().zip(&mut self.likely) {
            let mut placed: Vec<(Pair, f64)> = pairs
                .iter()
                .zip(likely.iter())
                .map(|(pair, &likely)| {
                    let (a, b) = (now_at[pair.a as usize], now_at[pair.b as usize]);
                    (Pair::of(a, b, pair.chance), likely)
                })
                .collect();
            placed.sort_by_key(|(pair, _)| pair.place());
            (*pairs, *likely) = placed.into_iter().unzip();
        }
        self
    }

    /// The same run with its donors in another order: donor `at` of the
    /// run becomes donor `places[at]`.
    pub fn with_donors_at(mut self, places: &[usize]) -> Run {
        let mut pairs = vec![Vec::new(); self.pairs.len()];
        let mut likely = vec![Vec::new(); self.likely.len()];
        for (at, &place) in places.iter().enumerate() {
            pairs[place] = std::mem::take(&mut self.pairs[at]);
            likely[place] = std::mem::take(&mut self.likely[at]);
        }
        self.pairs = pairs;
        self.likely = likely;
        self
    }

    /// The chromosomes of the cohort: two of every donor.
    pub fn all_chromosomes(&self) -> f64 {
        2.0 * self.pairs.len() as f64
    }

    /// The share of the chromosomes of the cohort that carry haplotype
    /// `at`: its expected chromosomes as they are written
    /// ([`limits::chromosomes`]), of the two of every donor. The share a
    /// table writes is then the one its reader works out from the
    /// chromosomes it writes, and a digit of it is never decided by the
    /// last bits of a sum.
    pub fn share(&self, at: usize) -> f64 {
        let all = self.all_chromosomes();
        if all > 0.0 {
            limits::chromosomes(self.chromosomes[at]).value() / all
        } else {
            0.0
        }
    }

    /// The share of the chromosomes that haplotypes on at least
    /// `min_chromosomes` chromosomes account for, each by its chromosomes
    /// as they are written ([`limits::chromosomes`]).
    pub fn accounted(&self, min_chromosomes: usize) -> f64 {
        let all = self.all_chromosomes();
        if all == 0.0 {
            return 0.0;
        }
        self.chromosomes
            .iter()
            .filter(|&&chromosomes| limits::chromosomes(chromosomes).on_at_least(min_chromosomes))
            // From nought: the sum of no numbers is written as -0.
            .fold(0.0, |sum, chromosomes| sum + chromosomes)
            / all
    }

    /// The most likely pair of every donor, and how likely it is, as the
    /// probability is written. Of pairs that are written as equally
    /// likely, the one whose haplotypes come first. A donor without
    /// pairs has none.
    pub fn best_pairs(&self) -> Vec<Option<(Pair, Probability)>> {
        self.pairs
            .iter()
            .zip(&self.likely)
            .map(|(pairs, likely)| {
                pairs
                    .iter()
                    .zip(likely)
                    .map(|(pair, &likely)| (*pair, limits::probability(likely)))
                    .reduce(|best, next| if next.1 > best.1 { next } else { best })
            })
            .collect()
    }
}

/// The pairs of a donor that are carried on, in the order of their
/// haplotypes, and whether these are all that are worth keeping.
///
/// Worth keeping are the pairs at least [`Effort::keep`] of the donor's
/// best. Of more than [`Effort::most_pairs`], the most likely are kept;
/// of pairs that are equally likely, the one whose haplotypes come first.
fn carried_on(pairs: &[Pair], likely: &[f64], effort: &Effort) -> (Vec<Pair>, bool) {
    let best = likely.iter().copied().fold(0.0, f64::max);
    let mut kept: Vec<usize> = (0..pairs.len())
        .filter(|&at| likely[at] >= effort.keep * best)
        .collect();
    let complete = kept.len() <= effort.most_pairs;
    if !complete {
        kept.sort_by(|&x, &y| likely[y].total_cmp(&likely[x]).then(x.cmp(&y)));
        kept.truncate(effort.most_pairs);
        kept.sort_unstable();
    }
    (kept.into_iter().map(|at| pairs[at]).collect(), complete)
}

/// How likely each pair of every donor is at these frequencies, and the
/// chromosomes that gives every haplotype.
///
/// A haplotype that is not needed has no weight in the pool (its
/// frequency is nought), and a pair with it is possible only for a donor
/// whom no pair with fewer such haplotypes explains: a chromosome of the
/// donor's own. Of the pairs with the fewest haplotypes that are not
/// needed, each is as likely as its chance and the frequencies of its
/// needed haplotypes make it. This is what any weight left to the
/// haplotypes that are not needed comes to as that weight goes to
/// nought, without a weight that could decide anything.
fn expected(pairs: &[Vec<Pair>], frequency: &[f64]) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut chromosomes = vec![0.0; frequency.len()];
    let unneeded = |pair: &Pair| {
        u8::from(frequency[pair.a as usize] == 0.0) + u8::from(frequency[pair.b as usize] == 0.0)
    };
    let weight = |haplotype: u32| match frequency[haplotype as usize] {
        0.0 => 1.0,
        frequency => frequency,
    };
    let likely = pairs
        .iter()
        .map(|pairs| {
            let fewest = pairs.iter().map(unneeded).min().unwrap_or(0);
            let mut weights: Vec<f64> = pairs
                .iter()
                .map(|pair| {
                    if unneeded(pair) > fewest {
                        return 0.0;
                    }
                    let both = weight(pair.a) * weight(pair.b);
                    pair.chance * if pair.a == pair.b { both } else { 2.0 * both }
                })
                .collect();
            let total: f64 = weights.iter().sum();
            if total > 0.0 {
                weights.iter_mut().for_each(|weight| *weight /= total);
            } else {
                // Nothing the donor can have is left: all of it is as likely.
                let share = 1.0 / pairs.len().max(1) as f64;
                weights.iter_mut().for_each(|weight| *weight = share);
            }
            for (pair, weight) in pairs.iter().zip(&weights) {
                chromosomes[pair.a as usize] += weight;
                chromosomes[pair.b as usize] += weight;
            }
            weights
        })
        .collect();
    (likely, chromosomes)
}

/// Set the frequencies of the haplotypes by the pairs the donors can
/// have, beginning with `start`, until a round moves the expected
/// chromosomes of no haplotype by more than [`Effort::settled`] of the
/// chromosomes of the cohort ([`round`]).
///
/// Near where they come to rest, the rounds move the frequencies by a
/// smaller step each time, and where the cohort hardly tells two pools
/// apart, by very little: tens of thousands of rounds can be needed.
/// After every two rounds the fit therefore leaps to where they are
/// heading, and goes on with a round from there (SQUAREM: Varadhan and
/// Roland, Scandinavian Journal of Statistics 35, 2008). A leap only
/// shortens the way: the fit has settled only when a round, as it is,
/// moves nothing more than that limit, and that is where it stops.
fn fitted(
    haplotypes: Vec<Vec<State>>,
    pairs: Vec<Vec<Pair>>,
    start: Vec<f64>,
    effort: &Effort,
) -> Run {
    let settled_by = effort.settled * 2.0 * pairs.len().max(1) as f64;
    let at = |frequency: Vec<f64>| Fit::at(&pairs, frequency);
    let mut now = at(start);
    let mut rounds = 0;
    let mut settled = false;
    // How far a leap may go at most; it grows as long as leaps go that far.
    let mut farthest = 1.0;
    while rounds < effort.rounds {
        let one = at(round(&now.chromosomes, effort));
        rounds += 1;
        if one.moved_from(&now) <= settled_by {
            (now, settled) = (one, true);
            break;
        }
        let two = at(round(&one.chromosomes, effort));
        rounds += 1;
        if two.moved_from(&one) <= settled_by {
            (now, settled) = (two, true);
            break;
        }
        now = match leap(
            &now.frequency,
            &one.frequency,
            &two.frequency,
            &mut farthest,
        ) {
            Some(frequency) => {
                rounds += 1;
                at(round(&at(frequency).chromosomes, effort))
            }
            None => two,
        };
    }
    Run {
        haplotypes,
        frequency: now.frequency,
        chromosomes: now.chromosomes,
        pairs,
        likely: now.likely,
        settled,
    }
}

/// The frequencies of the haplotypes, and what they make of the donors
/// ([`expected`]).
struct Fit {
    frequency: Vec<f64>,
    likely: Vec<Vec<f64>>,
    chromosomes: Vec<f64>,
}

impl Fit {
    fn at(pairs: &[Vec<Pair>], frequency: Vec<f64>) -> Fit {
        let (likely, chromosomes) = expected(pairs, &frequency);
        Fit {
            frequency,
            likely,
            chromosomes,
        }
    }

    /// The most that the expected chromosomes of a haplotype moved from
    /// `before` to here.
    fn moved_from(&self, before: &Fit) -> f64 {
        self.chromosomes
            .iter()
            .zip(&before.chromosomes)
            .fold(0.0, |most: f64, (now, before)| {
                most.max((now - before).abs())
            })
    }
}

/// One round: every haplotype is given the weight of the chromosomes
/// expected to carry it less the one that is taken from each, as a share
/// of what is left of all. A haplotype has to be needed by more than one
/// chromosome, by more than [`Effort::needed_by`].
fn round(chromosomes: &[f64], effort: &Effort) -> Vec<f64> {
    let mut frequency: Vec<f64> = chromosomes
        .iter()
        .map(|&chromosomes| match chromosomes - NEEDED {
            needed_by if needed_by > effort.needed_by => needed_by,
            _ => 0.0,
        })
        .collect();
    let total: f64 = frequency.iter().sum();
    for share in &mut frequency {
        *share = if total > 0.0 { *share / total } else { 0.0 };
    }
    frequency
}

/// Where two rounds in a row, from `zero` over `one` to `two`, are
/// heading: as far beyond `two` as the steps shrink from the first round
/// to the second, but no farther than `farthest` times their length,
/// which grows fourfold every time a leap goes that far. A frequency
/// that would come out below nought is nought. Nothing when the steps do
/// not shrink, and the rounds are better followed as they are.
fn leap(zero: &[f64], one: &[f64], two: &[f64], farthest: &mut f64) -> Option<Vec<f64>> {
    let steps = || {
        zero.iter()
            .zip(one)
            .zip(two)
            .map(|((zero, one), two)| (one - zero, two - 2.0 * one + zero))
    };
    let (first, change) = steps().fold((0.0, 0.0), |(first, change), (step, bend)| {
        (first + step * step, change + bend * bend)
    });
    if change <= 0.0 {
        return None;
    }
    let mut length = (first / change).sqrt();
    if length >= *farthest {
        length = *farthest;
        *farthest *= 4.0;
    }
    if length <= 1.0 {
        return None;
    }
    let mut leapt: Vec<f64> = zero
        .iter()
        .zip(steps())
        .map(|(zero, (step, bend))| (zero + 2.0 * length * step + length * length * bend).max(0.0))
        .collect();
    let total: f64 = leapt.iter().sum();
    if total.is_nan() || total <= 0.0 {
        return None;
    }
    leapt.iter_mut().for_each(|share| *share /= total);
    Some(leapt)
}

#[cfg(test)]
mod tests {
    use super::*;

    const USUAL: Effort = Effort::USUAL;

    /// A gene with two alleles, and what each donor shows of it.
    fn gene(name: &str, seen: &[&[State]]) -> Gene {
        Gene {
            name: name.to_string(),
            alleles: vec![format!("{name}*01"), format!("{name}*02")],
            seen: seen.iter().map(|seen| seen.to_vec()).collect(),
        }
    }

    /// The expected chromosomes with these states.
    fn chromosomes(run: &Run, states: &[State]) -> f64 {
        run.haplotypes
            .iter()
            .position(|haplotype| haplotype == states)
            .map_or(0.0, |at| run.chromosomes[at])
    }

    /// The rounds of a fit as they are, without leaps, from `start`
    /// until one moves nothing more than the limit: where they stop, and
    /// how many rounds that took.
    fn rounds_as_they_are(pairs: &[Vec<Pair>], start: Vec<f64>, effort: &Effort) -> (Fit, usize) {
        let settled_by = effort.settled * 2.0 * pairs.len() as f64;
        let mut now = Fit::at(pairs, start);
        for taken in 1..=effort.rounds {
            let next = Fit::at(pairs, round(&now.chromosomes, effort));
            let moved = next.moved_from(&now);
            now = next;
            if moved <= settled_by {
                return (now, taken);
            }
        }
        (now, effort.rounds)
    }

    #[test]
    fn a_fit_leaps_to_where_its_rounds_lead_in_far_fewer_rounds() {
        // Twenty-nine donors, and what they show of three genes with
        // three alleles each: how many show it, and what.
        let shown: [(usize, [&[State]; 3]); 10] = [
            (1, [&[], &[1, 2], &[1, 3]]),
            (5, [&[2], &[1, 2], &[1, 3]]),
            (9, [&[2], &[1], &[3]]),
            (7, [&[2], &[1, 3], &[2, 3]]),
            (2, [&[2], &[1, 3], &[2]]),
            (1, [&[2], &[2, 3], &[1, 2]]),
            (1, [&[2], &[2], &[1, 2]]),
            (1, [&[2], &[2], &[1, 3]]),
            (1, [&[2], &[2], &[1]]),
            (1, [&[2], &[3], &[2, 3]]),
        ];
        let genes: Vec<Gene> = (0..3)
            .map(|at| Gene {
                name: format!("G{at}"),
                alleles: ["01", "02", "03"]
                    .map(|allele| format!("G{at}*{allele}"))
                    .to_vec(),
                seen: shown
                    .iter()
                    .flat_map(|(donors, seen)| std::iter::repeat_n(seen[at].to_vec(), *donors))
                    .collect(),
            })
            .collect();
        // Every pair of haplotypes a donor can have is followed.
        let every_pair = Effort {
            keep: 0.0,
            most_pairs: usize::MAX,
            ..USUAL
        };
        let missed = 0.05;
        let alone: Vec<Run> = genes
            .iter()
            .map(|gene| Run::of_gene(gene, missed, &every_pair))
            .collect();
        let run = alone[0]
            .with(&genes[1], &alone[1], missed, &every_pair)
            .with(&genes[2], &alone[2], missed, &every_pair);
        let even = vec![1.0 / run.haplotypes.len() as f64; run.haplotypes.len()];
        // From frequencies that are all the same, the rounds as they are
        // take more than a thousand rounds to come to rest...
        let (rested, taken) = rounds_as_they_are(&run.pairs, even.clone(), &every_pair);
        assert!(taken > 1_000, "{taken}");
        // ...and the fit, with its leaps, comes to the same place within
        // a hundred.
        let hundred = Effort {
            rounds: 100,
            ..every_pair
        };
        let fit = fitted(run.haplotypes.clone(), run.pairs.clone(), even, &hundred);
        assert!(fit.settled);
        for (fit, rested) in fit.chromosomes.iter().zip(&rested.chromosomes) {
            assert!((fit - rested).abs() < 1e-9, "{fit} {rested}");
        }
    }

    #[test]
    fn the_share_of_a_haplotype_is_its_chromosomes_as_written_over_those_of_the_cohort() {
        // Thirty-two donors have sixty-four chromosomes. 13.96 chromosomes
        // are written as 14.0, and 14.0 of 64 is 0.21875, which the table
        // writes as 0.2188 however the sum behind 13.96 came out.
        let run = Run {
            haplotypes: vec![vec![1], vec![2]],
            frequency: vec![0.2, 0.8],
            chromosomes: vec![13.96, 50.04],
            pairs: vec![Vec::new(); 32],
            likely: vec![Vec::new(); 32],
            settled: true,
        };
        assert_eq!(run.share(0), 0.21875);
        assert_eq!(crate::frame::round_digits(run.share(0), 4), 0.2188);
        assert_eq!(run.share(1), 50.0 / 64.0);
    }

    #[test]
    fn what_a_donor_shows_fits_these_pairs() {
        assert_eq!(
            options(&[1, 2], 3, 0.1),
            [(1, 2, 0.81)].map(|(x, y, c): (State, State, f64)| (x, y, c))
        );
        let one = options(&[2], 3, 0.1);
        assert_eq!(
            one.iter().map(|&(x, y, _)| (x, y)).collect::<Vec<_>>(),
            [(2, 2), (0, 2), (1, 2), (2, 3)]
        );
        assert!((one[0].2 - 0.99).abs() < 1e-12 && (one[2].2 - 0.09).abs() < 1e-12);
        assert_eq!(
            options(&[], 2, 0.1)
                .iter()
                .map(|&(x, y, _)| (x, y))
                .collect::<Vec<_>>(),
            [(0, 0), (0, 1), (0, 2)]
        );
        // Three alleles: any two of them.
        assert_eq!(options(&[1, 2, 3], 3, 0.1).len(), 3);
        // Nothing is ever missed: only what was seen.
        assert_eq!(options(&[2], 3, 0.0).len(), 2);
        assert_eq!(options(&[], 3, 0.0).len(), 1);
    }

    #[test]
    fn two_genes_that_come_in_two_versions_give_two_haplotypes() {
        // Ten donors with 1-1 on both chromosomes, ten with 2-2 on both,
        // twenty with one of each: these show both alleles of both genes,
        // and by themselves could as well be 1-2 with 2-1.
        let mut a: Vec<&[State]> = Vec::new();
        a.extend([&[1][..]; 10]);
        a.extend([&[2][..]; 10]);
        a.extend([&[1, 2][..]; 20]);
        let (first, second) = (gene("A", &a), gene("B", &a));
        let alone = (
            Run::of_gene(&first, 0.02, &USUAL),
            Run::of_gene(&second, 0.02, &USUAL),
        );
        // One gene: each allele on half of the eighty chromosomes.
        assert!((chromosomes(&alone.0, &[1]) - 40.0).abs() < 0.5);
        assert!((chromosomes(&alone.0, &[2]) - 40.0).abs() < 0.5);
        assert!(chromosomes(&alone.0, &[0]) < 0.5);
        let run = alone.0.with(&second, &alone.1, 0.02, &USUAL);
        assert!(run.settled);
        assert!((chromosomes(&run, &[1, 1]) - 40.0).abs() < 0.5, "{run:?}");
        assert!((chromosomes(&run, &[2, 2]) - 40.0).abs() < 0.5);
        assert!(chromosomes(&run, &[1, 2]) + chromosomes(&run, &[2, 1]) < 0.5);
        assert!((run.accounted(2) - 1.0).abs() < 0.02);
        // The shares of the chromosomes are the chromosomes, as they are
        // written, over the eighty of the cohort; the weights of the pool
        // are another thing.
        for at in 0..run.haplotypes.len() {
            let written = limits::chromosomes(run.chromosomes[at]).value();
            assert_eq!(run.share(at), written / 80.0);
        }
        // Every donor with both alleles of both genes has one of each haplotype.
        let pairs = run.best_pairs();
        let (pair, likely) = pairs[39].expect("the donor has pairs");
        assert_eq!(
            [
                run.haplotypes[pair.a as usize].clone(),
                run.haplotypes[pair.b as usize].clone()
            ],
            [vec![1, 1], vec![2, 2]]
        );
        assert!(likely.value() > 0.99);
    }

    #[test]
    fn a_missed_allele_brings_no_haplotype_of_its_own() {
        // As above, and one donor of the twenty with both shows only the
        // first allele of the second gene: its second allele was missed.
        let mut a: Vec<&[State]> = Vec::new();
        a.extend([&[1][..]; 10]);
        a.extend([&[2][..]; 10]);
        a.extend([&[1, 2][..]; 20]);
        let mut b = a.clone();
        b[39] = &[1];
        let (first, second) = (gene("A", &a), gene("B", &b));
        let alone = (
            Run::of_gene(&first, 0.02, &USUAL),
            Run::of_gene(&second, 0.02, &USUAL),
        );
        let run = alone.0.with(&second, &alone.1, 0.02, &USUAL);
        // The donor has 1-1 and 2-2 like the others, not a haplotype 2-1
        // or one without the second gene.
        assert!(chromosomes(&run, &[2, 1]) < 0.1, "{run:?}");
        assert!(chromosomes(&run, &[2, 0]) < 0.1);
        assert!((chromosomes(&run, &[2, 2]) - 40.0).abs() < 0.5);
        // When nothing can be missed, the donor needs a haplotype that no
        // other has.
        let alone = (
            Run::of_gene(&first, 0.0, &USUAL),
            Run::of_gene(&second, 0.0, &USUAL),
        );
        let run = alone.0.with(&second, &alone.1, 0.0, &USUAL);
        assert!(chromosomes(&run, &[2, 1]) + chromosomes(&run, &[2, 0]) > 0.9);
    }

    #[test]
    fn a_gene_that_some_chromosomes_lack_has_the_state_of_no_allele() {
        // Of forty donors, ten show nothing of the gene, twenty one
        // allele and ten that allele too: as when half of the chromosomes
        // lack the gene (none on both, on one, on neither).
        let mut seen: Vec<&[State]> = Vec::new();
        seen.extend([&[][..]; 10]);
        seen.extend([&[1][..]; 30]);
        let run = Run::of_gene(&gene("A", &seen), 0.02, &USUAL);
        assert!((chromosomes(&run, &[0]) - 40.0).abs() < 3.0, "{run:?}");
        assert!((chromosomes(&run, &[1]) - 40.0).abs() < 3.0);
    }

    #[test]
    fn the_haplotypes_and_the_pairs_stand_in_the_order_of_their_states() {
        // Three genes; the donors show enough for several haplotypes.
        let a: Vec<&[State]> = vec![&[1], &[2], &[1, 2], &[1, 2], &[2], &[1]];
        let b: Vec<&[State]> = vec![&[2], &[1], &[1, 2], &[1], &[1, 2], &[2]];
        let c: Vec<&[State]> = vec![&[1], &[1, 2], &[2], &[1, 2], &[], &[1]];
        let genes = [gene("A", &a), gene("B", &b), gene("C", &c)];
        let alone: Vec<Run> = genes
            .iter()
            .map(|gene| Run::of_gene(gene, 0.03, &USUAL))
            .collect();
        let run = alone[0]
            .with(&genes[1], &alone[1], 0.03, &USUAL)
            .with(&genes[2], &alone[2], 0.03, &USUAL);
        let in_order = |run: &Run| {
            run.haplotypes.windows(2).all(|two| two[0] < two[1])
                && run.pairs.iter().all(|pairs| {
                    pairs.iter().all(|pair| pair.a <= pair.b)
                        && pairs.windows(2).all(|two| two[0].place() < two[1].place())
                })
        };
        assert!(in_order(&run), "{run:?}");
        // Turned, the states of every haplotype are in the other order,
        // and the haplotypes in the order of the turned states.
        let turned = run.clone().turned();
        assert!(in_order(&turned), "{turned:?}");
        let mut states: Vec<Vec<State>> = run.haplotypes.clone();
        states.iter_mut().for_each(|states| states.reverse());
        states.sort();
        assert_eq!(turned.haplotypes, states);
        // Turned twice, the run is what it was, to the last digit.
        let back = turned.turned();
        assert_eq!(back.haplotypes, run.haplotypes);
        assert_eq!(back.chromosomes, run.chromosomes);
        assert_eq!(back.pairs, run.pairs);
        assert_eq!(back.likely, run.likely);
        // Seen from the other end, every haplotype keeps its place and
        // its numbers.
        let other = run.clone().from_the_other_end();
        for (states, turned) in run.haplotypes.iter().zip(&other.haplotypes) {
            assert!(states.iter().eq(turned.iter().rev()));
        }
        assert_eq!(other.chromosomes, run.chromosomes);
        assert_eq!(other.pairs, run.pairs);
    }

    #[test]
    fn of_two_pairs_written_as_equally_likely_the_one_whose_haplotypes_come_first_is_the_best() {
        let pair = |a, b| Pair::of(a, b, 1.0);
        let run = Run {
            haplotypes: vec![vec![0], vec![1], vec![2]],
            frequency: vec![0.2, 0.4, 0.4],
            chromosomes: vec![1.0, 2.5, 2.5],
            pairs: vec![
                vec![pair(0, 1), pair(0, 2), pair(1, 2)],
                vec![pair(0, 0), pair(1, 2)],
                vec![pair(0, 1), pair(1, 2)],
                Vec::new(),
            ],
            likely: vec![
                vec![0.25, 0.5, 0.25],
                vec![0.5, 0.5],
                // Written as 0.500 both: not by the digits nobody sees.
                vec![0.4999, 0.5001],
                Vec::new(),
            ],
            settled: true,
        };
        let best: Vec<Option<((u32, u32), f64)>> = run
            .best_pairs()
            .into_iter()
            .map(|best| best.map(|(pair, likely)| ((pair.a, pair.b), likely.value())))
            .collect();
        assert_eq!(best[0], Some(((0, 2), 0.5)));
        assert_eq!(best[1], Some(((0, 0), 0.5)));
        assert_eq!(best[2], Some(((0, 1), 0.5)));
        // A donor without pairs has no best one.
        assert_eq!(best[3], None);
    }

    #[test]
    fn the_pairs_carried_on_are_those_worth_keeping() {
        let pairs: Vec<Pair> = (0..5).map(|at| Pair::of(at, at + 1, 1.0)).collect();
        let likely = [0.2, 0.5, 0.2, 0.1 - 1e-3, 1e-3];
        let effort = |keep, most_pairs| Effort {
            keep,
            most_pairs,
            ..USUAL
        };
        let kept = |effort: &Effort| {
            let (kept, complete) = carried_on(&pairs, &likely, effort);
            (kept.iter().map(|pair| pair.a).collect::<Vec<_>>(), complete)
        };
        // All that are at least a hundredth of the best: 0.005.
        assert_eq!(kept(&effort(0.01, 100)), (vec![0, 1, 2, 3], true));
        assert_eq!(kept(&effort(0.001, 100)), (vec![0, 1, 2, 3, 4], true));
        // More than are carried on: the most likely, and of the two that
        // are as likely, the one that comes first. That not all were kept
        // is said.
        assert_eq!(kept(&effort(0.01, 2)), (vec![0, 1], false));
        assert_eq!(kept(&effort(0.01, 3)), (vec![0, 1, 2], false));
    }

    #[test]
    fn a_fit_that_is_stopped_early_says_so() {
        let mut a: Vec<&[State]> = Vec::new();
        a.extend([&[1][..]; 10]);
        a.extend([&[2][..]; 10]);
        a.extend([&[1, 2][..]; 20]);
        let one = gene("A", &a);
        assert!(Run::of_gene(&one, 0.02, &USUAL).settled);
        let two_rounds = Effort { rounds: 2, ..USUAL };
        let stopped = Run::of_gene(&one, 0.02, &two_rounds);
        assert!(!stopped.settled);
        // What is built on a run that had not settled has not settled.
        let alone = Run::of_gene(&one, 0.02, &USUAL);
        assert!(!stopped.with(&one, &alone, 0.02, &USUAL).settled);
        // Nor has a run that could not carry on all the pairs worth keeping.
        let one_pair = Effort {
            most_pairs: 1,
            ..USUAL
        };
        assert!(!alone.with(&one, &alone, 0.02, &one_pair).settled);
        assert!(alone.with(&one, &alone, 0.02, &USUAL).settled);
    }
}
