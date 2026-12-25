//! The haplotypes of a run of neighbouring genes, built gene by gene.
//!
//! The pairs of haplotypes a donor can have double with every gene at
//! which its two chromosomes differ. A run is therefore built one gene
//! at a time: the haplotypes of the run so far are joined with the
//! states of the next gene, what the donors carry is sampled
//! ([`super::sample`]), and of the pairs of each donor only those that
//! are not far less likely than its best are carried on
//! (partition-ligation: Niu, Qin, Xu and Liu, American Journal of Human
//! Genetics 70, 2002).
//!
//! The haplotypes of a run stand in the order of their states, the pairs
//! of a donor in the order of their haplotypes. Of two pairs that the
//! tables show as equally likely, the one whose haplotypes come first
//! counts as the better.

use super::cohort::State;
use super::limits::{self, Probability};
use super::pool::{Novelty, Pair};
use super::sample::{Effort, Found, Question, Versions};
use super::site::Site;
use crate::stats::random::Random;

/// A pair less likely than this share of the donor's best is not carried
/// on to the next gene. Chosen: with ten times this, 90 in 100 donors of
/// simulated cohorts that were said to be sure were right, with this 92;
/// with a tenth of it no more were, and it took three times as long.
const KEPT: f64 = 1e-4;

/// The most pairs carried on for a donor. Chosen: donors of the
/// simulated cohorts had at most a few hundred worth keeping; this is
/// what bounds the time and the memory for one that shows next to
/// nothing.
const MOST_PAIRS: usize = 1_000;

/// A run that is being built: from one of its ends, gene by gene.
#[derive(Debug, Clone)]
pub struct Building<'a> {
    novelty: &'a Novelty,
    /// The genes so far, in the order they were added.
    sites: Vec<&'a Site>,
    /// The states of every haplotype, in the order of the genes.
    haplotypes: Vec<Vec<State>>,
    pairs: Vec<Vec<Pair>>,
    /// For every donor, a number that those have in common of whom the
    /// same was seen at all genes so far.
    alike: Vec<usize>,
    found: Found,
    /// Whether every pair worth keeping was carried on.
    complete: bool,
}

impl<'a> Building<'a> {
    /// The run of one gene: its haplotypes are its states.
    pub fn of(site: &'a Site, novelty: &'a Novelty, effort: &Effort) -> Self {
        let haplotypes: Vec<Vec<State>> = (0..site.states() as State).map(|s| vec![s]).collect();
        let pairs: Vec<Vec<Pair>> = site
            .readings
            .iter()
            .map(|readings| {
                let mut pairs: Vec<Pair> = readings
                    .iter()
                    .map(|reading| {
                        let (x, y) = reading.states;
                        Pair::of(x.into(), y.into(), reading.chance)
                    })
                    .collect();
                pairs.sort_by_key(Pair::place);
                pairs
            })
            .collect();
        // To begin with, the chromosomes are taken to carry the states
        // by their shares.
        let mut random = Random::from_seed(3);
        let begin = pairs
            .iter()
            .map(|pairs| {
                let weights: Vec<f64> = pairs
                    .iter()
                    .map(|pair| {
                        let ways = if pair.a == pair.b { 1.0 } else { 2.0 };
                        let share = |state: u32| site.shares[state as usize];
                        ways * pair.chance * share(pair.a) * share(pair.b)
                    })
                    .collect();
                random.place(&weights, weights.iter().sum())
            })
            .collect();
        Self::sampled(
            novelty,
            vec![site],
            haplotypes,
            pairs,
            site.shows.clone(),
            begin,
            effort,
        )
    }

    fn sampled(
        novelty: &'a Novelty,
        sites: Vec<&'a Site>,
        haplotypes: Vec<Vec<State>>,
        pairs: Vec<Vec<Pair>>,
        alike: Vec<usize>,
        begin: Vec<usize>,
        effort: &Effort,
    ) -> Self {
        let shares: Vec<&[f64]> = sites.iter().map(|site| site.shares.as_slice()).collect();
        let found = Question {
            haplotypes: &haplotypes,
            versions: &Versions::among(&haplotypes),
            shares: &shares,
            novelty,
            pairs: &pairs,
            alike: &alike,
        }
        .sampled(begin, effort);
        Building {
            novelty,
            sites,
            haplotypes,
            pairs,
            alike,
            found,
            complete: true,
        }
    }

    /// The bits it takes to describe the cohort over the run.
    pub fn bits(&self) -> f64 {
        self.found.bits
    }

    /// The run with the next gene added.
    pub fn with(&self, site: &'a Site, effort: &Effort) -> Self {
        let states = site.states();
        // A haplotype of the longer run is one of the run so far with a
        // state of the next gene: `parent * states + state` names it.
        // Those that some donor can have get a place each; as the names
        // rise with the states, so do the places.
        let named = |parent: u32, state: State| parent as usize * states + state as usize;
        let mut place = vec![0u32; self.haplotypes.len() * states];
        for (pairs, readings) in self.pairs.iter().zip(&site.readings) {
            for (pair, reading) in pairs
                .iter()
                .flat_map(|pair| readings.iter().map(move |reading| (pair, reading)))
            {
                let (x, y) = reading.states;
                for (parent, state) in [(pair.a, x), (pair.b, y), (pair.a, y), (pair.b, x)] {
                    place[named(parent, state)] = 1;
                }
            }
        }
        let mut haplotypes = Vec::new();
        for (name, place) in place
            .iter_mut()
            .enumerate()
            .filter(|(_, place)| **place == 1)
        {
            *place = haplotypes.len() as u32;
            let mut states_of = self.haplotypes[name / states].clone();
            states_of.push((name % states) as State);
            haplotypes.push(states_of);
        }
        let joined = |parent: u32, state: State| place[named(parent, state)];

        // Each donor goes on from the pair it had, with states of the
        // next gene that have nothing to do with it yet.
        let mut random = Random::from_seed(4);
        let mut begin = Vec::with_capacity(self.pairs.len());
        let mut pairs = Vec::with_capacity(self.pairs.len());
        for ((before, readings), &now) in self.pairs.iter().zip(&site.readings).zip(&self.found.now)
        {
            let mut longer: Vec<(Pair, f64)> = Vec::new();
            for (at, pair) in before.iter().enumerate() {
                for reading in readings {
                    let (x, y) = reading.states;
                    let chance = pair.chance * reading.chance;
                    let weight = if at == now {
                        reading.chance * site.shares[x as usize] * site.shares[y as usize]
                    } else {
                        0.0
                    };
                    let mut join = |x: State, y: State| {
                        let pair = Pair::of(joined(pair.a, x), joined(pair.b, y), chance);
                        longer.push((pair, weight));
                    };
                    join(x, y);
                    // Which chromosome has which state matters when both
                    // the haplotypes and the states differ.
                    if x != y && pair.a != pair.b {
                        join(y, x);
                    }
                }
            }
            longer.sort_by_key(|(pair, _)| pair.place());
            let (of_donor, weights): (Vec<Pair>, Vec<f64>) = longer.into_iter().unzip();
            begin.push(random.place(&weights, weights.iter().sum()));
            pairs.push(of_donor);
        }

        let mut sites = self.sites.clone();
        sites.push(site);
        let mut run = Self::sampled(
            self.novelty,
            sites,
            haplotypes,
            pairs,
            both_alike(&self.alike, &site.shows),
            begin,
            effort,
        );
        let complete = run.keep_the_likely(&mut random);
        run.complete = self.complete && complete;
        run
    }

    /// Keep of the pairs of every donor those worth carrying on, and the
    /// haplotypes they are made of. Says whether these are all that are
    /// worth it.
    fn keep_the_likely(&mut self, random: &mut Random) -> bool {
        let mut complete = true;
        for (((pairs, likely), together), now) in self
            .pairs
            .iter_mut()
            .zip(&mut self.found.likely)
            .zip(&self.found.together)
            .zip(&mut self.found.now)
        {
            let either: Vec<f64> = likely
                .iter()
                .zip(together)
                .map(|(&alone, &together)| alone.max(together))
                .collect();
            let (kept, all) = carried_on(&either, MOST_PAIRS);
            complete &= all;
            *pairs = kept.iter().map(|&at| pairs[at]).collect();
            let total: f64 = kept.iter().map(|&at| likely[at]).sum();
            *likely = kept.iter().map(|&at| likely[at] / total).collect();
            // A donor who was just found with a pair that is not kept is
            // given another.
            *now = kept
                .iter()
                .position(|at| at == now)
                .unwrap_or_else(|| random.place(likely, 1.0));
        }
        let mut place = vec![0u32; self.haplotypes.len()];
        for pair in self.pairs.iter().flatten() {
            place[pair.a as usize] = 1;
            place[pair.b as usize] = 1;
        }
        let mut haplotypes = Vec::new();
        for (states, place) in self.haplotypes.iter_mut().zip(&mut place) {
            if *place == 1 {
                *place = haplotypes.len() as u32;
                haplotypes.push(std::mem::take(states));
            }
        }
        self.haplotypes = haplotypes;
        for pair in self.pairs.iter_mut().flatten() {
            pair.a = place[pair.a as usize];
            pair.b = place[pair.b as usize];
        }
        complete
    }

    /// The run, with how likely every pair is worked out by samples that
    /// go on until they agree.
    pub fn finished(self, effort: &Effort) -> Run {
        let shares: Vec<&[f64]> = self
            .sites
            .iter()
            .map(|site| site.shares.as_slice())
            .collect();
        let (likely, agreed) = Question {
            haplotypes: &self.haplotypes,
            versions: &Versions::among(&self.haplotypes),
            shares: &shares,
            novelty: self.novelty,
            pairs: &self.pairs,
            alike: &self.alike,
        }
        .agreed(&self.found.likely, effort);
        Run::of(self.haplotypes, self.pairs, likely, agreed && self.complete)
    }
}

/// For every donor, a number that those have in common who have both
/// numbers in common.
fn both_alike(these: &[usize], those: &[usize]) -> Vec<usize> {
    let mut kinds: Vec<(usize, usize)> = these.iter().copied().zip(those.iter().copied()).collect();
    let each = kinds.clone();
    kinds.sort_unstable();
    kinds.dedup();
    each.iter()
        .map(|kind| {
            kinds
                .binary_search(kind)
                .expect("the kind of a donor is among the kinds")
        })
        .collect()
}

/// The places of the pairs of a donor that are carried on, rising, and
/// whether these are all that are worth keeping: those at least [`KEPT`]
/// of the best. Of more than `most`, the most likely are kept; of pairs
/// that are equally likely, the one whose haplotypes come first.
fn carried_on(likely: &[f64], most: usize) -> (Vec<usize>, bool) {
    let best = likely.iter().copied().fold(0.0, f64::max);
    let mut kept: Vec<usize> = (0..likely.len())
        .filter(|&at| likely[at] >= KEPT * best)
        .collect();
    let complete = kept.len() <= most;
    if !complete {
        kept.sort_by(|&x, &y| likely[y].total_cmp(&likely[x]).then(x.cmp(&y)));
        kept.truncate(most);
        kept.sort_unstable();
    }
    (kept, complete)
}

/// The haplotypes of a run of genes, and what each donor probably has.
#[derive(Debug, Clone, Default)]
pub struct Run {
    /// The states of every haplotype, gene by gene. The haplotypes stand
    /// in the order of their states (of a run that is seen from its
    /// other end, [`Run::from_the_other_end`], in the order they had).
    pub haplotypes: Vec<Vec<State>>,
    /// The chromosomes expected to carry each haplotype.
    pub chromosomes: Vec<f64>,
    /// For every donor, the pairs it can have, in the order of their
    /// haplotypes.
    pub pairs: Vec<Vec<Pair>>,
    /// For every donor, how likely each of its pairs is.
    pub likely: Vec<Vec<f64>>,
    /// Whether the samples the numbers come from agreed in the end, and
    /// no donor had more pairs worth keeping than are carried on.
    pub settled: bool,
}

impl Run {
    pub fn of(
        haplotypes: Vec<Vec<State>>,
        pairs: Vec<Vec<Pair>>,
        likely: Vec<Vec<f64>>,
        settled: bool,
    ) -> Run {
        let mut chromosomes = vec![0.0; haplotypes.len()];
        for (pair, likely) in pairs.iter().flatten().zip(likely.iter().flatten()) {
            chromosomes[pair.a as usize] += likely;
            chromosomes[pair.b as usize] += likely;
        }
        Run {
            haplotypes,
            chromosomes,
            pairs,
            likely,
            settled,
        }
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

#[cfg(test)]
mod tests {
    use super::super::cohort::Gene;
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

    /// The run of these genes, built from the first.
    fn run_of(genes: &[Gene], missed: f64) -> Run {
        let novelty = Novelty::of(genes[0].seen.len());
        let sites: Vec<Site> = genes.iter().map(|gene| Site::of(gene, missed)).collect();
        let first = Building::of(&sites[0], &novelty, &USUAL);
        sites[1..]
            .iter()
            .fold(first, |run, site| run.with(site, &USUAL))
            .finished(&USUAL)
    }

    /// The expected chromosomes with these states.
    fn chromosomes(run: &Run, states: &[State]) -> f64 {
        run.haplotypes
            .iter()
            .position(|haplotype| haplotype == states)
            .map_or(0.0, |at| run.chromosomes[at])
    }

    /// The states of the most likely pair of a donor, and how likely it is.
    fn best(run: &Run, donor: usize) -> ([Vec<State>; 2], f64) {
        let (pair, likely) = run.best_pairs()[donor].expect("the donor has pairs");
        let states = |haplotype: u32| run.haplotypes[haplotype as usize].clone();
        ([states(pair.a), states(pair.b)], likely.value())
    }

    /// Ten donors with the first allele on both chromosomes, ten with
    /// the second on both, twenty with one of each.
    fn in_two_versions() -> Vec<&'static [State]> {
        [vec![&[1][..]; 10], vec![&[2]; 10], vec![&[1, 2]; 20]].concat()
    }

    #[test]
    fn the_share_of_a_haplotype_is_its_chromosomes_as_written_over_those_of_the_cohort() {
        // Thirty-two donors have sixty-four chromosomes. 13.96 chromosomes
        // are written as 14.0, and 14.0 of 64 is 0.21875, which the table
        // writes as 0.2188 however the sum behind 13.96 came out.
        let run = Run {
            haplotypes: vec![vec![1], vec![2]],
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
    fn two_genes_that_come_in_two_versions_give_two_haplotypes() {
        // The twenty with one of each show both alleles of both genes,
        // and by themselves could as well be 1-2 with 2-1.
        let shown = in_two_versions();
        let genes = [gene("A", &shown), gene("B", &shown)];
        // One gene: each allele on half of the eighty chromosomes.
        let alone = run_of(&genes[..1], 0.02);
        assert!((chromosomes(&alone, &[1]) - 40.0).abs() < 1.0, "{alone:?}");
        assert!((chromosomes(&alone, &[2]) - 40.0).abs() < 1.0);
        let run = run_of(&genes, 0.02);
        assert!(run.settled);
        assert!((chromosomes(&run, &[1, 1]) - 40.0).abs() < 1.0, "{run:?}");
        assert!((chromosomes(&run, &[2, 2]) - 40.0).abs() < 1.0);
        assert!(chromosomes(&run, &[1, 2]) + chromosomes(&run, &[2, 1]) < 0.5);
        assert!((run.accounted(2) - 1.0).abs() < 0.02);
        for at in 0..run.haplotypes.len() {
            let written = limits::chromosomes(run.chromosomes[at]).value();
            assert_eq!(run.share(at), written / 80.0);
        }
        // Every donor with both alleles of both genes has one of each haplotype.
        let (pair, likely) = best(&run, 39);
        assert_eq!(pair, [vec![1, 1], vec![2, 2]]);
        assert!(likely > 0.98, "{likely}");
    }

    #[test]
    fn a_missed_allele_brings_no_haplotype_of_its_own() {
        // As above, and one donor of the twenty with both shows only the
        // first allele of the second gene: its second allele was missed.
        let shown = in_two_versions();
        let mut b = shown.clone();
        b[39] = &[1];
        let genes = [gene("A", &shown), gene("B", &b)];
        let run = run_of(&genes, 0.03);
        // The donor has 1-1 and 2-2 like the others, not a haplotype 2-1
        // or one without the second gene.
        let (pair, likely) = best(&run, 39);
        assert_eq!(pair, [vec![1, 1], vec![2, 2]]);
        assert!(likely > 0.9, "{likely}");
        // When nothing can be missed, the donor needs a haplotype that no
        // other has: every pair it can have holds one.
        let run = run_of(&genes, 0.0);
        let ([one, other], _) = best(&run, 39);
        assert_eq!([one, other], [vec![1, 1], vec![2, 1]]);
        assert!(run.pairs[39].iter().all(|pair| {
            [pair.a, pair.b]
                .iter()
                .any(|&at| [vec![2, 1], vec![2, 0]].contains(&run.haplotypes[at as usize]))
        }));
    }

    #[test]
    fn a_donor_who_shows_nothing_of_a_gene_that_the_others_have_does_not_lack_it() {
        // As above, and of one donor of the twenty with both alleles of
        // the first gene nothing of the second was seen. That both its
        // alleles were missed is more probable than two haplotypes
        // without the gene that no other donor has.
        let shown = in_two_versions();
        let mut b = shown.clone();
        b[39] = &[];
        let run = run_of(&[gene("A", &shown), gene("B", &b)], 0.03);
        let (pair, likely) = best(&run, 39);
        assert_eq!(pair, [vec![1, 1], vec![2, 2]]);
        assert!(likely > 0.9, "{likely}");
        let without: f64 = [&[1, 0], &[2, 0]]
            .map(|states| chromosomes(&run, states))
            .iter()
            .sum();
        assert!(without < 0.5, "{without}");
    }

    #[test]
    fn a_donor_with_two_explanations_that_cost_the_same_is_sure_of_neither() {
        // Four genes in two versions, and a donor who shows only the
        // first allele of the last two: a haplotype of its own (the one
        // version, then the other), or two alleles missed of the usual
        // pair.
        let shown = in_two_versions();
        let mut fewer = shown.clone();
        fewer[39] = &[1];
        let genes = [
            gene("A", &shown),
            gene("B", &shown),
            gene("C", &fewer),
            gene("D", &fewer),
        ];
        let run = run_of(&genes, 0.03);
        let (_, likely) = best(&run, 39);
        assert!(likely < 0.9, "{likely}");
        let of = |haplotypes: [&[State]; 2]| -> f64 {
            run.pairs[39]
                .iter()
                .zip(&run.likely[39])
                .filter(|(pair, _)| {
                    let two = [pair.a, pair.b].map(|at| &run.haplotypes[at as usize][..]);
                    two == haplotypes
                })
                .map(|(_, likely)| likely)
                .sum()
        };
        // Both are possible, and neither is out of the question.
        assert!(of([&[1, 1, 1, 1], &[2, 2, 2, 2]]) > 0.05);
        assert!(of([&[1, 1, 1, 1], &[2, 2, 1, 1]]) > 0.05);
    }

    #[test]
    fn a_gene_that_some_chromosomes_lack_has_the_state_of_no_allele() {
        // Of forty donors, ten show nothing of the gene, twenty one
        // allele and ten that allele too: as when half of the chromosomes
        // lack the gene (none on both, on one, on neither).
        let shown = [vec![&[][..]; 10], vec![&[1][..]; 30]].concat();
        let run = run_of(&[gene("A", &shown)], 0.02);
        assert!((chromosomes(&run, &[0]) - 40.0).abs() < 4.0, "{run:?}");
        assert!((chromosomes(&run, &[1]) - 40.0).abs() < 4.0);
    }

    #[test]
    fn the_haplotypes_and_the_pairs_stand_in_the_order_of_their_states() {
        // Three genes; the donors show enough for several haplotypes.
        let a: Vec<&[State]> = vec![&[1], &[2], &[1, 2], &[1, 2], &[2], &[1]];
        let b: Vec<&[State]> = vec![&[2], &[1], &[1, 2], &[1], &[1, 2], &[2]];
        let c: Vec<&[State]> = vec![&[1], &[1, 2], &[2], &[1, 2], &[], &[1]];
        let run = run_of(&[gene("A", &a), gene("B", &b), gene("C", &c)], 0.03);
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
        let run = Run::of(
            vec![vec![0], vec![1], vec![2]],
            vec![
                vec![pair(0, 1), pair(0, 2), pair(1, 2)],
                vec![pair(0, 0), pair(1, 2)],
                vec![pair(0, 1), pair(1, 2)],
                Vec::new(),
            ],
            vec![
                vec![0.25, 0.5, 0.25],
                vec![0.5, 0.5],
                // Written as 0.500 both: not by the digits nobody sees.
                vec![0.4999, 0.5001],
                Vec::new(),
            ],
            true,
        );
        // Every donor's two chromosomes are shared out among its pairs.
        assert!((run.chromosomes.iter().sum::<f64>() - 6.0).abs() < 1e-12);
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
        let likely = [0.2, 0.5, 0.2, 0.0999, 0.5 * KEPT * 0.9];
        // All that are not far less likely than the best.
        assert_eq!(carried_on(&likely, 100), (vec![0, 1, 2, 3], true));
        // More than are carried on: the most likely, and of the two that
        // are as likely, the one that comes first. That not all were kept
        // is said.
        assert_eq!(carried_on(&likely, 2), (vec![0, 1], false));
        assert_eq!(carried_on(&likely, 3), (vec![0, 1, 2], false));
    }

    #[test]
    fn donors_are_alike_who_are_alike_in_both() {
        assert_eq!(
            both_alike(&[0, 0, 1, 1, 0], &[2, 2, 2, 5, 3]),
            [0, 0, 2, 3, 1]
        );
    }
}
