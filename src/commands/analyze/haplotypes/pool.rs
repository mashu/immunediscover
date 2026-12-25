//! The pool of haplotypes the chromosomes of a cohort are drawn from,
//! and the one measure that everything in this command goes by: how
//! probable the cohort is.
//!
//! A chromosome has one state at a gene: one of its alleles, or none. A
//! haplotype is the states of one chromosome over a run of genes. The
//! chromosomes of a cohort come one after the other, and each either
//! carries a haplotype that came before or brings a new one:
//!
//! - It carries a given haplotype with a chance in proportion to the
//!   chromosomes that already do.
//! - It brings a new one the more readily, the more different ones there
//!   are among the chromosomes so far ([`Novelty`]). This is not a limit
//!   that is set: it is learned from the cohort.
//! - A new haplotype is written gene by gene, each state as it follows
//!   the state of the gene before in the haplotypes that are already on
//!   the list ([`List`]). A chromosome put together from two known ones
//!   follows one of them, then the other, and is dear at the one place
//!   where it changes over; a haplotype that follows none is dear at
//!   every gene.
//! - Of the two chromosomes of a donor, the alleles are seen, each
//!   missed with a chance that is set ([`super::site::readings`]).
//!
//! (A Chinese restaurant process, or Dirichlet process, whose
//! concentration is integrated out, over a base measure that is a Markov
//! chain along the genes, integrated out as well. Haplotypes were first
//! inferred under such a pool by Stephens, Smith and Donnelly, American
//! Journal of Human Genetics 68, 2001, and Xing, Jordan and Sharan,
//! Journal of Computational Biology 14, 2007.)
//!
//! The probability of the cohort so has three prices in it, all in the
//! same coin: that of the list of haplotypes, that of naming one for
//! every chromosome, and that of the alleles that were missed. No order
//! of the chromosomes is better than another: the probability is the
//! same in any.
//!
//! Two things follow that hold in all of this command. A haplotype no
//! other donor has is possible, at a price that is neither nought nor
//! without bounds: a donor whose alleles can be explained by such a
//! haplotype or by a few missed ones is not sure of either as long as
//! the two prices are alike. And no donor is evidence for its own
//! haplotypes: what it carries is weighed by what the others carry
//! ([`Pool::weigh`]).

use libm::lgamma;

use super::cohort::State;

/// How readily a chromosome brings a haplotype that is not on the list
/// yet, for a cohort of so many chromosomes.
///
/// With a readiness `a`, the next chromosome after `n` brings a new
/// haplotype with the chance `a / (a + n)`, and the chance of `n`
/// chromosomes to carry `k` haplotypes in a given way is `aᵏ Γ(a) /
/// Γ(a + n)` times `(m - 1)!` for every haplotype on `m` of them. The
/// readiness is not known. Every one is possible, in such proportions
/// that the chance of two chromosomes to carry different haplotypes,
/// `a / (a + 1)`, may be anything between 0 and 1, all alike; what is
/// kept here is the sum over all of them.
#[derive(Debug, Clone)]
pub struct Novelty {
    /// For every number of haplotypes, the logarithm of that sum.
    ln: Vec<f64>,
    /// For every number of haplotypes on the list, how readily one more
    /// comes, on the scale on which a haplotype weighs as much as the
    /// chromosomes that carry it.
    of_one_more: Vec<f64>,
}

impl Novelty {
    /// For the two chromosomes each of so many donors.
    pub fn of(donors: usize) -> Self {
        let chromosomes = 2 * donors;
        // The sum runs over the logarithm of the readiness, in steps
        // that are fine beside the width of what is added up, from
        // where one chromosome in a hundred thousand is new to where
        // those of a cohort of ten thousand are all new.
        const STEP: f64 = 0.05;
        let grid: Vec<(f64, f64)> = (-240..=400)
            .map(|step| {
                let ln_a = f64::from(step) * STEP;
                let a = ln_a.exp();
                // a / (a + 1) spread evenly, seen along ln a.
                let spread = ln_a - 2.0 * a.ln_1p();
                (
                    ln_a,
                    spread + lgamma(a) - lgamma(a + chromosomes as f64) + STEP.ln(),
                )
            })
            .collect();
        // One more than can be: the two chromosomes of a donor are
        // weighed as if both were new before it is known.
        let ln: Vec<f64> = (0..=chromosomes + 2)
            .map(|haplotypes| {
                let terms = grid
                    .iter()
                    .map(|(ln_a, rest)| rest + ln_a * haplotypes as f64);
                let most = terms.clone().fold(f64::NEG_INFINITY, f64::max);
                most + terms.map(|term| (term - most).exp()).sum::<f64>().ln()
            })
            .collect();
        Novelty {
            of_one_more: ln.windows(2).map(|two| (two[1] - two[0]).exp()).collect(),
            ln,
        }
    }
}

/// In the list of haplotypes, a state counts as following another as
/// often as it does, and once more in all by its share of the
/// chromosomes. Chosen: one is as much as a single haplotype on the
/// list says. It matters little: with 0.3, 1 and 3, 89, 92 and 93 in 100
/// donors of simulated cohorts that were said to be sure were right (48
/// and 96 donors, 14 genes).
const BY_SHARE: f64 = 1.0;

/// The haplotypes that some chromosome carries, each once, and what it
/// takes to add another: which state follows which, from gene to gene.
#[derive(Debug, Clone)]
struct List<'a> {
    haplotypes: &'a [Vec<State>],
    /// Gene by gene, the share of the chromosomes with each state.
    shares: &'a [&'a [f64]],
    /// Gene by gene, the haplotypes on the list that go from a state of
    /// the gene before to a state of this one: `states` for each state
    /// before. The first gene has one row, as if all came from the same.
    steps: Vec<Vec<f64>>,
    /// The haplotypes that stand at each state of the gene before.
    from: Vec<Vec<f64>>,
    /// The chance of each step, as the list has it now.
    chances: Vec<Vec<f64>>,
}

impl<'a> List<'a> {
    fn empty(haplotypes: &'a [Vec<State>], shares: &'a [&'a [f64]]) -> Self {
        let before = |gene: usize| gene.checked_sub(1).map_or(1, |before| shares[before].len());
        let genes = 0..shares.len();
        List {
            haplotypes,
            shares,
            steps: genes
                .clone()
                .map(|gene| vec![0.0; before(gene) * shares[gene].len()])
                .collect(),
            from: genes.clone().map(|gene| vec![0.0; before(gene)]).collect(),
            // Of a list with nothing on it, a state follows any other by
            // its share.
            chances: genes
                .map(|gene| shares[gene].repeat(before(gene)))
                .collect(),
        }
    }

    /// The steps of a haplotype: from gene to gene, the row of the state
    /// before and the state.
    fn steps_of(&self, haplotype: u32) -> impl Iterator<Item = (usize, usize)> + use<'a> {
        let states: &'a [State] = &self.haplotypes[haplotype as usize];
        let before = std::iter::once(0).chain(states.iter().map(|&state| state as usize));
        before.zip(states.iter().map(|&state| state as usize))
    }

    /// Put a haplotype on the list (`by` 1) or take it off (`by` -1).
    fn change(&mut self, haplotype: u32, by: f64) {
        for (gene, (row, state)) in self.steps_of(haplotype).enumerate() {
            let shares = self.shares[gene];
            let row_at = row * shares.len();
            self.steps[gene][row_at + state] += by;
            self.from[gene][row] += by;
            let all = self.from[gene][row] + BY_SHARE;
            let steps = &self.steps[gene][row_at..row_at + shares.len()];
            let chances = &mut self.chances[gene][row_at..row_at + shares.len()];
            for ((chance, step), share) in chances.iter_mut().zip(steps).zip(shares) {
                *chance = (step + BY_SHARE * share) / all;
            }
        }
    }

    /// The chance that the next haplotype on the list is this one.
    fn chance_of(&self, haplotype: u32) -> f64 {
        self.steps_of(haplotype)
            .zip(self.shares.iter().zip(&self.chances))
            .map(|((row, state), (shares, chances))| chances[row * shares.len() + state])
            .product()
    }

    /// The logarithm of the chance of the whole list: of its haplotypes
    /// one after the other, in any order.
    fn ln(&self) -> f64 {
        let mut ln = 0.0;
        for ((shares, steps), from) in self.shares.iter().zip(&self.steps).zip(&self.from) {
            for (row, &all) in from.iter().enumerate().filter(|(_, &all)| all > 0.0) {
                ln += lgamma(BY_SHARE) - lgamma(BY_SHARE + all);
                let steps = &steps[row * shares.len()..];
                for (&share, &times) in shares.iter().zip(steps).filter(|(_, &times)| times > 0.0) {
                    let by_share = BY_SHARE * share;
                    ln += lgamma(by_share + times) - lgamma(by_share);
                }
            }
        }
        ln
    }
}

/// Two haplotypes a donor can have, with the chance of seeing of them
/// what was seen. `a <= b`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pair {
    pub a: u32,
    pub b: u32,
    pub chance: f64,
}

impl Pair {
    /// The two haplotypes `x` and `y`, the one that comes first as `a`.
    pub fn of(x: u32, y: u32, chance: f64) -> Pair {
        Pair {
            a: x.min(y),
            b: x.max(y),
            chance,
        }
    }

    /// Its place among the pairs of a donor: by its haplotypes.
    pub fn place(&self) -> (u32, u32) {
        (self.a, self.b)
    }

    /// The chance of what was seen when the donor has these two, the
    /// one from either parent.
    fn both_ways(&self) -> f64 {
        if self.a == self.b {
            self.chance
        } else {
            2.0 * self.chance
        }
    }
}

/// What the chromosomes of a cohort carry, one haplotype each, and how
/// probable that is.
pub struct Pool<'a> {
    novelty: &'a Novelty,
    list: List<'a>,
    /// The chromosomes that carry each haplotype.
    chromosomes: Vec<f64>,
    /// The haplotypes that some chromosome carries.
    listed: usize,
    /// The chance of each haplotype to be the next on the list, and the
    /// list it was worked out for.
    chance: Vec<(f64, u64)>,
    /// A number for the list as it stands: another for another list.
    edition: u64,
    editions: u64,
}

impl<'a> Pool<'a> {
    /// A pool without chromosomes, over these haplotypes. `shares` has,
    /// gene by gene, the share of the chromosomes with each state.
    pub fn empty(
        haplotypes: &'a [Vec<State>],
        shares: &'a [&'a [f64]],
        novelty: &'a Novelty,
    ) -> Self {
        Pool {
            novelty,
            list: List::empty(haplotypes, shares),
            chromosomes: vec![0.0; haplotypes.len()],
            listed: 0,
            chance: vec![(0.0, u64::MAX); haplotypes.len()],
            edition: 0,
            editions: 0,
        }
    }

    /// The donor's two chromosomes come in.
    pub fn add(&mut self, pair: &Pair) {
        for haplotype in [pair.a, pair.b] {
            let on = &mut self.chromosomes[haplotype as usize];
            *on += 1.0;
            if *on == 1.0 {
                self.listed += 1;
                self.list.change(haplotype, 1.0);
                self.editions += 1;
                self.edition = self.editions;
            }
        }
    }

    /// The donor's two chromosomes, which came in before, go out.
    fn remove(&mut self, pair: &Pair) {
        for haplotype in [pair.a, pair.b] {
            let on = &mut self.chromosomes[haplotype as usize];
            *on -= 1.0;
            if *on == 0.0 {
                self.listed -= 1;
                self.list.change(haplotype, -1.0);
                self.editions += 1;
                self.edition = self.editions;
            }
        }
    }

    /// Weigh the pairs a donor can have by what all other donors carry:
    /// `weights` is filled with the weight of every pair, in proportion
    /// to how probable it is, and the sum is handed back.
    fn weigh(&mut self, pairs: &[Pair], weights: &mut Vec<f64>) -> f64 {
        // The first new haplotype, and a second beside it. That the
        // second is written after the first is on the list is left out:
        // it is one more line on a long list.
        let one_new = self.novelty.of_one_more[self.listed];
        let two_new = one_new * self.novelty.of_one_more[self.listed + 1];
        weights.clear();
        let mut total = 0.0;
        for pair in pairs {
            let (on_a, on_b) = (
                self.chromosomes[pair.a as usize],
                self.chromosomes[pair.b as usize],
            );
            let both = match (on_a > 0.0, on_b > 0.0) {
                (true, true) if pair.a == pair.b => on_a * (on_a + 1.0),
                (true, true) => on_a * on_b,
                (true, false) => on_a * one_new * self.chance_of(pair.b),
                (false, true) => on_b * one_new * self.chance_of(pair.a),
                // Two chromosomes with the same new haplotype: the first
                // brings it, the second carries what the first does.
                (false, false) if pair.a == pair.b => one_new * self.chance_of(pair.a),
                (false, false) => two_new * self.chance_of(pair.a) * self.chance_of(pair.b),
            };
            let weight = pair.both_ways() * both;
            weights.push(weight);
            total += weight;
        }
        total
    }

    /// The chance that a haplotype is the next new one. It is worked out
    /// once for every list.
    fn chance_of(&mut self, haplotype: u32) -> f64 {
        let (chance, edition) = self.chance[haplotype as usize];
        if edition == self.edition {
            return chance;
        }
        let chance = self.list.chance_of(haplotype);
        self.chance[haplotype as usize] = (chance, self.edition);
        chance
    }

    /// The donor who has `now` takes another of its `pairs`, by what all
    /// other donors carry: `choose` is given the weight of every pair
    /// and their sum, and says which.
    pub fn exchange(
        &mut self,
        pairs: &[Pair],
        now: usize,
        weights: &mut Vec<f64>,
        choose: impl FnOnce(&[f64], f64) -> usize,
    ) -> usize {
        let before = self.edition;
        self.remove(&pairs[now]);
        let total = self.weigh(pairs, weights);
        let next = choose(weights, total);
        self.add(&pairs[next]);
        if next == now {
            // The list is the one it was, and what was worked out for it
            // still holds.
            self.edition = before;
        }
        next
    }

    /// All chromosomes that carry `haplotype` carry another of its
    /// `versions` instead (it is one of them itself), by how probable the
    /// cohort is with each: `seen` has, for every version, the chance of
    /// what was seen of the donors, on any scale. A version that other
    /// chromosomes carry already is left out: the two would be one from
    /// then on. `choose` is given the weight of every version and their
    /// sum, and says which.
    pub fn rewrite(
        &mut self,
        haplotype: u32,
        versions: &[u32],
        seen: &[f64],
        choose: impl FnOnce(&[f64], f64) -> usize,
    ) -> usize {
        let before = self.edition;
        let on = std::mem::take(&mut self.chromosomes[haplotype as usize]);
        self.list.change(haplotype, -1.0);
        self.editions += 1;
        self.edition = self.editions;
        let weights: Vec<f64> = versions
            .iter()
            .zip(seen)
            .map(|(&version, &seen)| {
                if self.chromosomes[version as usize] > 0.0 || seen == 0.0 {
                    0.0
                } else {
                    seen * self.chance_of(version)
                }
            })
            .collect();
        let next = choose(&weights, weights.iter().sum());
        self.chromosomes[versions[next] as usize] = on;
        self.list.change(versions[next], 1.0);
        if versions[next] == haplotype {
            self.edition = before;
        } else {
            self.editions += 1;
            self.edition = self.editions;
        }
        next
    }

    /// The haplotypes that some chromosome carries.
    #[cfg(test)]
    pub fn listed(&self) -> usize {
        self.listed
    }

    /// The logarithm of the probability of what the chromosomes carry:
    /// the list of haplotypes, and one of them for every chromosome.
    pub fn ln(&self) -> f64 {
        let named: f64 = self
            .chromosomes
            .iter()
            .filter(|&&on| on > 2.0)
            .map(|&on| lgamma(on))
            .sum();
        self.novelty.ln[self.listed] + self.list.ln() + named
    }

    /// The logarithm of the chance of what was seen of a donor who has
    /// this pair.
    pub fn ln_seen(pair: &Pair) -> f64 {
        pair.both_ways().ln()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The haplotypes of the tests over four genes with two alleles
    /// each, and how common each state of a gene is.
    const SHARES: [&[f64]; 4] = [&[0.1, 0.5, 0.4]; 4];

    fn haplotypes() -> Vec<Vec<State>> {
        vec![
            vec![1, 1, 1, 1],
            vec![1, 1, 2, 2],
            vec![1, 2, 1, 2],
            vec![2, 2, 2, 2],
        ]
    }

    #[test]
    fn two_chromosomes_differ_as_readily_as_not_and_all_ways_to_carry_haplotypes_add_up() {
        // One donor: its two chromosomes carry the same haplotype in one
        // way and two different ones in one, and either is as likely.
        let one = Novelty::of(1);
        assert!((one.ln[1].exp() - 0.5).abs() < 1e-5, "{one:?}");
        assert!((one.ln[2].exp() - 0.5).abs() < 1e-5);
        // Four chromosomes carry 1, 2, 3 or 4 haplotypes in 6, 11, 6 and
        // 1 ways, each haplotype counted (m - 1)! times (the Stirling
        // numbers of the first kind).
        let two = Novelty::of(2);
        let all: f64 = [6.0, 11.0, 6.0, 1.0]
            .iter()
            .zip(&two.ln[1..])
            .map(|(ways, ln)| ways * ln.exp())
            .sum();
        assert!((all - 1.0).abs() < 1e-5, "{all}");
        // The more haplotypes there are, the more readily one more comes.
        let many = Novelty::of(48);
        assert!(many.of_one_more.windows(2).all(|two| two[0] < two[1]));
    }

    #[test]
    fn the_list_is_as_probable_in_any_order() {
        let haplotypes = haplotypes();
        for order in [[0, 1, 2, 3], [3, 0, 2, 1], [2, 3, 1, 0]] {
            let mut list = List::empty(&haplotypes, &SHARES);
            let mut one_by_one = 0.0;
            for haplotype in order {
                one_by_one += list.chance_of(haplotype).ln();
                list.change(haplotype, 1.0);
            }
            assert!((list.ln() - one_by_one).abs() < 1e-9);
            // Taken off again, nothing is left of them.
            for haplotype in order {
                list.change(haplotype, -1.0);
            }
            assert_eq!(list.ln(), 0.0);
            assert!((list.chance_of(0) - 0.5f64.powi(4)).abs() < 1e-12);
        }
    }

    #[test]
    fn a_haplotype_put_together_from_two_known_ones_is_cheaper_than_one_that_follows_none() {
        // Two haplotypes on the list, of eight genes.
        let shares = [SHARES[0]; 8];
        let haplotypes = [
            vec![1, 1, 1, 1, 1, 1, 1, 1],
            vec![2, 2, 2, 2, 2, 2, 2, 2],
            vec![1, 1, 1, 1, 2, 2, 2, 2],
            vec![1, 2, 1, 2, 1, 2, 1, 2],
        ];
        let mut list = List::empty(&haplotypes, &shares);
        list.change(0, 1.0);
        list.change(1, 1.0);
        let (joined, mixed) = (list.chance_of(2), list.chance_of(3));
        assert!(joined > 20.0 * mixed, "{joined} {mixed}");
        // It is dearer than one that follows a single one all along.
        assert!(joined < list.chance_of(0));
        // By the shares alone the two would cost nearly the same.
        let by_shares =
            |states: &[State]| -> f64 { states.iter().map(|&s| SHARES[0][s as usize]).product() };
        assert_eq!(by_shares(&haplotypes[2]), by_shares(&haplotypes[3]));
    }

    #[test]
    fn a_donor_is_weighed_by_how_probable_the_cohort_is_with_each_of_its_pairs() {
        let haplotypes = haplotypes();
        let novelty = Novelty::of(4);
        let mut pool = Pool::empty(&haplotypes, &SHARES, &novelty);
        for (a, b) in [(0, 0), (0, 1), (1, 1)] {
            pool.add(&Pair::of(a, b, 1.0));
        }
        // Both known; the same twice; a new one beside a known one; the
        // same new one twice.
        let pairs = [
            Pair::of(0, 1, 0.9),
            Pair::of(1, 1, 0.3),
            Pair::of(0, 3, 0.8),
            Pair::of(2, 2, 0.7),
        ];
        let mut weights = Vec::new();
        let total = pool.weigh(&pairs, &mut weights);
        assert!((total - weights.iter().sum::<f64>()).abs() < 1e-12);
        let ln: Vec<f64> = pairs
            .iter()
            .map(|pair| {
                pool.add(pair);
                let ln = pool.ln() + Pool::ln_seen(pair);
                pool.remove(pair);
                ln
            })
            .collect();
        let first = ln[0];
        for (weight, ln) in weights.iter().zip(&ln).skip(1) {
            let (by_weight, by_pool) = ((weight / weights[0]).ln(), ln - first);
            assert!((by_weight - by_pool).abs() < 1e-9, "{by_weight} {by_pool}");
        }
    }

    #[test]
    fn a_haplotype_is_weighed_against_another_version_by_how_probable_the_cohort_is_with_each() {
        let haplotypes = haplotypes();
        let novelty = Novelty::of(3);
        let mut pool = Pool::empty(&haplotypes, &SHARES, &novelty);
        for (a, b) in [(0, 1), (1, 3), (1, 1)] {
            pool.add(&Pair::of(a, b, 1.0));
        }
        // All four chromosomes with the second haplotype carry the third
        // instead; the fourth is carried by another already.
        let mut weights = Vec::new();
        let ln = pool.ln();
        let next = pool.rewrite(1, &[1, 2, 3], &[1.0, 0.5, 1.0], |given, _| {
            weights = given.to_vec();
            1
        });
        assert_eq!(next, 1);
        assert_eq!(weights[2], 0.0);
        let by_weight = (weights[1] / weights[0]).ln();
        assert!((by_weight - (pool.ln() + 0.5f64.ln() - ln)).abs() < 1e-9);
        assert_eq!(pool.chromosomes, [1.0, 0.0, 4.0, 1.0]);
        // And back again.
        pool.rewrite(2, &[1, 2], &[1.0, 1.0], |_, _| 0);
        assert!((pool.ln() - ln).abs() < 1e-9);
    }

    #[test]
    fn a_donor_who_keeps_its_pair_leaves_the_pool_as_it_was() {
        let haplotypes = haplotypes();
        let novelty = Novelty::of(2);
        let mut pool = Pool::empty(&haplotypes, &SHARES, &novelty);
        let pairs = [Pair::of(0, 1, 1.0), Pair::of(2, 3, 1.0)];
        pool.add(&pairs[0]);
        pool.add(&Pair::of(0, 0, 1.0));
        let before = (pool.ln(), pool.listed());
        let mut weights = Vec::new();
        assert_eq!(pool.exchange(&pairs, 0, &mut weights, |_, _| 0), 0);
        let kept = weights.clone();
        assert_eq!((pool.ln(), pool.listed()), before);
        // To the other pair and back: the weights are the same again.
        assert_eq!(pool.exchange(&pairs, 0, &mut weights, |_, _| 1), 1);
        assert_eq!(pool.listed(), 3);
        assert_eq!(pool.exchange(&pairs, 1, &mut weights, |_, _| 0), 0);
        assert_eq!(weights, kept);
        assert_eq!(pool.listed(), before.1);
    }
}
