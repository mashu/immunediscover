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

use std::collections::HashMap;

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
        match state {
            0 => "",
            k => &self.alleles[k as usize - 1],
        }
    }
}

/// What is taken from the expected chromosomes of every haplotype.
const NEEDED: f64 = 1.0;
/// A pair less likely than this share of the donor's best is dropped.
const KEEP: f64 = 1e-4;
/// The most pairs carried on for a donor.
const MOST_PAIRS: usize = 100;
const ROUNDS: usize = 300;
const SETTLED: f64 = 1e-7;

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
#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub a: u32,
    pub b: u32,
    pub chance: f64,
}

/// The haplotypes of a run of genes.
#[derive(Debug, Clone, Default)]
pub struct Run {
    /// The states of every haplotype, gene by gene.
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
    /// For every donor, the pairs it can have.
    pub pairs: Vec<Vec<Pair>>,
    /// For every donor, how likely each of its pairs is.
    pub likely: Vec<Vec<f64>>,
}

impl Run {
    /// One gene by itself: its haplotypes are its states.
    pub fn of_gene(gene: &Gene, missed: f64) -> Run {
        let states = gene.alleles.len() + 1;
        let pairs: Vec<Vec<Pair>> = gene
            .seen
            .iter()
            .map(|seen| {
                options(seen, gene.alleles.len(), missed)
                    .into_iter()
                    .map(|(x, y, chance)| Pair {
                        a: x as u32,
                        b: y as u32,
                        chance,
                    })
                    .collect()
            })
            .collect();
        let haplotypes = (0..states as State).map(|state| vec![state]).collect();
        fitted(haplotypes, pairs, vec![1.0 / states as f64; states])
    }

    /// The run with the next gene added. `alone` is that gene by itself.
    pub fn with(&self, gene: &Gene, alone: &Run, missed: f64) -> Run {
        let mut ids: HashMap<(u32, State), u32> = HashMap::new();
        let mut haplotypes: Vec<Vec<State>> = Vec::new();
        let mut start: Vec<f64> = Vec::new();
        let mut id_of = |parent: u32, state: State| -> u32 {
            *ids.entry((parent, state)).or_insert_with(|| {
                let mut states = self.haplotypes[parent as usize].clone();
                states.push(state);
                haplotypes.push(states);
                // To begin with, the next gene has nothing to do with the run.
                start.push(self.frequency[parent as usize] * alone.frequency[state as usize]);
                haplotypes.len() as u32 - 1
            })
        };
        let mut pairs: Vec<Vec<Pair>> = Vec::with_capacity(self.pairs.len());
        for (donor, before) in self.pairs.iter().enumerate() {
            let options = options(&gene.seen[donor], gene.alleles.len(), missed);
            let mut joined = Vec::with_capacity(before.len() * options.len() * 2);
            for pair in before {
                for &(x, y, chance) in &options {
                    let mut join = |x: State, y: State| {
                        let (a, b) = (id_of(pair.a, x), id_of(pair.b, y));
                        joined.push(Pair {
                            a: a.min(b),
                            b: a.max(b),
                            chance: pair.chance * chance,
                        });
                    };
                    join(x, y);
                    // Which chromosome has which state matters when both
                    // the haplotypes and the states differ.
                    if x != y && pair.a != pair.b {
                        join(y, x);
                    }
                }
            }
            pairs.push(joined);
        }
        let total: f64 = start.iter().sum();
        if total > 0.0 {
            start.iter_mut().for_each(|share| *share /= total);
        }
        let all = fitted(haplotypes, pairs, start);
        // Carry on only the pairs that are not far less likely than the
        // best of the donor, and set the frequencies by them.
        let mut kept: Vec<Vec<Pair>> = Vec::with_capacity(all.pairs.len());
        for (pairs, likely) in all.pairs.iter().zip(&all.likely) {
            let mut order: Vec<usize> = (0..pairs.len()).collect();
            order.sort_by(|&x, &y| likely[y].total_cmp(&likely[x]));
            let best = order.first().map_or(0.0, |&first| likely[first]);
            kept.push(
                order
                    .into_iter()
                    .take(MOST_PAIRS)
                    .filter(|&at| likely[at] >= KEEP * best)
                    .map(|at| pairs[at])
                    .collect(),
            );
        }
        fitted(all.haplotypes, kept, all.frequency)
    }

    /// The same run with its genes counted from the other end: the
    /// states of every haplotype in the other order.
    pub fn turned(mut self) -> Run {
        for states in &mut self.haplotypes {
            states.reverse();
        }
        self
    }

    /// The share of the chromosomes of the cohort that carry haplotype
    /// `at`: its expected chromosomes of the two of every donor.
    pub fn share(&self, at: usize) -> f64 {
        let all = 2.0 * self.pairs.len() as f64;
        if all > 0.0 {
            self.chromosomes[at] / all
        } else {
            0.0
        }
    }

    /// The share of the chromosomes that haplotypes on at least
    /// `min_chromosomes` chromosomes account for.
    pub fn accounted(&self, min_chromosomes: f64) -> f64 {
        let all = 2.0 * self.pairs.len() as f64;
        self.chromosomes
            .iter()
            .filter(|&&chromosomes| chromosomes >= min_chromosomes)
            // From nought: the sum of no numbers is written as -0.
            .fold(0.0, |sum, chromosomes| sum + chromosomes)
            / all
    }

    /// The most likely pair of every donor, and how likely it is.
    pub fn best_pairs(&self) -> Vec<(Pair, f64)> {
        self.pairs
            .iter()
            .zip(&self.likely)
            .map(|(pairs, likely)| {
                let mut best = 0;
                for at in 1..pairs.len() {
                    if likely[at] > likely[best] {
                        best = at;
                    }
                }
                (pairs[best], likely[best])
            })
            .collect()
    }
}

/// How likely each pair of every donor is at these frequencies, and the
/// chromosomes that gives every haplotype.
fn expected(pairs: &[Vec<Pair>], frequency: &[f64]) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut chromosomes = vec![0.0; frequency.len()];
    let likely = pairs
        .iter()
        .map(|pairs| {
            let mut weights: Vec<f64> = pairs
                .iter()
                .map(|pair| {
                    let both = frequency[pair.a as usize] * frequency[pair.b as usize];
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
/// have, beginning with `start`.
fn fitted(haplotypes: Vec<Vec<State>>, pairs: Vec<Vec<Pair>>, start: Vec<f64>) -> Run {
    let mut frequency = start;
    for _ in 0..ROUNDS {
        let (_, chromosomes) = expected(&pairs, &frequency);
        // A haplotype has to be needed by more than one chromosome.
        let kept: Vec<f64> = chromosomes
            .iter()
            .map(|&chromosomes| (chromosomes - NEEDED).max(1e-9))
            .collect();
        let total: f64 = kept.iter().sum();
        let mut change: f64 = 0.0;
        for (share, kept) in frequency.iter_mut().zip(&kept) {
            let now = kept / total;
            change = change.max((now - *share).abs());
            *share = now;
        }
        if change < SETTLED {
            break;
        }
    }
    let (likely, chromosomes) = expected(&pairs, &frequency);
    Run {
        haplotypes,
        frequency,
        chromosomes,
        pairs,
        likely,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let alone = (Run::of_gene(&first, 0.02), Run::of_gene(&second, 0.02));
        // One gene: each allele on half of the eighty chromosomes.
        assert!((chromosomes(&alone.0, &[1]) - 40.0).abs() < 0.5);
        assert!((chromosomes(&alone.0, &[2]) - 40.0).abs() < 0.5);
        assert!(chromosomes(&alone.0, &[0]) < 0.5);
        let run = alone.0.with(&second, &alone.1, 0.02);
        assert!((chromosomes(&run, &[1, 1]) - 40.0).abs() < 0.5, "{run:?}");
        assert!((chromosomes(&run, &[2, 2]) - 40.0).abs() < 0.5);
        assert!(chromosomes(&run, &[1, 2]) + chromosomes(&run, &[2, 1]) < 0.5);
        assert!((run.accounted(2.0) - 1.0).abs() < 0.02);
        // The shares of the chromosomes are the chromosomes over the
        // eighty of the cohort, and add up to one; the weights of the
        // pool are another thing.
        let shares: Vec<f64> = (0..run.haplotypes.len()).map(|at| run.share(at)).collect();
        assert!((shares.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        for (at, share) in shares.iter().enumerate() {
            assert_eq!(*share, run.chromosomes[at] / 80.0);
        }
        // Every donor with both alleles of both genes has one of each haplotype.
        let pairs = run.best_pairs();
        let (pair, likely) = pairs[39];
        let mut states = [
            run.haplotypes[pair.a as usize].clone(),
            run.haplotypes[pair.b as usize].clone(),
        ];
        states.sort();
        assert_eq!(states, [vec![1, 1], vec![2, 2]]);
        assert!(likely > 0.99);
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
        let alone = (Run::of_gene(&first, 0.02), Run::of_gene(&second, 0.02));
        let run = alone.0.with(&second, &alone.1, 0.02);
        // The donor has 1-1 and 2-2 like the others, not a haplotype 2-1
        // or one without the second gene.
        assert!(chromosomes(&run, &[2, 1]) < 0.1, "{run:?}");
        assert!(chromosomes(&run, &[2, 0]) < 0.1);
        assert!((chromosomes(&run, &[2, 2]) - 40.0).abs() < 0.5);
        // When nothing can be missed, the donor needs a haplotype that no
        // other has.
        let alone = (Run::of_gene(&first, 0.0), Run::of_gene(&second, 0.0));
        let run = alone.0.with(&second, &alone.1, 0.0);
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
        let run = Run::of_gene(&gene("A", &seen), 0.02);
        assert!((chromosomes(&run, &[0]) - 40.0).abs() < 3.0, "{run:?}");
        assert!((chromosomes(&run, &[1]) - 40.0).abs() < 3.0);
    }
}
