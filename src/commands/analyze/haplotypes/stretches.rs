//! Where one stretch of a locus ends and the next begins.
//!
//! Over a few neighbouring genes the chromosomes of a cohort come in a
//! few versions. Over more genes they come in more, because chromosomes
//! are put together anew from one generation to the next, at some places
//! more often than at others. A stretch is a run of genes whose versions
//! are inherited in one piece.
//!
//! The locus is cut so that the chromosomes of the cohort are described
//! most briefly (the principle of the minimum description length, as it
//! is used to find haplotype blocks). A stretch is described by the list
//! of its haplotypes, each spelled out gene by gene with how common it
//! is, and by saying of every chromosome which of them it carries. Joining two runs of genes
//! pays when their versions go together: the joined list is hardly
//! longer, and one says of every chromosome once which version it
//! carries, not twice. It does not pay when they have nothing to do with
//! each other: the list would have to hold every combination.
//!
//! A run is built gene by gene ([`super::model`]), and of the pairs of
//! haplotypes a donor can have, those that look unlikely on the way are
//! given up. What comes of a run so depends a little on the end it is
//! built from. Every run is therefore built from both of its ends, and
//! the shorter of the two descriptions is the one that counts: both
//! describe the same chromosomes. Which end of the locus the list of
//! genes begins with decides nothing: the search runs from the end gene
//! whose name comes first, and the stretches are handed back in the
//! order of the list. Nor do the donors decide anything but by what
//! they carry: the search takes them in the order of what they carry,
//! whatever order they are given in, so that every sum is added up in
//! the same order under any names.

use rayon::prelude::*;

use super::model::{Effort, Gene, Run, State};

/// What decides the haplotypes and the stretches.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// The chance that an allele a donor carries is not seen.
    pub missed: f64,
    /// A haplotype on at least this many chromosomes is common.
    pub min_chromosomes: usize,
    /// How far every fit is carried.
    pub effort: Effort,
}

impl Settings {
    /// These limits, with every fit carried as far as the command
    /// carries it.
    pub fn new(missed: f64, min_chromosomes: usize) -> Self {
        Settings {
            missed,
            min_chromosomes,
            effort: Effort::USUAL,
        }
    }
}

/// A run is not made longer once describing it takes this many times
/// what describing its genes one by one takes: it is no stretch, and no
/// longer run from the same gene will be.
const NOT_WORTH_IT: f64 = 1.5;

/// The bits it takes to describe the chromosomes of the cohort over a
/// run of genes: every haplotype that a chromosome carries, spelled out
/// gene by gene with how common it is, and for every chromosome which
/// haplotype it carries.
fn description(run: &Run, genes: &[&Gene]) -> f64 {
    let all: f64 = 2.0 * run.pairs.len() as f64;
    // To spell a haplotype out: one of the states of every gene.
    let spelled: f64 = genes
        .iter()
        .map(|gene| ((gene.alleles.len() + 1) as f64).log2())
        .sum();
    let mut haplotypes = 0.0;
    let mut naming = 0.0;
    for &chromosomes in &run.chromosomes {
        // A haplotype is listed once. One that is only a part of a
        // chromosome's guess counts for that part: where nothing can be
        // told, every chromosome ends up listed by itself.
        haplotypes += chromosomes.min(1.0);
        if chromosomes > 0.0 {
            naming -= chromosomes * (chromosomes / all).log2();
        }
    }
    // The list: every haplotype spelled out, and how common each is, to
    // the precision that this many chromosomes can tell.
    let listed = haplotypes * spelled + (haplotypes - 1.0).max(0.0) / 2.0 * all.log2();
    listed + naming
}

/// A run of neighbouring genes with its haplotypes.
#[derive(Debug)]
pub struct Stretch {
    /// The first and the last gene, as places in the locus.
    pub first: usize,
    pub last: usize,
    pub run: Run,
    /// The share of the chromosomes its common haplotypes account for.
    pub accounted: f64,
}

/// The end of a run that it is built from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    First,
    Last,
}

/// The genes from `first` to `last` in the order in which a run of them
/// is built from this end.
fn order(first: usize, last: usize, from: End) -> Vec<usize> {
    match from {
        End::First => (first..=last).collect(),
        End::Last => (first..=last).rev().collect(),
    }
}

/// What it takes to describe every run that begins with the first gene
/// of `order` and takes in the next of them one by one, as long as it is
/// worth looking at.
fn descriptions_along(
    order: &[usize],
    genes: &[&Gene],
    alone: &[Run],
    settings: &Settings,
) -> Vec<f64> {
    let mut run = alone[order[0]].clone();
    let mut taken = vec![genes[order[0]]];
    let mut one_by_one = description(&run, &taken);
    let mut costs = vec![one_by_one];
    for &next in &order[1..] {
        run = run.with(genes[next], &alone[next], settings.missed, &settings.effort);
        taken.push(genes[next]);
        one_by_one += description(&alone[next], &[genes[next]]);
        let cost = description(&run, &taken);
        costs.push(cost);
        if cost > NOT_WORTH_IT * one_by_one {
            break;
        }
    }
    costs
}

/// The run of the genes of `order`, built in that order. Its haplotypes
/// name their states in that order.
fn built(order: &[usize], genes: &[&Gene], alone: &[Run], settings: &Settings) -> Run {
    let mut run = alone[order[0]].clone();
    for &next in &order[1..] {
        run = run.with(genes[next], &alone[next], settings.missed, &settings.effort);
    }
    run
}

/// What the runs of a locus take, built from either end.
struct Costs {
    /// `from_first[i][k]`: the run of `k + 1` genes that begins with
    /// gene `i`, built from that gene.
    from_first: Vec<Vec<f64>>,
    /// `from_last[j][k]`: the run of `k + 1` genes that ends with gene
    /// `j`, built from that gene.
    from_last: Vec<Vec<f64>>,
}

impl Costs {
    fn of(genes: &[&Gene], alone: &[Run], settings: &Settings) -> Self {
        let from = |end: End| -> Vec<Vec<f64>> {
            (0..genes.len())
                .into_par_iter()
                .map(|at| {
                    let order = match end {
                        End::First => order(at, genes.len() - 1, end),
                        End::Last => order(0, at, end),
                    };
                    descriptions_along(&order, genes, alone, settings)
                })
                .collect()
        };
        Costs {
            from_first: from(End::First),
            from_last: from(End::Last),
        }
    }

    /// What the run from gene `first` to gene `last` takes, and the end
    /// from which it takes that: the end with the shorter description.
    /// Nothing when the run was looked at from neither end.
    fn least(&self, first: usize, last: usize) -> Option<(f64, End)> {
        let size = last - first;
        let from_first = self.from_first[first].get(size).copied();
        let from_last = self.from_last[last].get(size).copied();
        match (from_first, from_last) {
            (Some(a), Some(b)) if b < a => Some((b, End::Last)),
            (Some(a), _) => Some((a, End::First)),
            (None, Some(b)) => Some((b, End::Last)),
            (None, None) => None,
        }
    }
}

/// The first genes of the stretches: the cuts with which the whole
/// takes the least to describe. `cost(first, last)` is what the run from
/// gene `first` to gene `last` takes, or nothing for a run that was not
/// looked at.
fn cuts(genes: usize, cost: impl Fn(usize, usize) -> Option<f64>) -> Vec<usize> {
    // The least cost of the first `j` genes, and where their last stretch begins.
    let mut least = vec![f64::INFINITY; genes + 1];
    let mut begins = vec![0; genes + 1];
    least[0] = 0.0;
    for end in 1..=genes {
        for first in 0..end {
            let Some(cost) = cost(first, end - 1) else {
                continue;
            };
            let cost = least[first] + cost;
            // Of two ways that take the same, the one with the longer
            // last stretch.
            if cost < least[end] - 1e-9 {
                least[end] = cost;
                begins[end] = first;
            }
        }
    }
    let mut firsts = Vec::new();
    let mut end = genes;
    while end > 0 {
        firsts.push(begins[end]);
        end = begins[end];
    }
    firsts.reverse();
    firsts
}

/// The stretches of genes that stand in the order the search runs in.
fn stretches_along(genes: &[&Gene], settings: &Settings) -> Vec<Stretch> {
    let alone: Vec<Run> = genes
        .par_iter()
        .map(|gene| Run::of_gene(gene, settings.missed, &settings.effort))
        .collect();
    let costs = Costs::of(genes, &alone, settings);
    let firsts = cuts(genes.len(), |first, last| {
        costs.least(first, last).map(|(cost, _)| cost)
    });
    let ends = firsts.iter().skip(1).copied().chain([genes.len()]);
    let bounds: Vec<(usize, usize)> = firsts.iter().copied().zip(ends).collect();
    bounds
        .into_par_iter()
        .map(|(first, end)| {
            let last = end - 1;
            // A stretch is a run that was looked at, from one end at least.
            let from = costs
                .least(first, last)
                .map_or(End::First, |(_, from)| from);
            let run = built(&order(first, last, from), genes, &alone, settings);
            // The states of a haplotype stand in the order of the genes.
            let run = match from {
                End::First => run,
                End::Last => run.turned(),
            };
            let accounted = run.accounted(settings.min_chromosomes);
            Stretch {
                first,
                last,
                run,
                accounted,
            }
        })
        .collect()
}

/// The places of the donors when they stand in the order of what they
/// carry at these genes: donor `at` of the cohort is the `places[at]`-th
/// of them. Donors who carry the same stand in the order they are given
/// in, which decides nothing: what is worked out for one of them is
/// worked out for the other.
fn places_by_what_is_carried(genes: &[&Gene]) -> Vec<usize> {
    let donors = genes.first().map_or(0, |gene| gene.seen.len());
    let carried = |donor: usize| genes.iter().map(move |gene| gene.seen[donor].as_slice());
    let mut order: Vec<usize> = (0..donors).collect();
    order.sort_by(|&x, &y| carried(x).cmp(carried(y)));
    let mut places = vec![0; donors];
    for (place, &donor) in order.iter().enumerate() {
        places[donor] = place;
    }
    places
}

/// The gene with its donors moved to these places.
fn with_donors_at(gene: &Gene, places: &[usize]) -> Gene {
    let mut seen: Vec<Vec<State>> = vec![Vec::new(); gene.seen.len()];
    for (donor, &place) in places.iter().enumerate() {
        seen[place].clone_from(&gene.seen[donor]);
    }
    Gene {
        name: gene.name.clone(),
        alleles: gene.alleles.clone(),
        seen,
    }
}

/// The stretches of a locus whose genes are given in their order, from
/// either end of the locus. Every gene says what the same donors carry,
/// in the same order.
pub fn stretches(genes: &[Gene], settings: &Settings) -> Vec<Stretch> {
    let Some((first, last)) = genes.first().zip(genes.last()) else {
        return Vec::new();
    };
    // The search runs from the end gene whose name comes first, so that
    // the end the list begins with decides nothing, not even between
    // two ways to cut that take the same.
    let turned = last.name < first.name;
    let along: Vec<&Gene> = match turned {
        true => genes.iter().rev().collect(),
        false => genes.iter().collect(),
    };
    // And with the donors in the order of what they carry, so that their
    // names and the order of the rows they come from decide nothing.
    let places = places_by_what_is_carried(&along);
    let in_order: Vec<Gene> = along
        .iter()
        .map(|gene| with_donors_at(gene, &places))
        .collect();
    let mut given_at = vec![0; places.len()];
    for (donor, &place) in places.iter().enumerate() {
        given_at[place] = donor;
    }
    let mut found = stretches_along(&in_order.iter().collect::<Vec<_>>(), settings);
    for stretch in &mut found {
        stretch.run = std::mem::take(&mut stretch.run).with_donors_at(&given_at);
    }
    if turned {
        found.reverse();
        for stretch in &mut found {
            (stretch.first, stretch.last) = (
                genes.len() - 1 - stretch.last,
                genes.len() - 1 - stretch.first,
            );
            stretch.run = std::mem::take(&mut stretch.run).from_the_other_end();
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::analyze::haplotypes::limits;

    /// The cuts for runs that take what a table says: `costs[i][k]` for
    /// the run of `k + 1` genes from gene `i`.
    fn cuts_of(costs: &[Vec<f64>]) -> Vec<usize> {
        cuts(costs.len(), |first, last| {
            costs[first].get(last - first).copied()
        })
    }

    #[test]
    fn the_cuts_are_those_with_which_the_whole_takes_least() {
        // Four genes. The first two and the last two take little as
        // pairs; any run across the middle takes much.
        let costs = vec![
            vec![10.0, 12.0, 40.0, 60.0],
            vec![10.0, 30.0, 50.0],
            vec![10.0, 12.0],
            vec![10.0],
        ];
        assert_eq!(cuts_of(&costs), [0, 2]);
        // When the whole takes least in one piece, it is one stretch.
        let one = vec![vec![10.0, 12.0, 14.0], vec![10.0, 12.0], vec![10.0]];
        assert_eq!(cuts_of(&one), [0]);
        // When joining never pays, every gene stands alone.
        let apart = vec![vec![10.0, 25.0, 40.0], vec![10.0, 25.0], vec![10.0]];
        assert_eq!(cuts_of(&apart), [0, 1, 2]);
        // Runs that were not looked at cannot be stretches.
        let short = vec![vec![10.0, 30.0], vec![10.0, 12.0], vec![10.0]];
        assert_eq!(cuts_of(&short), [0, 1]);
        assert_eq!(cuts_of(&[vec![3.0]]), [0]);
    }

    #[test]
    fn a_run_takes_the_shorter_of_its_two_descriptions() {
        // Three genes. Built from its first gene, the run of all three
        // was given up after two genes; built from its last, it takes 20.
        let costs = Costs {
            from_first: vec![vec![10.0, 31.0], vec![10.0, 12.0], vec![10.0]],
            from_last: vec![vec![10.0], vec![10.0, 14.0], vec![10.0, 13.0, 20.0]],
        };
        assert_eq!(costs.least(0, 2), Some((20.0, End::Last)));
        // Looked at from both ends: the end with the shorter description.
        assert_eq!(costs.least(0, 1), Some((14.0, End::Last)));
        assert_eq!(costs.least(1, 2), Some((12.0, End::First)));
        // One gene is the same from either end.
        assert_eq!(costs.least(1, 1), Some((10.0, End::First)));
        // The whole in one piece takes least: 20, against 10 + 12.
        let firsts = cuts(3, |first, last| {
            costs.least(first, last).map(|(cost, _)| cost)
        });
        assert_eq!(firsts, [0]);
        // A run that neither end looked at is none.
        let neither = Costs {
            from_first: vec![vec![10.0, 31.0], vec![10.0, 12.0], vec![10.0]],
            from_last: vec![vec![10.0], vec![10.0, 14.0], vec![10.0, 13.0]],
        };
        assert_eq!(neither.least(0, 2), None);
        assert_eq!(order(2, 5, End::First), [2, 3, 4, 5]);
        assert_eq!(order(2, 5, End::Last), [5, 4, 3, 2]);
    }

    #[test]
    fn genes_that_go_together_are_one_stretch_and_a_free_gene_is_another() {
        // Sixty donors. A and B come in two versions that go together; C
        // has two alleles of its own that have nothing to do with them.
        let mut a: Vec<Vec<State>> = Vec::new();
        let mut c: Vec<Vec<State>> = Vec::new();
        for donor in 0..60 {
            a.push(match donor % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            });
            c.push(match (donor / 4) % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            });
        }
        let gene = |name: &str, seen: &Vec<Vec<State>>| Gene {
            name: name.to_string(),
            alleles: vec![format!("{name}*01"), format!("{name}*02")],
            seen: seen.clone(),
        };
        let genes = [gene("A", &a), gene("B", &a), gene("C", &c)];
        let settings = Settings::new(0.02, 6);
        let found = stretches(&genes, &settings);
        assert_eq!(
            found
                .iter()
                .map(|stretch| (stretch.first, stretch.last))
                .collect::<Vec<_>>(),
            [(0, 1), (2, 2)]
        );
        assert!(found[0].accounted > 0.95);
        assert!(stretches(&[], &settings).is_empty());
    }

    /// A made-up cohort. Its chromosomes are mosaics of five ancestral
    /// ones that break before the genes of `breaks` more often than
    /// elsewhere; a chromosome lacks a gene now and then, and an allele
    /// of a donor is not seen now and then.
    fn cohort(genes: usize, donors: usize, breaks: &[usize], seed: u64) -> Vec<Gene> {
        // The same numbers on every machine.
        let mut state = seed;
        let mut below = move |limit: usize| -> usize {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) % limit as u64) as usize
        };
        let ancestors: Vec<Vec<State>> = (0..5)
            .map(|_| {
                (0..genes)
                    .map(|_| match below(25) {
                        0 => 0,
                        1..=12 => 1,
                        13..=20 => 2,
                        _ => 3,
                    })
                    .collect()
            })
            .collect();
        let chromosome = |below: &mut dyn FnMut(usize) -> usize| -> Vec<State> {
            let mut states = ancestors[below(5)].clone();
            if below(2) == 0 {
                let at = match below(5) {
                    0 => 1 + below(genes - 1),
                    _ => breaks[below(breaks.len())],
                };
                states[at..].clone_from_slice(&ancestors[below(5)][at..]);
            }
            states
        };
        let mut seen = vec![Vec::new(); genes];
        for _ in 0..donors {
            let pair = [chromosome(&mut below), chromosome(&mut below)];
            for (gene, seen) in seen.iter_mut().enumerate() {
                let mut shown: Vec<State> = pair
                    .iter()
                    .map(|states| states[gene])
                    .filter(|&state| state != 0 && below(30) != 0)
                    .collect();
                shown.sort_unstable();
                shown.dedup();
                seen.push(shown);
            }
        }
        seen.into_iter()
            .enumerate()
            .map(|(at, seen)| {
                let name = format!("G{:02}", at + 1);
                Gene {
                    alleles: (1..=3).map(|k| format!("{name}*0{k}")).collect(),
                    name,
                    seen,
                }
            })
            .collect()
    }

    #[test]
    fn the_end_of_the_locus_the_list_begins_with_decides_nothing() {
        let settings = Settings::new(0.03, 4);
        for seed in [1, 2, 3] {
            let genes = cohort(12, 48, &[4, 8], seed);
            let turned: Vec<Gene> = genes.iter().rev().cloned().collect();
            let (found, other) = (stretches(&genes, &settings), stretches(&turned, &settings));
            assert_eq!(found.len(), other.len(), "seed {seed}");
            // The same stretches, counted from the other end, with the
            // same haplotypes on the same chromosomes to the last digit.
            for (stretch, mirrored) in found.iter().zip(other.iter().rev()) {
                assert_eq!(
                    (stretch.first, stretch.last),
                    (11 - mirrored.last, 11 - mirrored.first),
                    "seed {seed}"
                );
                let mirrored = mirrored.run.clone().from_the_other_end();
                assert_eq!(stretch.run.haplotypes, mirrored.haplotypes, "seed {seed}");
                assert_eq!(stretch.run.chromosomes, mirrored.chromosomes);
                assert_eq!(stretch.run.likely, mirrored.likely);
            }
        }
    }

    /// What the tables of a locus show: every stretch, with its
    /// haplotypes as they are written (chromosomes to one decimal, shares
    /// to four) and the most likely pair of every donor with its written
    /// probability.
    type Shown = (
        usize,
        usize,
        bool,
        Vec<(Vec<State>, u64, u64)>,
        Vec<Option<(Vec<State>, Vec<State>, u64)>>,
    );

    fn shown(found: &[Stretch]) -> Vec<Shown> {
        found
            .iter()
            .map(|stretch| {
                let run = &stretch.run;
                let haplotypes = (0..run.haplotypes.len())
                    .map(|at| {
                        (
                            run.haplotypes[at].clone(),
                            limits::chromosomes(run.chromosomes[at]).value().to_bits(),
                            crate::frame::round_digits(run.share(at), 4).to_bits(),
                        )
                    })
                    .filter(|(_, chromosomes, _)| f64::from_bits(*chromosomes) > 0.0)
                    .collect();
                let pairs = run
                    .best_pairs()
                    .into_iter()
                    .map(|best| {
                        best.map(|(pair, likely)| {
                            (
                                run.haplotypes[pair.a as usize].clone(),
                                run.haplotypes[pair.b as usize].clone(),
                                likely.value().to_bits(),
                            )
                        })
                    })
                    .collect();
                (stretch.first, stretch.last, run.settled, haplotypes, pairs)
            })
            .collect()
    }

    #[test]
    fn a_fit_carried_further_shows_the_same() {
        // Every limit of the fit ten times stricter or more changes
        // nothing that the tables show.
        let usual = Settings::new(0.03, 4);
        let further = Settings {
            effort: usual.effort.stricter(),
            ..usual
        };
        for seed in [1, 2, 3] {
            let genes = cohort(8, 32, &[4], seed);
            let shown_usual = shown(&stretches(&genes, &usual));
            assert!(shown_usual.iter().all(|stretch| stretch.2), "seed {seed}");
            assert_eq!(
                shown_usual,
                shown(&stretches(&genes, &further)),
                "seed {seed}"
            );
        }
    }

    #[test]
    fn the_names_and_the_order_of_the_donors_decide_nothing() {
        // The donors given in another order (as under other names):
        // every number comes out the same, to the last digit, and the
        // donors keep their own pairs.
        let settings = Settings::new(0.03, 4);
        for seed in [1, 2, 3] {
            let genes = cohort(10, 40, &[5], seed);
            let donors = genes[0].seen.len();
            // Donor `at` goes to place `places[at]`.
            let places: Vec<usize> = (0..donors).map(|at| (at * 7 + 3) % donors).collect();
            let moved: Vec<Gene> = genes
                .iter()
                .map(|gene| with_donors_at(gene, &places))
                .collect();
            let (found, other) = (stretches(&genes, &settings), stretches(&moved, &settings));
            assert_eq!(found.len(), other.len(), "seed {seed}");
            for (stretch, other) in found.iter().zip(&other) {
                assert_eq!((stretch.first, stretch.last), (other.first, other.last));
                assert_eq!(stretch.run.haplotypes, other.run.haplotypes, "seed {seed}");
                assert_eq!(
                    stretch.run.chromosomes, other.run.chromosomes,
                    "seed {seed}"
                );
                for (at, &place) in places.iter().enumerate() {
                    assert_eq!(stretch.run.pairs[at], other.run.pairs[place]);
                    assert_eq!(stretch.run.likely[at], other.run.likely[place]);
                }
            }
        }
    }

    #[test]
    fn a_stretch_is_described_no_longer_than_from_either_of_its_ends() {
        let settings = Settings::new(0.03, 4);
        let mut ends_that_differ = 0;
        for seed in [1, 2, 3] {
            let genes = cohort(12, 48, &[4, 8], seed);
            let along: Vec<&Gene> = genes.iter().collect();
            let alone: Vec<Run> = along
                .iter()
                .map(|gene| Run::of_gene(gene, settings.missed, &settings.effort))
                .collect();
            for stretch in stretches(&genes, &settings) {
                let of = &along[stretch.first..=stretch.last];
                let taken = description(&stretch.run, of);
                let from = |end: End| {
                    let order = order(stretch.first, stretch.last, end);
                    let run = built(&order, &along, &alone, &settings);
                    let genes: Vec<&Gene> = order.iter().map(|&at| along[at]).collect();
                    description(&run, &genes)
                };
                let (first, last) = (from(End::First), from(End::Last));
                assert!(
                    taken <= first.min(last) + 1e-9,
                    "seed {seed}: {taken} {first} {last}"
                );
                if (first - last).abs() > 1e-3 {
                    ends_that_differ += 1;
                }
            }
        }
        // The cohorts are such that the end matters in some stretch:
        // without that, nothing would be tried here.
        assert!(ends_that_differ > 0);
    }
}
