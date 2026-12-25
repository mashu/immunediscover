//! Where one stretch of a locus ends and the next begins.
//!
//! Over a few neighbouring genes the chromosomes of a cohort come in a
//! few versions. Over more genes they come in more, because chromosomes
//! are put together anew from one generation to the next, at some places
//! more often than at others. A stretch is a run of genes whose versions
//! are inherited in one piece.
//!
//! The locus is cut so that the cohort takes the fewest bits to
//! describe (the principle of the minimum description length, as it is
//! used to find haplotype blocks). The bits of a run are those of the
//! one measure this command has: minus the logarithm of the probability
//! of what was seen ([`super::pool`], [`super::sample::Found::bits`]).
//! Joining two runs of genes pays when the versions of the one tell
//! something of those of the other: one names a haplotype for every
//! chromosome once, not twice. It does not pay when they have nothing to
//! do with each other: the list would have to hold every combination.
//!
//! A run is built gene by gene ([`mod@super::run`]), and of the pairs of
//! haplotypes a donor can have, those that look unlikely on the way are
//! given up. What comes of a run so depends a little on the end it is
//! built from. Every run is therefore built from both of its ends, and
//! the one with the fewer bits is the one that counts: both describe the
//! same chromosomes. Which end of the locus the list of genes begins
//! with decides nothing: the search runs from the end gene whose name
//! comes first, and the stretches are handed back in the order of the
//! list. Nor do the donors decide anything but by what they carry: the
//! search takes them in the order of what they carry, whatever order
//! they are given in, and donors who carry the same are told the same.

use rayon::prelude::*;

use super::cohort::{Gene, State};
use super::pool::Novelty;
use super::run::{Building, Run};
use super::sample::Effort;
use super::site::Site;

/// What decides the haplotypes and the stretches.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// The chance that an allele a donor carries is not seen.
    pub missed: f64,
    /// A haplotype on at least this many chromosomes is common.
    pub min_chromosomes: usize,
    /// How long the donors are gone through.
    pub effort: Effort,
}

impl Settings {
    /// These limits, with the donors gone through as long as the command
    /// does.
    pub fn new(missed: f64, min_chromosomes: usize) -> Self {
        Settings {
            missed,
            min_chromosomes,
            effort: Effort::USUAL,
        }
    }
}

/// A run is no longer built on once it takes more bits than its genes do
/// when they are cut best, by more than this share of them. Chosen: the
/// bits of a run are known to a few in a thousand. With five times this,
/// simulated cohorts came out alike: 92 in 100 donors that were said to
/// be sure were right with either.
const NOT_WORTH_IT: f64 = 0.01;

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

impl End {
    /// The genes from `first` to `last` in the order in which a run of
    /// them is built from this end.
    fn order(self, first: usize, last: usize) -> Vec<usize> {
        match self {
            End::First => (first..=last).collect(),
            End::Last => (first..=last).rev().collect(),
        }
    }
}

/// The bits of every run of a locus that was looked at, and how the runs
/// are cut best.
struct Bits {
    genes: usize,
    /// The fewest bits of the run from one gene to another in one piece,
    /// and the end it was built from; nothing for a run that was not
    /// looked at.
    joined: Vec<Option<(f64, End)>>,
    /// The fewest bits of the same genes, in one piece or cut.
    least: Vec<f64>,
}

impl Bits {
    /// Of single genes, each with its bits.
    fn of(alone: impl ExactSizeIterator<Item = f64>) -> Self {
        let genes = alone.len();
        let mut bits = Bits {
            genes,
            joined: vec![None; genes * genes],
            least: vec![f64::INFINITY; genes * genes],
        };
        for (gene, alone) in alone.enumerate() {
            bits.set(gene, gene, Some((alone, End::First)));
        }
        bits
    }

    fn at(&self, first: usize, last: usize) -> usize {
        first * self.genes + last
    }

    /// The fewest bits with which the genes from `first` to `last` can be
    /// cut in two or more pieces. All shorter runs have been set.
    fn cut(&self, first: usize, last: usize) -> f64 {
        (first..last)
            .map(|end| self.least[self.at(first, end)] + self.least[self.at(end + 1, last)])
            .fold(f64::INFINITY, f64::min)
    }

    /// What a run takes in one piece, if it was looked at. Says whether
    /// it is worth building on.
    fn set(&mut self, first: usize, last: usize, joined: Option<(f64, End)>) -> bool {
        let at = self.at(first, last);
        let cut = self.cut(first, last);
        let in_one = joined.map_or(f64::INFINITY, |(bits, _)| bits);
        self.joined[at] = joined;
        self.least[at] = cut.min(in_one);
        in_one <= cut * (1.0 + NOT_WORTH_IT) || first == last
    }

    /// The stretches the locus is cut into so that the whole takes the
    /// fewest bits: the first and the last gene of each, and the end it
    /// was built from.
    fn stretches(&self) -> Vec<(usize, usize, End)> {
        // The fewest bits of the genes before each, and where their last
        // stretch begins.
        let mut least = vec![0.0; self.genes + 1];
        let mut begins = vec![(0, End::First); self.genes + 1];
        for end in 1..=self.genes {
            least[end] = f64::INFINITY;
            // Of two ways that take the same, the one with the longer
            // last stretch.
            for first in 0..end {
                if let Some((bits, from)) = self.joined[self.at(first, end - 1)] {
                    if least[first] + bits < least[end] {
                        least[end] = least[first] + bits;
                        begins[end] = (first, from);
                    }
                }
            }
        }
        let mut stretches = Vec::new();
        let mut end = self.genes;
        while end > 0 {
            let (first, from) = begins[end];
            stretches.push((first, end - 1, from));
            end = first;
        }
        stretches.reverse();
        stretches
    }
}

/// The bits of the runs of a locus: of one gene, of two, and so on, each
/// built from both ends, as long as it is worth it.
fn bits_of_runs(sites: &[Site], alone: &[Building<'_>], effort: &Effort) -> Bits {
    let genes = sites.len();
    let mut bits = Bits::of(alone.iter().map(Building::bits));
    // The runs that are worth building on, by the gene they begin with
    // and by the gene they end with.
    let mut from_first: Vec<Option<Building>> = alone.iter().cloned().map(Some).collect();
    let mut from_last = from_first.clone();
    for more in 1..genes {
        let longer: Vec<Option<[Building; 2]>> = (0..genes - more)
            .into_par_iter()
            .map(|first| {
                let last = first + more;
                // A run is looked at when the one with a gene fewer was
                // worth building on, from either of its ends.
                let (ahead, back) = rayon::join(
                    || Some(from_first[first].as_ref()?.with(&sites[last], effort)),
                    || Some(from_last[last].as_ref()?.with(&sites[first], effort)),
                );
                match (ahead, back) {
                    (Some(ahead), Some(back)) => Some([ahead, back]),
                    _ => None,
                }
            })
            .collect();
        if longer.iter().all(Option::is_none) {
            break;
        }
        from_first = vec![None; genes];
        from_last = vec![None; genes];
        for (first, runs) in longer.into_iter().enumerate() {
            let last = first + more;
            let fewest = runs.as_ref().map(|[ahead, back]| {
                if back.bits() < ahead.bits() {
                    (back.bits(), End::Last)
                } else {
                    (ahead.bits(), End::First)
                }
            });
            if bits.set(first, last, fewest) {
                if let Some([ahead, back]) = runs {
                    from_first[first] = Some(ahead);
                    from_last[last] = Some(back);
                }
            }
        }
    }
    bits
}

/// The run of the genes of `order`, built in that order. Its haplotypes
/// name their states in that order.
fn built<'a>(
    order: &[usize],
    sites: &'a [Site],
    alone: &[Building<'a>],
    effort: &Effort,
) -> Building<'a> {
    order[1..]
        .iter()
        .fold(alone[order[0]].clone(), |run, &next| {
            run.with(&sites[next], effort)
        })
}

/// The stretches of genes that stand in the order the search runs in.
fn stretches_along(genes: &[Gene], settings: &Settings) -> Vec<Stretch> {
    let effort = &settings.effort;
    let novelty = Novelty::of(genes[0].seen.len());
    let sites: Vec<Site> = genes
        .par_iter()
        .map(|gene| Site::of(gene, settings.missed))
        .collect();
    let alone: Vec<Building> = sites
        .par_iter()
        .map(|site| Building::of(site, &novelty, effort))
        .collect();
    bits_of_runs(&sites, &alone, effort)
        .stretches()
        .into_par_iter()
        .map(|(first, last, from)| {
            let run = built(&from.order(first, last), &sites, &alone, effort).finished(effort);
            // The states of a haplotype stand in the order of the genes.
            let run = match from {
                End::First => run,
                End::Last => run.turned(),
            };
            Stretch {
                first,
                last,
                accounted: run.accounted(settings.min_chromosomes),
                run,
            }
        })
        .collect()
}

/// The places of the donors when they stand in the order of what they
/// carry at these genes: donor `at` of the cohort is the `places[at]`-th
/// of them. Donors who carry the same stand in the order they are given
/// in, which decides nothing: they are told the same.
fn places_by_what_is_carried(genes: &[&Gene]) -> Vec<usize> {
    let donors = genes.first().map_or(0, |gene| gene.seen.len());
    let carried = |donor: usize| -> Vec<&[State]> {
        genes
            .iter()
            .map(|gene| gene.seen[donor].as_slice())
            .collect()
    };
    let mut order: Vec<usize> = (0..donors).collect();
    order.sort_by_cached_key(|&donor| carried(donor));
    let mut places = vec![0; donors];
    for (place, &donor) in order.iter().enumerate() {
        places[donor] = place;
    }
    places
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
        .map(|gene| gene.with_donors_at(&places))
        .collect();
    let mut given_at = vec![0; places.len()];
    for (donor, &place) in places.iter().enumerate() {
        given_at[place] = donor;
    }
    let mut found = stretches_along(&in_order, settings);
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

    /// The bits of runs that take what a table says: `joined[i][k]` for
    /// the run of `k + 1` genes from gene `i`, as long as it is worth
    /// building on.
    fn bits_of(joined: &[Vec<f64>]) -> Bits {
        let mut bits = Bits::of(joined.iter().map(|runs| runs[0]));
        for more in 1..joined.len() {
            for (first, runs) in joined[..joined.len() - more].iter().enumerate() {
                let run = runs.get(more).map(|&bits| (bits, End::First));
                bits.set(first, first + more, run);
            }
        }
        bits
    }

    /// The first genes of the stretches.
    fn cuts_of(joined: &[Vec<f64>]) -> Vec<usize> {
        let stretches = bits_of(joined).stretches();
        stretches.iter().map(|&(first, _, _)| first).collect()
    }

    #[test]
    fn the_cuts_are_those_with_which_the_whole_takes_least() {
        // Four genes. The first two and the last two take little as
        // pairs; any run across the middle takes much.
        let two_pairs = vec![
            vec![10.0, 12.0, 40.0, 60.0],
            vec![10.0, 30.0, 50.0],
            vec![10.0, 12.0],
            vec![10.0],
        ];
        assert_eq!(cuts_of(&two_pairs), [0, 2]);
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
    fn a_run_is_built_on_as_long_as_it_takes_hardly_more_than_its_genes_cut_best() {
        let mut bits = Bits::of([100.0, 100.0, 100.0].into_iter());
        assert!(bits.set(0, 1, Some((150.0, End::First))));
        // A little more than the two genes by themselves: what the next
        // gene has in common with both may yet make it worth it.
        assert!(bits.set(1, 2, Some((201.0, End::Last))));
        // The three are cut best after the first two: 250 bits.
        assert_eq!(bits.cut(0, 2), 250.0);
        assert!(!bits.set(0, 2, Some((260.0, End::First))));
        assert_eq!(bits.stretches(), [(0, 1, End::First), (2, 2, End::First)]);
        assert_eq!(End::First.order(2, 5), [2, 3, 4, 5]);
        assert_eq!(End::Last.order(2, 5), [5, 4, 3, 2]);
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

    /// For what holds however long the donors are sampled: that two ways
    /// to ask the same give the same, to the last digit.
    fn in_brief() -> Settings {
        Settings {
            effort: Effort {
                lead: 5,
                building: 20,
                finishing: 20,
                most: 40,
            },
            ..Settings::new(0.03, 4)
        }
    }

    #[test]
    fn the_end_of_the_locus_the_list_begins_with_decides_nothing() {
        let settings = in_brief();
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

    #[test]
    fn the_names_and_the_order_of_the_donors_decide_nothing() {
        // The donors given in another order (as under other names):
        // every number comes out the same, to the last digit, and the
        // donors keep their own pairs.
        let settings = in_brief();
        for seed in [1, 2, 3] {
            let mut genes = cohort(10, 40, &[5], seed);
            // Two donors of whom the same was seen: which of them has
            // which name decides nothing either.
            for gene in &mut genes {
                gene.seen[17] = gene.seen[4].clone();
            }
            let donors = genes[0].seen.len();
            // Donor `at` goes to place `places[at]`.
            let places: Vec<usize> = (0..donors).map(|at| (at * 7 + 3) % donors).collect();
            let moved: Vec<Gene> = genes
                .iter()
                .map(|gene| gene.with_donors_at(&places))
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
    fn a_stretch_is_built_from_the_end_that_takes_fewer_bits() {
        let settings = in_brief();
        let genes = cohort(8, 48, &[4], 1);
        let novelty = Novelty::of(48);
        let sites: Vec<Site> = genes.iter().map(|gene| Site::of(gene, 0.03)).collect();
        let effort = &settings.effort;
        let alone: Vec<Building> = sites
            .iter()
            .map(|site| Building::of(site, &novelty, effort))
            .collect();
        let bits = bits_of_runs(&sites, &alone, effort);
        let mut ends_that_differ = 0;
        for first in 0..8 {
            for last in first + 1..8 {
                let Some((fewest, end)) = bits.joined[bits.at(first, last)] else {
                    continue;
                };
                let from = |end: End| built(&end.order(first, last), &sites, &alone, effort).bits();
                let (ahead, back) = (from(End::First), from(End::Last));
                assert_eq!(fewest, ahead.min(back));
                assert_eq!(fewest, from(end));
                ends_that_differ += usize::from(ahead != back);
            }
        }
        // The end matters: without that, nothing would be tried here.
        assert!(ends_that_differ > 0);
    }

    #[test]
    fn a_haplotype_put_together_from_two_others_is_found_in_a_single_donor() {
        // Forty-eight donors with two versions of a chromosome of twelve
        // genes, and up to four with one of them and one that is the
        // first half of the one and the second half of the other. Every
        // allele is seen.
        let settings = Settings::new(0.03, 4);
        for (donors, recombinant) in [
            (1, [1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2]),
            (4, [1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2]),
            (3, [2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1]),
        ] {
            let genes: Vec<Gene> = (0..12)
                .map(|at| {
                    let mut own = vec![1, recombinant[at]];
                    own.dedup();
                    let name = format!("G{:02}", at + 1);
                    Gene {
                        alleles: vec![format!("{name}*01"), format!("{name}*02")],
                        name,
                        seen: [
                            vec![vec![1]; 12],
                            vec![vec![1, 2]; 24],
                            vec![vec![2]; 12],
                            vec![own; donors],
                        ]
                        .concat(),
                    }
                })
                .collect();
            let found = stretches(&genes, &settings);
            assert_eq!(found.len(), 1);
            let run = &found[0].run;
            for donor in 48..48 + donors {
                let (pair, likely) = run.best_pairs()[donor].expect("the donor has pairs");
                let mut states = [pair.a, pair.b].map(|at| run.haplotypes[at as usize].clone());
                states.sort();
                let mut has = [vec![1; 12], recombinant.to_vec()];
                has.sort();
                assert_eq!(states, has, "{donors} donors");
                // That a gene is lacking or an allele was missed right
                // beside it cannot be ruled out from a single donor.
                assert!(likely.value() > 0.8, "{donors} donors: {likely:?}");
            }
        }
    }
}
