//! Which of two explanations fits the alleles with few reads of a well
//! better: that it received reads of one other well, or that it did not.

use super::background::Background;
use super::plate::{Plate, Shows, MIN_READS};

/// The share of the reads of a well that came from the other wells of the
/// plate, from each as many as it has of the reads of all: index hopping,
/// or a plate that was contaminated as a whole. What the true share is
/// nobody knows, so each of these is tried, and the fits are averaged with
/// their weights ([`weight_of_hopped`]).
///
/// Chosen: 0.2 to 6 percent of the reads are found under a wrong index on
/// sequencers with patterned flow cells, traces on others (Costello and
/// others, BMC Genomics 2018, 19:332). So nothing, and from a quarter of a
/// percent to eight percent, each twice the one before. Without this
/// explanation a well with many reads, to which 0.5 percent of its reads
/// hopped, shows the alleles of any other well and would be marked.
const HOPPED: [f64; 7] = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.08];

/// The weight of a share of [`HOPPED`] beside the one before.
///
/// Chosen: small shares are the usual ones, so that each is taken to be a
/// third as likely as the one before. With equal weights a well that
/// received a tenth of its reads from one other is more often taken for one
/// that received them from all.
const RARER: f64 = 1.0 / 3.0;

/// The share of the reads of a well that came from the one other well. As
/// with [`HOPPED`], each is tried; all have the same weight.
///
/// Chosen: from 1 percent, below which a plate as a whole explains as much,
/// to 50 percent, above which the alleles of the other well are the main
/// alleles, each 1.75 times the one before.
const SPILLED: [f64; 8] = [0.01, 0.0175, 0.031, 0.053, 0.094, 0.16, 0.29, 0.5];

/// How likely an allele shows in few reads at most, however many reads of
/// it are expected from another well.
///
/// Chosen: an allele can be missing for reasons this model does not know,
/// and one that is missing must not outweigh all that are there. With 0.9
/// and with 0.99 as many wells are found and no more marked wrongly.
const AT_MOST: f64 = 0.95;

/// The logarithms of the weights of [`HOPPED`], which add up to one.
fn weight_of_hopped() -> [f64; HOPPED.len()] {
    let weights: [f64; HOPPED.len()] = std::array::from_fn(|at| RARER.powi(at as i32));
    let all: f64 = weights.iter().sum();
    weights.map(|weight| (weight / all).ln())
}

/// P(X >= [`MIN_READS`]) for a Poisson count with mean `mean`: the same as
/// [`poisson_upper_tail`](crate::stats::tails::poisson_upper_tail), by the
/// few terms below. It is asked for every pair of wells and every allele.
fn counted(mean: f64) -> f64 {
    let (mut term, mut below) = (1.0, 1.0);
    for reads in 1..MIN_READS {
        term *= mean / reads as f64;
        below += term;
    }
    1.0 - (-mean).exp() * below
}

/// The logarithm of a sum of numbers that are given by their logarithms.
fn ln_sum(logarithms: impl Iterator<Item = f64> + Clone) -> f64 {
    let most = logarithms.clone().fold(f64::NEG_INFINITY, f64::max);
    most + logarithms.map(|ln| (ln - most).exp()).sum::<f64>().ln()
}

/// What a well shows of an allele it tells of ([`Shows::tells`]), and what
/// is known of the allele without the reads of the one other well.
struct Telling {
    allele: usize,
    /// It has few reads in the well; otherwise it is absent.
    few: bool,
    /// How likely it is to have few reads for reasons of its own
    /// ([`Background::in_well`]).
    background: f64,
    /// For every share of [`HOPPED`]: how many reads of it are expected.
    expected: [f64; HOPPED.len()],
}

impl Telling {
    /// The logarithm of how likely the well shows what it shows of the
    /// allele when `expected` reads of it came from other wells.
    fn fit(&self, expected: f64) -> f64 {
        let came = AT_MOST * counted(expected);
        if self.few {
            (self.background + (1.0 - self.background) * came).ln()
        } else {
            ((1.0 - self.background) * (1.0 - came)).ln()
        }
    }
}

/// A well that may have received reads of one other well, with how well
/// what it shows is explained without them.
pub(super) struct Receiver<'a> {
    plate: &'a Plate<'a>,
    well: usize,
    alleles: Vec<Telling>,
    /// For every share of [`HOPPED`]: the logarithm of its weight times how
    /// likely the well shows all it shows.
    without: [f64; HOPPED.len()],
}

/// For every share of [`HOPPED`] and of [`SPILLED`], how much better they
/// explain together what a well shows than the share of [`HOPPED`] does
/// alone, as a logarithm.
type Better = [[f64; SPILLED.len()]; HOPPED.len()];

impl<'a> Receiver<'a> {
    pub(super) fn of(plate: &'a Plate<'a>, background: &Background, well: usize) -> Self {
        let alleles = (0..plate.alleles())
            .filter(|&allele| plate.shows(well, allele).tells())
            .map(|allele| {
                let from_all = plate.share_elsewhere(well, allele) * plate.all_reads(well);
                Telling {
                    allele,
                    few: plate.shows(well, allele) == Shows::Few,
                    background: background.in_well(well, allele),
                    expected: HOPPED.map(|share| share * from_all),
                }
            })
            .collect();
        Receiver::showing(plate, well, alleles)
    }

    fn showing(plate: &'a Plate<'a>, well: usize, alleles: Vec<Telling>) -> Self {
        let mut without = weight_of_hopped();
        for telling in &alleles {
            for (sum, expected) in without.iter_mut().zip(telling.expected) {
                *sum += telling.fit(expected);
            }
        }
        Receiver {
            plate,
            well,
            alleles,
            without,
        }
    }

    /// The reads of the allele that this well would have if all its reads
    /// came from `other`; `None` where it is no main allele of `other`.
    fn brought(&self, other: usize, allele: usize) -> Option<f64> {
        let all = self.plate.all_reads(self.well);
        self.plate
            .carries(other, allele)
            .then(|| self.plate.share(other, allele) * all)
    }

    /// How much better the reads of `other` explain this well; `None` where
    /// they would bring no allele the well tells of.
    fn better(&self, other: usize) -> Option<Better> {
        let mut better: Option<Better> = None;
        for telling in &self.alleles {
            let Some(brought) = self.brought(other, telling.allele) else {
                continue;
            };
            let better = better.get_or_insert([[0.0; SPILLED.len()]; HOPPED.len()]);
            for (row, expected) in better.iter_mut().zip(telling.expected) {
                let without = telling.fit(expected);
                for (sum, share) in row.iter_mut().zip(SPILLED) {
                    *sum += telling.fit(expected + share * brought) - without;
                }
            }
        }
        better
    }

    /// The likelihood ratio, as its log10: how many times likelier the well
    /// shows what it shows when some of its reads came from `other` than
    /// when none did. `None` where the reads of `other` would bring no
    /// allele the well tells of.
    pub(super) fn log10_ratio(&self, other: usize) -> Option<f64> {
        let better = self.better(other)?;
        let with = better
            .iter()
            .zip(self.without)
            .flat_map(|(row, without)| row.iter().map(move |better| without + better));
        let weight = 1.0 / SPILLED.len() as f64;
        let ratio = ln_sum(with) + weight.ln() - ln_sum(self.without.into_iter());
        Some(ratio / std::f64::consts::LN_10)
    }

    /// The same well when it is known that reads of `other` came to it: as
    /// large a share as explains it best. What is left to explain is what
    /// these do not bring.
    pub(super) fn knowing(self, other: usize) -> Self {
        let Some(better) = self.better(other) else {
            return self;
        };
        let fit = |share: usize| {
            let rows = better.iter().zip(self.without);
            ln_sum(rows.map(|(row, without)| without + row[share]))
        };
        let best = (0..SPILLED.len())
            .max_by(|&x, &y| fit(x).total_cmp(&fit(y)).then(y.cmp(&x)))
            .map_or(0.0, |share| SPILLED[share]);
        let knowing = |telling: &Telling| {
            let more = best * self.brought(other, telling.allele).unwrap_or(0.0);
            Telling {
                expected: telling.expected.map(|expected| expected + more),
                ..*telling
            }
        };
        let alleles = self.alleles.iter().map(knowing).collect();
        Receiver::showing(self.plate, self.well, alleles)
    }
}

#[cfg(test)]
mod tests {
    use super::super::plate::Seen;
    use super::*;
    use crate::stats::tails::poisson_upper_tail;

    #[test]
    fn the_short_sum_gives_the_tail_of_the_poisson_distribution() {
        for mean in [0.0, 1e-3, 0.02, 0.5, 2.0, 3.0, 7.5, 40.0, 900.0] {
            let tail = poisson_upper_tail(MIN_READS as u64, mean);
            assert!((counted(mean) - tail).abs() < 1e-13, "{mean}");
        }
    }

    #[test]
    fn the_weights_of_the_shares_from_the_plate_add_up_to_one() {
        let weights = weight_of_hopped().map(f64::exp);
        assert!((weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        for pair in weights.windows(2) {
            assert!((pair[1] / pair[0] - RARER).abs() < 1e-12);
        }
    }

    /// Ten wells with allele 1 of five genes. The first also carries allele
    /// 2 of every gene, with as many reads as it has of allele 1; `few` says
    /// of which of them the second well has few reads.
    fn plate(few: [bool; 5]) -> Vec<Seen> {
        let row = |well: usize, gene: usize, allele: usize, count: i64| Seen {
            well: String::new(),
            donor: format!("D{well}"),
            gene: format!("G{gene}"),
            allele: format!("G{gene}*{allele}"),
            count,
        };
        let mut seen = Vec::new();
        for (gene, few) in few.into_iter().enumerate() {
            for well in 0..10 {
                seen.push(row(well, gene, 1, 100));
            }
            seen.push(row(0, gene, 2, 100));
            if few {
                seen.push(row(1, gene, 2, 10));
            }
        }
        seen
    }

    #[test]
    fn the_ratio_is_that_of_the_two_explanations_written_out() {
        let few = [true, true, false, true, true];
        let seen = plate(few);
        let plate = Plate::of(&seen);
        let receiver = Receiver::of(&plate, &Background::of(&plate), 1);
        // Eight other wells tell of every allele 2, none with few reads.
        let background = 0.5 / 9.0;
        let reads = 540.0;
        let share = 0.1;
        // The other nine wells have 5000 reads, 100 of each allele 2.
        let on_plate = 100.0 / 5000.0;
        let likely = |hopped: f64, spilled: f64| -> f64 {
            let expected = reads * (hopped * on_plate + spilled * share);
            let came = AT_MOST * poisson_upper_tail(3, expected);
            let shown = background + (1.0 - background) * came;
            few.map(|few| if few { shown } else { 1.0 - shown })
                .iter()
                .product()
        };
        let mean_over_hopped = |of: &dyn Fn(f64) -> f64| -> f64 {
            let weight = |at: usize| RARER.powi(at as i32);
            let all: f64 = (0..HOPPED.len()).map(weight).sum();
            let sum: f64 = (0..HOPPED.len())
                .map(|at| weight(at) * of(HOPPED[at]))
                .sum();
            sum / all
        };
        let with = mean_over_hopped(&|hopped| {
            let sum: f64 = SPILLED.iter().map(|&share| likely(hopped, share)).sum();
            sum / SPILLED.len() as f64
        });
        let without = mean_over_hopped(&|hopped| likely(hopped, 0.0));
        let ratio = receiver.log10_ratio(0).unwrap();
        assert!((ratio - (with / without).log10()).abs() < 1e-9, "{ratio}");
        // The reads of the third well bring nothing the second lacks.
        assert_eq!(receiver.log10_ratio(2), None);
    }

    #[test]
    fn an_allele_that_is_missing_speaks_against_a_well_only_where_it_could_show() {
        let ratio = |seen: &[Seen]| -> f64 {
            let plate = Plate::of(seen);
            let receiver = Receiver::of(&plate, &Background::of(&plate), 1);
            receiver.log10_ratio(0).unwrap()
        };
        let mut seen = plate([true, true, true, true, false]);
        let missing = ratio(&seen);
        // The second well has no reads of the last gene at all.
        seen.retain(|row| (row.donor.as_str(), row.gene.as_str()) != ("D1", "G4"));
        let not_told = ratio(&seen);
        assert!(not_told > missing + 0.2, "{not_told} {missing}");
    }

    /// The limit rests on this ([`LIMIT`](super::super::LIMIT)).
    #[test]
    fn without_reads_of_another_well_the_mean_of_the_ratio_is_one() {
        let seen = plate([true, false, true, false, true]);
        let plate = Plate::of(&seen);
        let made = Receiver::of(&plate, &Background::of(&plate), 1);
        let mut mean = 0.0;
        // Every way in which the five alleles can have few reads or none.
        for shown in 0..1u32 << made.alleles.len() {
            let alleles = made.alleles.iter().enumerate().map(|(at, of)| Telling {
                few: shown >> at & 1 == 1,
                ..*of
            });
            let receiver = Receiver::showing(&plate, 1, alleles.collect());
            let likely = ln_sum(receiver.without.into_iter()).exp();
            mean += likely * 10f64.powf(receiver.log10_ratio(0).unwrap());
        }
        assert!((mean - 1.0).abs() < 1e-9, "{mean}");
    }

    #[test]
    fn what_one_well_is_known_to_have_brought_speaks_for_no_other() {
        let seen = plate([true; 5]);
        let plate = Plate::of(&seen);
        let receiver = Receiver::of(&plate, &Background::of(&plate), 1);
        assert!(receiver.log10_ratio(0).unwrap() > 3.0);
        let knowing = receiver.knowing(0);
        assert!(knowing.log10_ratio(0).unwrap() < 0.1);
    }
}
