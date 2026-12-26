//! The error rate of a plate, measured on the sequences it reports.
//!
//! When DNA is copied and read, a base comes out wrong now and then. A
//! sequence with many reads therefore has copies beside it that differ
//! from it at one base. How many reads such a copy has, beside the
//! sequence it is a copy of, says how often one particular wrong base is
//! made: with a rate `r`, a sequence with `n` reads has `n * r` reads of
//! each of its one-base copies, give or take chance.
//!
//! A table of reported sequences holds only the copies that reached the
//! limits of reporting, which are the ones chance made large. Taking
//! their reads as they are would put the rate far too high. So the
//! reads of a copy are read as a Poisson count that is known to have
//! reached the fewest reads with which the table would hold it, and the
//! rate is the one under which the copies of the table are most likely
//! (maximum likelihood for a count cut off from below).
//!
//! A table is made with two kinds of limit: a least number of reads, and
//! a least share of the reads of the most abundant sequence of the gene
//! in the well. Under the second, a copy of a sequence with many reads
//! needs many reads itself. The limits are read from the table
//! ([`Limit`]): no row lies below them, so its smallest count and its
//! smallest share are the limits, or lie just above them. A copy is
//! used only when its reads pass every limit by themselves. Such a copy
//! is in the table whatever else holds, so that nothing but its own
//! count decided whether it is there, which is what the reading as a
//! count cut off from below takes for granted.
//!
//! A chimera of two sequences that are nearly alike differs from one of
//! them at one base as well, and has far more reads than an error at that
//! base would have. So a sequence that could be two others of its well
//! joined is not measured on, whichever of the two it is. Its bases
//! decide that and not its reads, so that leaving it out moves the rate
//! neither up nor down; and the two others are sequences that are no
//! copies themselves. Of two alleles with a copy each that has the same
//! wrong base, the copy of the one could be the other allele's copy
//! joined to the allele it is a copy of: left out for that, the copies
//! with few reads would be missing, and the rate too high.
//!
//! Three wrong bases can stand at a place, so the share of the bases
//! that a copy has wrong, `m`, follows from `(m / 3) / (1 - m) = r`.

use std::collections::BTreeSet;

use super::join::starts_and_ends_like;

/// Fewer copies with one error than this do not give a rate.
pub const MIN_COPIES: usize = 30;

/// The reads of a row at one level of counting: those of the sequence
/// (`count`, with `ratio`), or those with the same flanks (`full_count`,
/// with `full_ratio`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Level {
    pub reads: i64,
    /// The reads of the most abundant sequence of its gene in its well,
    /// which its share is taken of; `None` where the table does not say.
    pub top: Option<f64>,
}

impl Level {
    /// From a count and the share the table gives with it.
    pub fn from_share(reads: i64, share: Option<f64>) -> Level {
        let top = share
            .filter(|share| share.is_finite() && *share > 0.0)
            .map(|share| (reads as f64 / share).round().max(reads as f64));
        Level { reads, top }
    }
}

/// The limits of reporting at one level, as a table shows them: the
/// fewest reads any of its rows has, and the smallest share of the most
/// abundant sequence of its gene in its well.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limit {
    pub reads: i64,
    pub share: f64,
}

/// A share times a count that is a whole number but for the last digits
/// of the arithmetic is that whole number.
const ROUNDING: f64 = 1e-6;

impl Limit {
    /// Read off the rows of a table; `None` for a table without rows that
    /// have reads.
    pub fn of(rows: impl Iterator<Item = Level>) -> Option<Limit> {
        let mut limit: Option<Limit> = None;
        for row in rows.filter(|row| row.reads > 0) {
            let share = row.top.map_or(1.0, |top| row.reads as f64 / top);
            limit = Some(match limit {
                Some(held) => Limit {
                    reads: held.reads.min(row.reads),
                    share: held.share.min(share),
                },
                None => Limit {
                    reads: row.reads,
                    share,
                },
            });
        }
        limit
    }

    /// The fewest reads with which a sequence passes both limits, beside
    /// a most abundant sequence with `top` reads.
    pub fn reads_needed(&self, top: f64) -> i64 {
        self.reads.max((self.share * top - ROUNDING).ceil() as i64)
    }
}

/// A sequence of a well, as the measurement takes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Counted<'a> {
    pub sequence: &'a [u8],
    pub reads: i64,
    /// The fewest reads with which the table is certain to hold it;
    /// `None` where the table does not say.
    pub at_least: Option<i64>,
}

/// A sequence of a well that differs at one base from a sequence with
/// more reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Copy {
    /// Reads of the sequence it is a copy of.
    pub of: f64,
    /// Its own reads.
    pub reads: u64,
    /// The fewest reads with which the table is certain to hold it.
    pub at_least: u64,
}

/// The error rate measured on a plate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ErrorRate {
    /// The share of the bases that a copy has wrong.
    pub per_base: f64,
    /// The copies with one error it was measured on, and their donors.
    pub copies: usize,
    pub donors: usize,
}

/// Whether two sequences of one length differ at exactly one base.
fn one_base_apart(a: &[u8], b: &[u8]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut apart = 0;
    for (x, y) in a.iter().zip(b) {
        if x != y {
            apart += 1;
            if apart > 1 {
                return false;
            }
        }
    }
    apart == 1
}

/// What a sequence is held to be a copy with one error of, and what is
/// held to be a chimera.
#[derive(Debug, Clone, Copy)]
pub struct CopySettings {
    /// The largest share of the reads of a sequence that a copy of it
    /// has. One with more has too many reads for an error: two alleles of
    /// a gene can differ at one base.
    pub max_share: f64,
    /// The fewest bases in which the two sequences of a join are alike.
    pub min_overlap: usize,
}

/// The reads of the sequence that `own` is a copy of with one error: of
/// the sequences with more reads that differ from it at one base, the
/// one with most.
fn copied_from(well: &[Counted<'_>], own: &Counted<'_>, max_share: f64) -> Option<i64> {
    (well.iter())
        .filter(|other| other.reads > own.reads)
        .filter(|other| one_base_apart(own.sequence, other.sequence))
        .map(|other| other.reads)
        .max()
        .filter(|&of| own.reads as f64 <= max_share * of as f64)
}

/// The copies with one error among the sequences of a well. One with
/// fewer reads than the table is certain to hold it with is left out: it
/// is there because of something else than its own reads. So is one that
/// could be two sequences of the well joined that are no copies: it may
/// be a chimera and no error.
pub fn copies_in(well: &[Counted<'_>], settings: CopySettings) -> Vec<Copy> {
    let of: Vec<Option<i64>> = (well.iter())
        .map(|own| copied_from(well, own, settings.max_share))
        .collect();
    let no_copies: Vec<&[u8]> = (well.iter().zip(&of))
        .filter(|(_, of)| of.is_none())
        .map(|(sequence, _)| sequence.sequence)
        .collect();
    (well.iter().zip(of))
        .filter_map(|(own, of)| {
            let at_least = own.at_least?.max(1);
            let copy = Copy {
                of: of? as f64,
                reads: own.reads as u64,
                at_least: at_least as u64,
            };
            let counts = own.reads >= at_least
                && !starts_and_ends_like(own.sequence, &no_copies, settings.min_overlap);
            counts.then_some(copy)
        })
        .collect()
}

/// The logarithm of the probability that a Poisson count with this mean
/// is `at_least` or more.
fn ln_reaches(at_least: u64, mean: f64) -> f64 {
    let ln_term = |k: u64| k as f64 * mean.ln() - mean - libm::lgamma(k as f64 + 1.0);
    if at_least == 0 {
        return 0.0;
    }
    if at_least as f64 <= mean {
        // Most counts reach it: one minus the few that do not.
        let below: f64 = (0..at_least).map(|k| ln_term(k).exp()).sum();
        return (1.0 - below).max(f64::MIN_POSITIVE).ln();
    }
    // Few counts reach it: the terms from `at_least` on, each smaller
    // than the one before, summed beside the first.
    let (mut term, mut total, mut k) = (1.0f64, 1.0f64, at_least);
    while term > total * 1e-17 {
        k += 1;
        term *= mean / k as f64;
        total += term;
    }
    ln_term(at_least) + total.ln()
}

/// How likely the copies are when one particular wrong base is made at
/// the rate `exp(ln_rate)`: every count Poisson, known to have reached
/// its limit. Without the parts that do not depend on the rate.
fn ln_likelihood(copies: &[Copy], ln_rate: f64) -> f64 {
    copies
        .iter()
        .map(|copy| {
            let mean = copy.of * ln_rate.exp();
            copy.reads as f64 * mean.ln() - mean - ln_reaches(copy.at_least, mean)
        })
        .sum()
}

/// The rate at which one particular wrong base is made, per read of a
/// sequence: the one under which `copies` are most likely.
pub fn rate_of_one_wrong_base(copies: &[Copy]) -> f64 {
    // The likelihood has one peak over the logarithm of the rate (a
    // Poisson count cut off from below is an exponential family), so the
    // peak is found by narrowing in on it from both sides.
    let (mut low, mut high) = (1e-9f64.ln(), 1.0f64.ln());
    for _ in 0..120 {
        let (a, b) = (low + (high - low) / 3.0, high - (high - low) / 3.0);
        if ln_likelihood(copies, a) < ln_likelihood(copies, b) {
            low = a;
        } else {
            high = b;
        }
    }
    ((low + high) / 2.0).exp()
}

/// The error rate of a plate, from the sequences of its wells, each
/// with the number of its donor. `Err` with the number of copies found
/// when they are fewer than [`MIN_COPIES`].
pub fn error_rate<'a>(
    wells: impl Iterator<Item = (usize, &'a [Counted<'a>])>,
    settings: CopySettings,
) -> std::result::Result<ErrorRate, usize> {
    let mut copies = Vec::new();
    let mut with_copies = BTreeSet::new();
    for (donor, well) in wells {
        let found = copies_in(well, settings);
        if !found.is_empty() {
            with_copies.insert(donor);
        }
        copies.extend(found);
    }
    if copies.len() < MIN_COPIES {
        return Err(copies.len());
    }
    let rate = rate_of_one_wrong_base(&copies);
    Ok(ErrorRate {
        per_base: 3.0 * rate / (1.0 + 3.0 * rate),
        copies: copies.len(),
        donors: with_copies.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const USUAL: CopySettings = CopySettings {
        max_share: 0.25,
        min_overlap: 10,
    };

    fn counted(sequence: &str, reads: i64, at_least: i64) -> Counted<'_> {
        Counted {
            sequence: sequence.as_bytes(),
            reads,
            at_least: Some(at_least),
        }
    }

    #[test]
    fn a_copy_differs_at_one_base_from_a_sequence_with_more_reads() {
        let well = [
            counted("ACGTACGTAC", 1000, 5),
            counted("ACGTACGTAA", 6, 5),
            // Two bases apart from the allele, one from the copy above,
            // which has fewer reads: a copy of nothing.
            counted("ACGTACGTTA", 9, 5),
            // One base apart, but with half the reads: an allele.
            counted("TCGTACGTAC", 500, 5),
            // Another length.
            counted("ACGTACGTA", 5, 5),
        ];
        assert_eq!(
            copies_in(&well, USUAL),
            vec![Copy {
                of: 1000.0,
                reads: 6,
                at_least: 5
            }]
        );
    }

    #[test]
    fn what_could_be_two_others_joined_is_no_copy() {
        let settings = CopySettings {
            min_overlap: 4,
            ..USUAL
        };
        // The last could be the start of the first, joined to the end of
        // the second.
        let first = counted("ACGTACGTACGGTTCA", 1000, 5);
        let second = counted("TCGAACGTACGGTTCC", 800, 5);
        let last = counted("ACGTACGTACGGTTCC", 60, 5);
        assert_eq!(copies_in(&[first, last], settings).len(), 1);
        assert_eq!(copies_in(&[first, second, last], settings), []);
        // How many reads it has does not matter.
        let few = Counted { reads: 5, ..last };
        assert_eq!(copies_in(&[first, second, few], settings), []);
    }

    #[test]
    fn the_same_error_in_the_copies_of_two_alleles_is_measured_twice() {
        // Two alleles that differ at their first base, each with a copy
        // that has the same wrong base at the end. The copy with fewer
        // reads could be the other copy joined to its own allele; before,
        // it was left out for that, and with it the smaller counts.
        let well = [
            counted("ACGTACGTACGGTTCA", 1000, 5),
            counted("TCGTACGTACGGTTCA", 900, 5),
            counted("ACGTACGTACGGTTCC", 12, 5),
            counted("TCGTACGTACGGTTCC", 6, 5),
        ];
        let settings = CopySettings {
            min_overlap: 4,
            ..USUAL
        };
        let reads: Vec<u64> = (copies_in(&well, settings).iter())
            .map(|copy| copy.reads)
            .collect();
        assert_eq!(reads, [12, 6]);
    }

    #[test]
    fn a_copy_below_its_limit_is_left_out() {
        // The table would hold the copy for certain only from ten reads
        // on: with six it is there for another reason than its reads.
        let well = [
            counted("ACGTACGTAC", 1000, 5),
            counted("ACGTACGTAA", 6, 10),
            counted("ACGTACGTAG", 12, 10),
        ];
        assert_eq!(
            copies_in(&well, USUAL),
            vec![Copy {
                of: 1000.0,
                reads: 12,
                at_least: 10
            }]
        );
        // Where the table does not say what a sequence needed, it is no
        // copy to measure on, but still a sequence others are copies of.
        let unknown = [
            Counted {
                at_least: None,
                ..counted("ACGTACGTAC", 1000, 0)
            },
            Counted {
                at_least: None,
                ..counted("ACGTACGTAA", 6, 0)
            },
            counted("ACGTACGTAG", 7, 5),
        ];
        assert_eq!(copies_in(&unknown, USUAL).len(), 1);
    }

    #[test]
    fn the_limits_are_the_smallest_count_and_the_smallest_share_of_the_table() {
        let level = |reads, top: f64| Level {
            reads,
            top: Some(top),
        };
        let limit = Limit::of(
            [
                level(1000, 1000.0),
                level(5, 400.0),
                level(30, 3000.0),
                // A row without reads is none.
                level(0, 100.0),
                // One of which the table does not say the share.
                Level {
                    reads: 7,
                    top: None,
                },
            ]
            .into_iter(),
        )
        .unwrap();
        assert_eq!(limit.reads, 5);
        assert!((limit.share - 0.01).abs() < 1e-12);
        // Beside few reads the count decides, beside many the share.
        assert_eq!(limit.reads_needed(400.0), 5);
        assert_eq!(limit.reads_needed(3000.0), 30);
        assert_eq!(limit.reads_needed(3001.0), 31);
        assert_eq!(Limit::of(std::iter::empty()), None);
        // The share a table gives says how many reads it was taken of.
        assert_eq!(Level::from_share(30, Some(0.01)).top, Some(3000.0));
        assert_eq!(Level::from_share(30, Some(0.0)).top, None);
        assert_eq!(Level::from_share(30, None).top, None);
    }

    #[test]
    fn the_chance_of_reaching_a_count() {
        // Poisson with mean 2: 0.1353, 0.2707, 0.2707 for 0, 1 and 2.
        assert!((ln_reaches(3, 2.0).exp() - 0.3233).abs() < 1e-4);
        assert!((ln_reaches(1, 2.0).exp() - 0.8647).abs() < 1e-4);
        assert_eq!(ln_reaches(0, 2.0), 0.0);
        // Far out, where the probability itself is too small to write.
        let far = ln_reaches(50, 1e-6);
        assert!((far - (50.0 * 1e-6f64.ln() - libm::lgamma(51.0))).abs() < 1e-3);
        // Both ways of summing meet.
        assert!((ln_reaches(5, 5.0) - ln_reaches(5, 4.999_999)).abs() < 1e-5);
    }

    /// Poisson counts made up by rule, the same in every run.
    fn poisson(mean: f64, state: &mut u64) -> u64 {
        let mut uniform = || {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        let (limit, mut product, mut count) = ((-mean).exp(), uniform(), 0);
        while product > limit {
            product *= uniform();
            count += 1;
        }
        count
    }

    #[test]
    fn the_rate_is_found_again_from_the_copies_that_were_reported() {
        // Sequences with 300 to 3000 reads, each with 900 possible
        // copies at a rate of 0.002 per read; only copies with at least
        // five reads are reported.
        let rate = 0.002;
        let mut state = 7u64;
        let mut copies = Vec::new();
        let mut all = 0;
        for donor in 0..40 {
            let of = 300.0 + 70.0 * donor as f64;
            for _ in 0..900 {
                let reads = poisson(of * rate, &mut state);
                all += 1;
                if reads >= 5 {
                    copies.push(Copy {
                        of,
                        reads,
                        at_least: 5,
                    });
                }
            }
        }
        // Most copies are not reported.
        assert!(
            copies.len() > 500 && copies.len() < all / 2,
            "{} of {all}",
            copies.len()
        );
        let found = rate_of_one_wrong_base(&copies);
        assert!((found / rate - 1.0).abs() < 0.1, "{found}");
        // Taken as they are, the reported copies say more than there is.
        let naive: f64 =
            copies.iter().map(|c| c.reads as f64 / c.of).sum::<f64>() / copies.len() as f64;
        assert!(naive > 1.3 * rate, "{naive}");
    }

    #[test]
    fn the_rate_is_found_again_under_a_limit_on_the_share() {
        // The same copies, reported from five reads on and from 0.5 % of
        // the reads of the sequence they are copies of: beside 3000
        // reads a copy needs 15.
        let rate = 0.002;
        let share = 0.005;
        let mut state = 11u64;
        let (mut by_count, mut by_both) = (Vec::new(), Vec::new());
        for well in 0..40 {
            let of = 300.0 + 70.0 * well as f64;
            let needed = ((share * of).ceil() as u64).max(5);
            for _ in 0..900 {
                let reads = poisson(of * rate, &mut state);
                if reads >= needed {
                    by_both.push(Copy {
                        of,
                        reads,
                        at_least: needed,
                    });
                    by_count.push(Copy {
                        of,
                        reads,
                        at_least: 5,
                    });
                }
            }
        }
        assert!(by_both.len() > 300, "{}", by_both.len());
        let found = rate_of_one_wrong_base(&by_both);
        assert!((found / rate - 1.0).abs() < 0.1, "{found}");
        // Read as if only the count had been asked for, the same copies
        // put the rate far too high.
        let too_high = rate_of_one_wrong_base(&by_count);
        assert!(too_high > 1.5 * rate, "{too_high}");
    }

    #[test]
    fn too_few_copies_give_no_rate() {
        let well = [counted("ACGTACGTAC", 1000, 5), counted("ACGTACGTAA", 6, 5)];
        assert_eq!(error_rate([(0, &well[..])].into_iter(), USUAL), Err(1));
    }

    #[test]
    fn the_donors_of_the_copies_are_counted_once() {
        // Thirty copies in each of two wells of one donor and in one well
        // of another.
        let parent = "ACGT".repeat(10);
        let mut well = vec![counted(&parent, 2000, 5)];
        let copies: Vec<String> = (0..30)
            .map(|place| {
                let mut copy = parent.clone().into_bytes();
                copy[place] = if copy[place] == b'A' { b'C' } else { b'A' };
                String::from_utf8(copy).unwrap()
            })
            .collect();
        well.extend(copies.iter().map(|copy| counted(copy, 6, 5)));
        let rate = error_rate(
            [(0, &well[..]), (0, &well[..]), (1, &well[..])].into_iter(),
            USUAL,
        )
        .unwrap();
        assert_eq!((rate.copies, rate.donors), (90, 2));
    }
}
