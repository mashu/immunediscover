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
//! reached the fewest reads any sequence of its donor is reported with,
//! and the rate is the one under which the copies of the table are most
//! likely (maximum likelihood for a count cut off from below).
//!
//! Three wrong bases can stand at a place, so the share of the bases
//! that a copy has wrong, `m`, follows from `(m / 3) / (1 - m) = r`.

use super::chimera::Reported;

/// Fewer copies with one error than this do not give a rate.
pub const MIN_COPIES: usize = 30;

/// A sequence of a donor that differs at one base from a sequence with
/// more reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Copy {
    /// Reads of the sequence it is a copy of.
    pub of: f64,
    /// Its own reads.
    pub reads: u64,
    /// The fewest reads a sequence of its donor is reported with.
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

/// The copies with one error among the sequences of a donor: every
/// sequence that differs at one base from a sequence with more reads,
/// beside the one of those with most reads. A sequence with more than
/// `max_share` of the reads of that sequence is no copy with an error:
/// it has too many reads (two alleles of a gene can differ at one base).
pub fn copies_in(donor: &[Reported<'_>], max_share: f64) -> Vec<Copy> {
    let Some(at_least) = donor.iter().map(|one| one.reads).min() else {
        return Vec::new();
    };
    let mut copies = Vec::new();
    for own in donor {
        let of = donor
            .iter()
            .filter(|other| other.reads > own.reads)
            .filter(|other| one_base_apart(own.sequence, other.sequence))
            .map(|other| other.reads)
            .max();
        let Some(of) = of else { continue };
        if own.reads < 1 || own.reads as f64 > max_share * of as f64 {
            continue;
        }
        copies.push(Copy {
            of: of as f64,
            reads: own.reads as u64,
            at_least: at_least.max(1) as u64,
        });
    }
    copies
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
/// the limit of its donor. Without the parts that do not depend on the
/// rate.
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

/// The error rate of a plate, from the sequences of its donors. `Err`
/// with the number of copies found when they are fewer than
/// [`MIN_COPIES`].
pub fn error_rate<'a>(
    donors: impl Iterator<Item = &'a [Reported<'a>]>,
    max_share: f64,
) -> std::result::Result<ErrorRate, usize> {
    let mut copies = Vec::new();
    let mut with_copies = 0;
    for donor in donors {
        let found = copies_in(donor, max_share);
        if !found.is_empty() {
            with_copies += 1;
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
        donors: with_copies,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reported<'a>(name: &'a str, sequence: &'a str, reads: i64) -> Reported<'a> {
        Reported {
            name,
            sequence: sequence.as_bytes(),
            reads,
        }
    }

    #[test]
    fn a_copy_differs_at_one_base_from_a_sequence_with_more_reads() {
        let donor = [
            reported("A*01", "ACGTACGTAC", 1000),
            reported("A*01_S1", "ACGTACGTAA", 6),
            // Two bases apart from the allele, one from the copy above,
            // which has fewer reads: a copy of nothing.
            reported("A*01_S2", "ACGTACGTTA", 9),
            // One base apart, but with half the reads: an allele.
            reported("A*02", "TCGTACGTAC", 500),
            // Another length.
            reported("B*01", "ACGTACGTA", 5),
        ];
        assert_eq!(
            copies_in(&donor, 0.25),
            vec![Copy {
                of: 1000.0,
                reads: 6,
                at_least: 5
            }]
        );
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
    fn too_few_copies_give_no_rate() {
        let donor = [
            reported("A*01", "ACGTACGTAC", 1000),
            reported("A*01_S1", "ACGTACGTAA", 6),
        ];
        assert_eq!(error_rate([&donor[..]].into_iter(), 0.25), Err(1));
    }
}
