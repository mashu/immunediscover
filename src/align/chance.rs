//! How many differences a match may have before chance can explain it.
//!
//! A short sequence is found somewhere in the reads of a plate without
//! having anything to do with them: an allele of eleven bases lies, with
//! up to two differences, in most reads of four hundred. A match is
//! evidence only as long as chance does not produce it, and that depends
//! on the length of what is matched and on the number of differences
//! that are let pass.
//!
//! The measure is the probability that one given place of a random
//! sequence (the four bases equally likely) can be turned into a given
//! sequence of `length` bases with at most `differences` changed, missing
//! or added bases. It is bounded from above by counting every way of
//! placing the differences:
//!
//! ```text
//! sum over s + d + i <= differences of
//!     C(length, s) * C(length - s, d) * C(length + i, i)
//!         * (1/4)^(length - s - d) * (3/4)^s
//! ```
//!
//! with `s` changed, `d` missing and `i` added bases. The sum counts some
//! placements several times, so the true probability is smaller: the
//! limits that follow from it are on the safe side.
//!
//! Changed and missing bases can be counted together. With `k` bases
//! that are one or the other, `C(length, s) * C(length - s, d)` is
//! `C(length, k) * C(k, s)`, and `C(k, s) * 3^s * 4^d` summed over
//! `s + d = k` is `7^k`. That leaves
//!
//! ```text
//! (1/4)^length * sum over k + i <= differences of
//!     C(length, k) * 7^k * C(length + i, i)
//! ```
//!
//! and that is what is computed.
//!
//! A plate holds some hundred thousand to a million places that differ
//! from one another (every base of every sequence that was copied, on
//! both strands); the reads repeat them. With [`CHANCE`] at one in a
//! thousand million, a match within the limit is found by chance in fewer
//! than one of a thousand such plates.

/// The largest probability, per place of a random sequence, at which a
/// match still counts as evidence.
pub const CHANCE: f64 = 1e-9;

/// Natural logarithms of the factorials `0!` to `most!`.
fn ln_factorials(most: usize) -> Vec<f64> {
    let mut table = Vec::with_capacity(most + 1);
    let mut sum = 0.0f64;
    table.push(sum);
    for n in 1..=most {
        sum += (n as f64).ln();
        table.push(sum);
    }
    table
}

/// Upper bound of the probability that the placements with exactly
/// `total` differences turn one place of a random sequence into a
/// sequence of `length` bases. `ln_factorial` reaches to `length + total`.
fn chance_of_exactly(length: usize, total: usize, ln_factorial: &[f64]) -> f64 {
    let ln_choose = |n: usize, k: usize| ln_factorial[n] - ln_factorial[k] - ln_factorial[n - k];
    let (quarter, seven) = (0.25f64.ln(), 7.0f64.ln());
    // `picked` bases are changed or missing, the rest of the differences
    // are added bases.
    (0..=total.min(length))
        .map(|picked| {
            let added = total - picked;
            let ln_ways = ln_choose(length, picked) + ln_choose(length + added, added);
            (ln_ways + picked as f64 * seven + length as f64 * quarter).exp()
        })
        .sum()
}

/// Upper bound of the probability that one place of a random sequence
/// lies within `differences` of a given sequence of `length` bases.
pub fn chance_of(length: usize, differences: usize) -> f64 {
    let ln_factorial = ln_factorials(length + differences);
    (0..=differences)
        .map(|total| chance_of_exactly(length, total, &ln_factorial))
        .sum::<f64>()
        .min(1.0)
}

/// The largest number of differences with which a sequence of `length`
/// bases is not found by chance ([`CHANCE`]). `None` if chance finds even
/// the unchanged sequence: it is too short to be looked for by itself.
///
/// The sums of [`chance_of`] for 0, 1, 2 ... differences are worked out
/// one from the other, so that the limit of a long sequence costs no
/// more than it has differences. Without the factor `(1/4)^length` the
/// sum up to `t` differences is the coefficient of `x^t` in
/// `(1 + 7x)^length / (1 - x)^(length + 2)`: the first factor counts the
/// changed and missing bases, `1 / (1 - x)^(length + 1)` the added ones,
/// and one more `1 / (1 - x)` adds the terms up. The coefficients of such
/// a product follow from the two before them:
///
/// ```text
/// (t + 1) c(t + 1) = (8 length + 2 - 6 t) c(t) + (7 t + 7) c(t - 1)
/// ```
///
/// with `c(0) = 1`. Up to `t = length` every term is positive, so nothing
/// is lost to rounding; the coefficients are kept as logarithms.
pub fn chance_limit(length: usize) -> Option<usize> {
    let bases = length as f64;
    // Logarithm of the sum that is still chance, without `(1/4)^length`.
    let most = CHANCE.ln() + bases * 4.0f64.ln();
    // Logarithms of the coefficient for `total` differences and of the
    // one before it.
    let mut current = 0.0f64;
    let mut before = f64::NEG_INFINITY;
    let mut limit = None;
    // More differences than bases turn anything into anything.
    for total in 0..=length {
        if current > most {
            break;
        }
        limit = Some(total);
        let t = total as f64;
        let next = current
            + ((8.0 * bases + 2.0 - 6.0 * t) + (7.0 * t + 7.0) * (before - current).exp()).ln()
            - (t + 1.0).ln();
        before = current;
        current = next;
    }
    limit
}

/// Whether a match of `length` bases with `differences` is more than
/// chance gives ([`chance_limit`]). For one question; a search that asks
/// of many lengths keeps them in [`ChanceLimits`] or [`SharedLimits`].
pub fn is_evidence(length: usize, differences: usize) -> bool {
    chance_limit(length).is_some_and(|limit| differences <= limit)
}

/// [`chance_limit`] for many sequences: every length is worked out once.
#[derive(Debug, Default)]
pub struct ChanceLimits {
    known: std::collections::HashMap<usize, Option<usize>>,
}

impl ChanceLimits {
    pub fn of(&mut self, length: usize) -> Option<usize> {
        *self
            .known
            .entry(length)
            .or_insert_with(|| chance_limit(length))
    }
}

/// [`chance_limit`] for every length up to a longest one, for a search
/// on several threads: every length is worked out once, when it is first
/// asked for, whatever the length.
#[derive(Debug)]
pub struct SharedLimits {
    known: Vec<std::sync::OnceLock<Option<usize>>>,
}

impl SharedLimits {
    /// Limits for the lengths `0..=longest`.
    pub fn up_to(longest: usize) -> Self {
        SharedLimits {
            known: (0..=longest).map(|_| std::sync::OnceLock::new()).collect(),
        }
    }

    /// The limit of `length` bases.
    pub fn of(&self, length: usize) -> Option<usize> {
        match self.known.get(length) {
            Some(known) => *known.get_or_init(|| chance_limit(length)),
            None => chance_limit(length),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_unchanged_sequence_has_the_chance_of_its_bases() {
        assert!((chance_of(1, 0) - 0.25).abs() < 1e-12);
        assert!((chance_of(16, 0) - 0.25f64.powi(16)).abs() < 1e-20);
        // One difference in four bases: the four unchanged, or one of
        // them changed (4 * (1/4)^3 * 3/4), missing (4 * (1/4)^3), or
        // one base added at one of five places (5 * (1/4)^4).
        let expected = 1.0 / 256.0 + 4.0 * 0.75 / 64.0 + 4.0 / 64.0 + 5.0 / 256.0;
        assert!((chance_of(4, 1) - expected).abs() < 1e-12);
    }

    /// The sum as it is defined: over changed, missing and added bases.
    fn by_definition(length: usize, differences: usize) -> f64 {
        let choose = |n: usize, k: usize| -> f64 {
            (1..=k).map(|j| (n - k + j) as f64 / j as f64).product()
        };
        let mut sum = 0.0;
        for changed in 0..=differences.min(length) {
            for missing in 0..=(differences - changed).min(length - changed) {
                for added in 0..=differences - changed - missing {
                    sum += choose(length, changed)
                        * choose(length - changed, missing)
                        * choose(length + added, added)
                        * 0.25f64.powi((length - changed - missing) as i32)
                        * 0.75f64.powi(changed as i32);
                }
            }
        }
        sum.min(1.0)
    }

    #[test]
    fn the_sum_is_the_one_of_the_definition() {
        for length in [1, 2, 5, 11, 16, 23, 37, 48, 63] {
            for differences in 0..=length.min(12) {
                let (found, expected) = (
                    chance_of(length, differences),
                    by_definition(length, differences),
                );
                assert!(
                    (found - expected).abs() <= 1e-9 * expected,
                    "{length} bases, {differences} differences: {found} and {expected}"
                );
            }
        }
    }

    #[test]
    fn more_differences_and_fewer_bases_make_chance_more_likely() {
        for length in [16, 31, 60, 296] {
            for differences in 0..6 {
                assert!(chance_of(length, differences) < chance_of(length, differences + 1));
                assert!(chance_of(length + 1, differences) < chance_of(length, differences));
            }
        }
        // Never more than certain.
        assert_eq!(chance_of(3, 3), 1.0);
        assert_eq!(chance_of(2, 1), 1.0);
    }

    /// The limit as it is defined: the most differences at which the sum
    /// of [`chance_of`] stays within [`CHANCE`].
    fn limit_by_the_sum(length: usize) -> Option<usize> {
        if chance_of(length, 0) > CHANCE {
            return None;
        }
        // The sum grows with the differences: the last number of them
        // at which it is within the limit lies between these two.
        let (mut within, mut beyond) = (0, length + 1);
        while within + 1 < beyond {
            let middle = (within + beyond) / 2;
            if chance_of(length, middle) <= CHANCE {
                within = middle;
            } else {
                beyond = middle;
            }
        }
        Some(within)
    }

    #[test]
    fn the_limit_is_the_one_of_the_sum() {
        // Every length an allele with its flanks has, and some long ones.
        for length in (0..=420).chain([1000, 4095, 4096, 4097, 5000]) {
            assert_eq!(
                chance_limit(length),
                limit_by_the_sum(length),
                "{length} bases"
            );
        }
    }

    #[test]
    fn a_remembered_limit_is_the_limit_whatever_the_length() {
        let shared = SharedLimits::up_to(5000);
        let mut limits = ChanceLimits::default();
        for length in [
            0, 1, 14, 15, 18, 19, 22, 40, 100, 337, 4095, 4096, 5000, 6000,
        ] {
            let expected = limit_by_the_sum(length);
            // Asked twice: the same.
            for _ in 0..2 {
                assert_eq!(shared.of(length), expected, "{length} bases");
                assert_eq!(limits.of(length), expected, "{length} bases");
            }
        }
    }

    #[test]
    fn the_limit_of_a_long_sequence_takes_no_longer_than_that_of_a_short_one() {
        // A sequence of a million bases: the limit is there at once, and
        // it is about a third of the bases, as for shorter sequences.
        let started = std::time::Instant::now();
        let limit = chance_limit(1_000_000).unwrap();
        assert!(started.elapsed() < std::time::Duration::from_secs(2));
        // A longer sequence may differ in a larger share of its bases:
        // more than 296 bases may (96), less than half.
        let share = limit as f64 / 1_000_000.0;
        assert!(share > 96.0 / 296.0 && share < 0.5, "{limit}");
    }

    #[test]
    fn a_longer_sequence_may_differ_at_least_as_much() {
        let mut before = None;
        for length in 0..400 {
            let limit = chance_limit(length);
            assert!(limit >= before, "{length} bases");
            before = limit;
        }
    }

    #[test]
    fn short_sequences_may_differ_little_or_are_not_looked_for() {
        // The D alleles of man are between 11 and 37 bases long.
        assert_eq!(chance_limit(0), None);
        assert_eq!(chance_limit(11), None);
        assert_eq!(chance_limit(14), None);
        assert_eq!(chance_limit(16), Some(0));
        assert_eq!(chance_limit(18), Some(0));
        assert_eq!(chance_limit(19), Some(1));
        assert_eq!(chance_limit(21), Some(1));
        // From 22 bases on a read with one difference is no chance and
        // one more would be: such a read counts when flanks are learned.
        assert_eq!(chance_limit(22), Some(2));
        assert_eq!(chance_limit(23), Some(2));
        assert_eq!(chance_limit(28), Some(3));
        assert_eq!(chance_limit(31), Some(4));
        assert_eq!(chance_limit(37), Some(6));
        // J alleles, and a V allele.
        assert_eq!(chance_limit(48), Some(10));
        assert_eq!(chance_limit(63), Some(15));
        assert_eq!(chance_limit(296), Some(96));
    }

    #[test]
    fn a_long_sequence_may_differ_in_about_a_third_of_its_bases() {
        // The identity the search asks for by default (0.7) is within
        // what chance allows once allele and flanks have ninety bases.
        for length in [96, 117, 336] {
            let limit = chance_limit(length).unwrap();
            let share = limit as f64 / length as f64;
            assert!((0.27..0.34).contains(&share), "{length}: {limit}");
        }
    }
}
