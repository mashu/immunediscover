//! Who has a thing at all, and who only shows strays of it.
//!
//! A few reads of a gene stand in wells whose donor lacks it: reads that
//! were given to the wrong well, or reads of a like gene with one base
//! read wrong. They are a small part of what a copy gives, but where most
//! donors lack the gene most of the wells with reads of it have only
//! these, and the median over "the donors with reads of the gene" is the
//! level of the strays. What is usual for the donors who have a thing is
//! therefore asked of those who come near the ones with the most of it.

/// Donors that must stand at a level or above it before it says how much
/// of a thing there is where it is. The smallest number in which one odd
/// donor, and a second, do not decide.
const OUTVOTED: usize = 3;

/// Share of the high level below which a donor shows strays of a gene or
/// an allele and does not have it. Chosen: a donor with one copy beside
/// donors with four stands at a quarter, and half of that leaves room for
/// uneven amplification; of the reads of a plate a few in a hundred at
/// most are given to the wrong well.
pub const HAS_NONE: f64 = 0.125;

/// Share of the high level below which a well is all but empty. Chosen:
/// wells differ in their reads far more than donors do in their copies,
/// and a well without a sample gets a few in a hundred of the reads of
/// the others.
pub const EMPTY: f64 = 0.05;

/// The amount from which on a donor has the thing: `share` of the third
/// highest amount. Nought where fewer than three amounts are given: each
/// of them then counts.
pub fn least_held(amounts: impl IntoIterator<Item = f64>, share: f64) -> f64 {
    let mut amounts: Vec<f64> = amounts
        .into_iter()
        .filter(|amount| amount.is_finite())
        .collect();
    amounts.sort_unstable_by(|a, b| b.total_cmp(a));
    amounts
        .get(OUTVOTED - 1)
        .map_or(0.0, |high| share * high.max(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strays_are_told_from_what_a_donor_has() {
        // Three donors have the gene, six show strays of it: a median
        // over all nine would be a stray.
        let amounts = [1200.0, 9.0, 7.0, 640.0, 12.0, 8.0, 1100.0, 10.0, 9.0];
        let least = least_held(amounts, HAS_NONE);
        assert_eq!(least, 80.0);
        assert_eq!(amounts.iter().filter(|a| **a >= least).count(), 3);
        // Two odd donors do not make strays of the others.
        assert_eq!(
            least_held([9000.0, 8000.0, 100.0, 90.0, 110.0], HAS_NONE),
            110.0 / 8.0
        );
    }

    #[test]
    fn with_fewer_than_three_donors_everyone_counts() {
        assert_eq!(least_held([], HAS_NONE), 0.0);
        assert_eq!(least_held([500.0, 3.0], HAS_NONE), 0.0);
        assert_eq!(least_held([500.0, 3.0, f64::NAN], HAS_NONE), 0.0);
    }
}
