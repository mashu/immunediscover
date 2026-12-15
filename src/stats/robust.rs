//! Robust summaries: quantiles, medians, spread, rank statistics.

use super::descriptive::median;

/// The `q` quantile (0..=1) as an observed value (`NaN` when empty).
pub fn quantile(values: &[f64], q: f64) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let rank = (q * sorted.len() as f64).ceil() as usize;
    sorted[rank.clamp(1, sorted.len()) - 1]
}

/// Median absolute deviation, scaled to estimate a normal standard deviation.
pub fn mad(values: &[f64]) -> f64 {
    let centre = median(values);
    let deviations: Vec<f64> = values.iter().map(|v| (v - centre).abs()).collect();
    1.4826 * median(&deviations)
}

/// The highest value that at least half of the values reach (`NaN` when
/// empty): the middle value, and the upper of the two middle values of an
/// even count.
pub fn upper_median(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted[sorted.len() / 2]
}

/// The highest value that more than half of the values reach (`NaN` when
/// empty): the middle value, and the lower of the two middle values of an
/// even count.
pub fn lower_median(values: &[f64]) -> f64 {
    quantile(values, 0.5)
}

/// Relative difference below which two values are the same value: the
/// last digits of a double hold the rounding of the arithmetic that made
/// it, and nine digits are beyond what any count divided by a fitted
/// expectation means.
const SAME_TO: f64 = 1e-9;

/// The rank of every value among the values, from 1; equal values share
/// the mean of their ranks. Values that agree to nine digits are equal:
/// two donors with the same reads at the same depth have the same value
/// but for the rounding of the arithmetic, and that must not put one of
/// them before the other.
pub fn ranks(values: &[f64]) -> Vec<f64> {
    let same = |a: f64, b: f64| a == b || (a - b).abs() <= SAME_TO * a.abs().max(b.abs());
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
    let mut ranks = vec![0.0; values.len()];
    let mut first = 0;
    while first < order.len() {
        let mut last = first;
        while last + 1 < order.len() && same(values[order[last + 1]], values[order[first]]) {
            last += 1;
        }
        let shared = (first + last) as f64 / 2.0 + 1.0;
        for &i in &order[first..=last] {
            ranks[i] = shared;
        }
        first = last + 1;
    }
    ranks
}

/// Area under the ROC curve: the probability that a positive scores above a
/// negative, ties counting half (`NaN` if either group is empty).
pub fn auc(positive: &[f64], negative: &[f64]) -> f64 {
    if positive.is_empty() || negative.is_empty() {
        return f64::NAN;
    }
    let all: Vec<f64> = positive.iter().chain(negative).copied().collect();
    let rank_sum: f64 = ranks(&all)[..positive.len()].iter().sum();
    let (np, nn) = (positive.len() as f64, negative.len() as f64);
    (rank_sum - np * (np + 1.0) / 2.0) / (np * nn)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantile_and_mad() {
        let v = [5.0, 1.0, 3.0, 2.0, 4.0];
        assert_eq!(quantile(&v, 0.5), 3.0);
        assert_eq!(quantile(&v, 0.05), 1.0);
        assert_eq!(quantile(&v, 1.0), 5.0);
        assert!((mad(&v) - 1.4826).abs() < 1e-12);
        assert!(quantile(&[], 0.5).is_nan());
    }

    #[test]
    fn the_two_medians_differ_only_for_an_even_count() {
        // Five values: three of them reach 3, and so do "more than half".
        let odd = [5.0, 1.0, 3.0, 2.0, 4.0];
        assert_eq!((lower_median(&odd), upper_median(&odd)), (3.0, 3.0));
        // Four values: two reach 3 (at least half), three reach 2 (more
        // than half).
        let even = [4.0, 1.0, 3.0, 2.0];
        assert_eq!((lower_median(&even), upper_median(&even)), (2.0, 3.0));
        // Half of the values are 0: "more than half" reach only 0.
        let half = [0.0, 0.6, 0.0, 0.6, 0.6, 0.0, 0.0, 0.6];
        assert_eq!((lower_median(&half), upper_median(&half)), (0.0, 0.6));
        assert_eq!(lower_median(&[7.0]), 7.0);
        assert_eq!(upper_median(&[7.0]), 7.0);
        assert!(lower_median(&[]).is_nan() && upper_median(&[]).is_nan());
    }

    #[test]
    fn equal_values_share_the_mean_of_their_ranks() {
        assert_eq!(ranks(&[30.0, 10.0, 20.0]), [3.0, 1.0, 2.0]);
        // The two 10s hold ranks 1 and 2, the three 20s ranks 3, 4 and 5.
        assert_eq!(
            ranks(&[20.0, 10.0, 20.0, 10.0, 20.0, 40.0]),
            [4.0, 1.5, 4.0, 1.5, 4.0, 6.0]
        );
        assert!(ranks(&[]).is_empty());
        // Equal but for the rounding of the arithmetic.
        let third = 0.1 + 0.2;
        assert_ne!(third, 0.3);
        assert_eq!(ranks(&[third, 0.0, 0.3, 0.0]), [3.5, 1.5, 3.5, 1.5]);
        // Apart in the eighth digit: two values.
        assert_eq!(ranks(&[1.000_000_01, 1.0]), [2.0, 1.0]);
    }

    #[test]
    fn auc_counts_ties_as_half() {
        assert_eq!(auc(&[3.0, 4.0], &[1.0, 2.0]), 1.0);
        assert_eq!(auc(&[1.0, 2.0], &[3.0, 4.0]), 0.0);
        assert_eq!(auc(&[1.0], &[1.0]), 0.5);
        assert_eq!(auc(&[2.0, 1.0], &[1.0]), 0.75);
        assert!(auc(&[], &[1.0]).is_nan());
    }
}
