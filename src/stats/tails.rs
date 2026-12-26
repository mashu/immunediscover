//! Tail probabilities, accurate far into the tails.

use std::f64::consts::{LN_10, PI};

/// log10 of the standard normal lower tail Φ(z).
pub fn log10_normal_cdf(z: f64) -> f64 {
    if z < -6.0 {
        // Asymptotic expansion of the Mills ratio.
        let w = 1.0 / (z * z);
        let series = (-w + 3.0 * w * w - 15.0 * w * w * w).ln_1p();
        return (-z * z / 2.0 - (-z).ln() - 0.5 * (2.0 * PI).ln() + series) / LN_10;
    }
    (0.5 * libm::erfc(-z / std::f64::consts::SQRT_2)).log10()
}

/// Terms of a sum are added until they fall below this share of the sum.
const NEGLIGIBLE: f64 = 1e-16;

/// The sum of a series of positive terms that fall from the first one on:
/// `first`, then every term times `ratio(i)` for `i = 1, 2, ...`, for as
/// long as `ratio` gives one and the terms still matter.
fn falling_sum(first: f64, ratio: impl Fn(u64) -> Option<f64>) -> f64 {
    let (mut term, mut total, mut i) = (first, first, 1);
    while let Some(factor) = ratio(i) {
        term *= factor;
        total += term;
        if term <= NEGLIGIBLE * total {
            break;
        }
        i += 1;
    }
    total
}

/// P(X >= k) for a Poisson count with mean `mean`.
pub fn poisson_upper_tail(k: u64, mean: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if mean <= 0.0 {
        return 0.0;
    }
    let ln_term = |i: u64| i as f64 * mean.ln() - mean - libm::lgamma(i as f64 + 1.0);
    if k as f64 > mean {
        // Above the mean the terms fall from the first one on.
        let first = ln_term(k).exp();
        return falling_sum(first, |i| Some(mean / (k + i) as f64)).min(1.0);
    }
    // At or below the mean the terms below `k` fall going downwards.
    let first = ln_term(k - 1).exp();
    let below = falling_sum(first, |i| (i < k).then(|| (k - i) as f64 / mean));
    (1.0 - below).clamp(0.0, 1.0)
}

/// Standard normal deviates over which a log-normal mean is integrated:
/// beyond eight the normal density is below 5e-15, past any probability
/// a caller reads.
const DEVIATES: f64 = 8.0;
/// Steps of the integration per standard deviate.
const STEPS_PER_DEVIATE: f64 = 40.0;

/// P(X >= k) for a count that is Poisson around a mean that itself
/// varies log-normally, `mean x e^(spread Z)` with `Z` standard normal:
/// the sum over the means, each by its normal weight (the trapezoid rule
/// over `Z` from -8 to 8).
pub fn poisson_lognormal_upper_tail(k: u64, mean: f64, spread: f64) -> f64 {
    if spread <= 0.0 {
        return poisson_upper_tail(k, mean);
    }
    let steps = (2.0 * DEVIATES * STEPS_PER_DEVIATE) as usize;
    let width = 2.0 * DEVIATES / steps as f64;
    let density = |z: f64| (-z * z / 2.0).exp() / (2.0 * PI).sqrt();
    let total: f64 = (0..=steps)
        .map(|i| {
            let z = -DEVIATES + i as f64 * width;
            let edge = if i == 0 || i == steps { 0.5 } else { 1.0 };
            edge * density(z) * poisson_upper_tail(k, mean * (spread * z).exp())
        })
        .sum();
    (total * width).clamp(0.0, 1.0)
}

/// P(X <= k) for the number of heads among `n` tosses of a fair coin.
pub fn fair_coin_lower_tail(k: u64, n: u64) -> f64 {
    binomial_lower_tail(k, n, 0.5)
}

/// P(X <= k) for the number of successes among `n` trials that each
/// succeed with the chance `p`, which lies between nought and one.
pub fn binomial_lower_tail(k: u64, n: u64, p: f64) -> f64 {
    if k >= n {
        return 1.0;
    }
    if (k as f64) >= p * n as f64 {
        // P(X <= k) = 1 - P(failures <= n - k - 1), and the terms of a
        // tail that begins below the mean fall going downwards.
        return (1.0 - binomial_lower_tail(n - k - 1, n, 1.0 - p)).clamp(0.0, 1.0);
    }
    let (kf, nf) = (k as f64, n as f64);
    let ln_first = libm::lgamma(nf + 1.0) - libm::lgamma(kf + 1.0) - libm::lgamma(nf - kf + 1.0)
        + kf * p.ln()
        + (nf - kf) * (-p).ln_1p();
    let odds_against = (1.0 - p) / p;
    // The term of k - i from that of k - i + 1:
    // (k - i + 1) / (n - k + i) (1 - p) / p
    falling_sum(ln_first.exp(), |i| {
        (i <= k).then(|| (k - i + 1) as f64 / (n - k + i) as f64 * odds_against)
    })
    .min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance * b.abs().max(1.0)
    }

    #[test]
    fn normal_tail() {
        assert!(close(log10_normal_cdf(0.0), 0.5f64.log10(), 1e-12));
        // Φ(-1.96) = 0.0249979, Φ(-10) = 7.6199e-24, Φ(3) = 0.9986501
        assert!(close(log10_normal_cdf(-1.96), 0.024997895f64.log10(), 1e-7));
        assert!(close(
            log10_normal_cdf(-10.0),
            7.619853e-24f64.log10(),
            1e-6
        ));
        assert!(close(log10_normal_cdf(3.0), 0.998650102f64.log10(), 1e-8));
        // Continuous across the switch to the asymptotic form.
        assert!((log10_normal_cdf(-6.0) - log10_normal_cdf(-6.000001)).abs() < 1e-4);
    }

    /// The Poisson probability of exactly `k`, term by term.
    fn poisson(k: u64, mean: f64) -> f64 {
        (1..=k).fold((-mean).exp(), |p, i| p * mean / i as f64)
    }

    #[test]
    fn poisson_tail_is_what_is_left_of_the_terms_below() {
        // P(X >= 3 | 3) = 1 - e^-3 (1 + 3 + 4.5)
        let expected = 1.0 - (-3.0f64).exp() * 8.5;
        assert!(close(poisson_upper_tail(3, 3.0), expected, 1e-12));
        assert_eq!(poisson_upper_tail(0, 3.0), 1.0);
        assert_eq!(poisson_upper_tail(1, 0.0), 0.0);
        for (k, mean) in [
            (1u64, 0.02),
            (2, 0.02),
            (5, 1.0),
            (15, 2.0),
            (40, 60.0),
            (90, 60.0),
        ] {
            let direct: f64 = if (k as f64) > mean {
                (k..k + 200).map(|i| poisson(i, mean)).sum()
            } else {
                1.0 - (0..k).map(|i| poisson(i, mean)).sum::<f64>()
            };
            let tail = poisson_upper_tail(k, mean);
            assert!(
                close(tail / direct, 1.0, 1e-9),
                "{k} {mean}: {tail} {direct}"
            );
        }
        // Far into the tail the value keeps its digits: 2^15 e^-2 / 15!
        // times (1 + 2/16 + ...).
        let far = poisson_upper_tail(15, 2.0);
        assert!((3.0e-9..5.0e-9).contains(&far), "{far}");
    }

    #[test]
    fn a_poisson_count_around_a_varying_mean() {
        // Without spread it is the Poisson tail.
        assert_eq!(
            poisson_lognormal_upper_tail(5, 2.0, 0.0),
            poisson_upper_tail(5, 2.0)
        );
        // With spread the tail is heavier, and more so further out.
        let (near, far) = (
            poisson_lognormal_upper_tail(5, 2.0, 0.5) / poisson_upper_tail(5, 2.0),
            poisson_lognormal_upper_tail(15, 2.0, 0.5) / poisson_upper_tail(15, 2.0),
        );
        assert!(1.0 < near && near < far, "{near} {far}");
        // Against counts drawn by chance: a mean of 3 that varies by a
        // factor of e^0.5 between draws.
        let mut state = 0x1234_5678_9ABC_DEF0u64;
        let mut uniform = || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        };
        let draws = 400_000;
        let mut at_least = [0usize; 3];
        for _ in 0..draws {
            // A normal deviate by Box and Muller, then a Poisson count.
            let (a, b) = (uniform().max(1e-300), uniform());
            let z = (-2.0 * a.ln()).sqrt() * (2.0 * PI * b).cos();
            let (limit, mut product, mut count) = ((-3.0 * (0.5 * z).exp()).exp(), uniform(), 0);
            while product > limit {
                product *= uniform();
                count += 1;
            }
            for (i, k) in [3, 8, 14].iter().enumerate() {
                at_least[i] += usize::from(count >= *k);
            }
        }
        for (i, k) in [3u64, 8, 14].iter().enumerate() {
            let drawn = at_least[i] as f64 / draws as f64;
            let tail = poisson_lognormal_upper_tail(*k, 3.0, 0.5);
            // Within four standard errors of the share drawn.
            let error = (drawn * (1.0 - drawn) / draws as f64).sqrt();
            assert!((tail - drawn).abs() < 4.0 * error, "{k}: {tail} {drawn}");
        }
    }

    /// Ways to choose `k` of `n`.
    fn choose(n: u64, k: u64) -> f64 {
        (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
    }

    #[test]
    fn fair_coin_tail_counts_the_outcomes() {
        // Of the 16 outcomes of four tosses, 1 has no head and 4 have one.
        assert!(close(fair_coin_lower_tail(1, 4), 5.0 / 16.0, 1e-12));
        assert!(close(fair_coin_lower_tail(0, 4), 1.0 / 16.0, 1e-12));
        assert!(close(fair_coin_lower_tail(2, 4), 11.0 / 16.0, 1e-12));
        assert_eq!(fair_coin_lower_tail(4, 4), 1.0);
        assert_eq!(fair_coin_lower_tail(9, 4), 1.0);
        assert_eq!(fair_coin_lower_tail(0, 0), 1.0);
        for (k, n) in [
            (5u64, 20u64),
            (8, 20),
            (10, 20),
            (14, 20),
            (30, 100),
            (400, 1000),
        ] {
            let direct: f64 = (0..=k).map(|i| choose(n, i) * 0.5f64.powi(n as i32)).sum();
            let tail = fair_coin_lower_tail(k, n);
            assert!(close(tail / direct, 1.0, 1e-9), "{k} {n}: {tail} {direct}");
        }
    }

    #[test]
    fn binomial_tail_is_the_sum_of_its_terms() {
        for p in [0.1, 0.4, 0.5, 0.9] {
            for (k, n) in [
                (0u64, 7u64),
                (4, 11),
                (4, 25),
                (12, 30),
                (29, 30),
                (90, 200),
            ] {
                let direct: f64 = (0..=k)
                    .map(|i| choose(n, i) * f64::powi(p, i as i32) * (1.0 - p).powi((n - i) as i32))
                    .sum();
                let tail = binomial_lower_tail(k, n, p);
                assert!(
                    (tail - direct).abs() <= 1e-9 * direct.max(1e-3),
                    "{k} {n} {p}: {tail} {direct}"
                );
            }
            assert_eq!(binomial_lower_tail(5, 5, p), 1.0);
        }
    }
}
