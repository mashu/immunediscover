//! Things that are paired at random.

use libm::lgamma;

use super::hypergeometric::upper_tail;

/// How many pairs of one thing `a` with one thing `b` chance makes, when
/// `all` things, `of_a` of them `a` and `of_b` of them `b`, are put
/// together two by two.
pub fn expected_mixed_pairs(all: usize, of_a: usize, of_b: usize) -> f64 {
    if all < 2 {
        return 0.0;
    }
    of_a as f64 * of_b as f64 / (all - 1) as f64
}

/// The probability that at least `mixed` of the pairs then have one `a`
/// and one `b`. `all` is even.
///
/// Of `a` alone the number of pairs with a single `a` has a known
/// distribution (the exact test of the Hardy-Weinberg proportions:
/// Wigginton, Cutler and Abecasis, American Journal of Human Genetics
/// 76, 2005). What stands beside these single `a` is drawn from all that
/// is not `a`, and how many of that are `b` is hypergeometric.
pub fn mixed_pairs_upper_tail(all: usize, of_a: usize, of_b: usize, mixed: usize) -> f64 {
    if mixed == 0 {
        return 1.0;
    }
    let not_a = all - of_a;
    let ln_factorial = |n: usize| lgamma(n as f64 + 1.0);
    let ln_ways = ln_factorial(all) - ln_factorial(of_a) - ln_factorial(not_a);
    (of_a % 2..=of_a.min(not_a))
        .step_by(2)
        .filter(|&single| single >= mixed)
        .map(|single| {
            let ln_single = single as f64 * std::f64::consts::LN_2 + ln_factorial(all / 2)
                - ln_factorial((of_a - single) / 2)
                - ln_factorial(single)
                - ln_factorial((not_a - single) / 2)
                - ln_ways;
            let beside = upper_tail(
                of_b as u64,
                (not_a - of_b) as u64,
                single as u64,
                mixed as i64,
            );
            ln_single.exp() * beside
        })
        .sum::<f64>()
        .min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every way to put `things` together two by two, counted: how many
    /// there are, and in how many at least `mixed` pairs are of 1 and 2.
    fn counted(things: &[u8], mixed: usize) -> (usize, usize) {
        fn pair_up(left: &mut Vec<u8>, so_far: usize, mixed: usize, counts: &mut (usize, usize)) {
            let Some(one) = left.pop() else {
                counts.0 += 1;
                counts.1 += usize::from(so_far >= mixed);
                return;
            };
            for at in 0..left.len() {
                let other = left.remove(at);
                let is_mixed = matches!((one, other), (1, 2) | (2, 1));
                pair_up(left, so_far + usize::from(is_mixed), mixed, counts);
                left.insert(at, other);
            }
            left.push(one);
        }
        let mut counts = (0, 0);
        pair_up(&mut things.to_vec(), 0, mixed, &mut counts);
        counts
    }

    #[test]
    fn the_tail_is_the_share_of_all_ways_to_pair_the_things() {
        for (of_a, of_b, others) in [(3, 3, 4), (4, 5, 1), (5, 5, 0), (2, 1, 7), (1, 0, 5)] {
            let all = of_a + of_b + others;
            let things: Vec<u8> = [vec![1; of_a], vec![2; of_b], vec![0; others]].concat();
            let mut mean = 0.0;
            for mixed in 0..=of_a.min(of_b) + 1 {
                let (ways, with) = counted(&things, mixed);
                let share = with as f64 / ways as f64;
                let tail = mixed_pairs_upper_tail(all, of_a, of_b, mixed);
                assert!(
                    (tail - share).abs() < 1e-12,
                    "{of_a} {of_b} {others} {mixed}: {tail} {share}"
                );
                if mixed > 0 {
                    mean += share;
                }
            }
            // The mean of a count is the sum of its upper tails.
            assert!((expected_mixed_pairs(all, of_a, of_b) - mean).abs() < 1e-12);
        }
        assert_eq!(expected_mixed_pairs(0, 0, 0), 0.0);
    }
}
