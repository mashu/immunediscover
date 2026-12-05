//! Groups of alleles of which every two go together.

/// Put `items` into groups in which every two items have a similarity of
/// at least `threshold`, and above zero.
///
/// Every item starts alone. Again and again the two groups are joined
/// whose least similar pair of items is the most similar, as long as that
/// pair reaches the threshold (complete linkage). No item is therefore in
/// a group by way of the others: it goes with each of them. Of two pairs
/// that are equally similar, the one that comes first in `items` is
/// joined first.
///
/// `similarity` is a square matrix in row-major order. Groups smaller
/// than `min_size` are left out. The groups come in the order of their
/// first item, with their items in the order of `items`.
pub fn groups(
    similarity: &[f64],
    items: &[String],
    threshold: f64,
    min_size: usize,
) -> Vec<Vec<String>> {
    let n = items.len();
    // The least similarity between two groups, by the first item of each.
    let mut least = similarity.to_vec();
    let mut members: Vec<Vec<usize>> = (0..n).map(|item| vec![item]).collect();
    loop {
        let mut best: Option<(f64, usize, usize)> = None;
        for i in (0..n).filter(|&i| !members[i].is_empty()) {
            for j in ((i + 1)..n).filter(|&j| !members[j].is_empty()) {
                let s = least[i * n + j];
                if s >= threshold && s > 0.0 && best.is_none_or(|(most, _, _)| s > most) {
                    best = Some((s, i, j));
                }
            }
        }
        let Some((_, i, j)) = best else { break };
        let joined = std::mem::take(&mut members[j]);
        members[i].extend(joined);
        for k in (0..n).filter(|&k| k != i && k != j) {
            let s = least[i * n + k].min(least[j * n + k]);
            least[i * n + k] = s;
            least[k * n + i] = s;
        }
    }
    members
        .into_iter()
        .filter(|group| group.len() >= min_size.max(1) && !group.is_empty())
        .map(|mut group| {
            group.sort_unstable();
            group.into_iter().map(|item| items[item].clone()).collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn items(n: usize) -> Vec<String> {
        (0..n).map(|i| format!("a{i}")).collect()
    }

    fn matrix(n: usize, pairs: &[(usize, usize, f64)]) -> Vec<f64> {
        let mut s = vec![0.0; n * n];
        for &(i, j, value) in pairs {
            s[i * n + j] = value;
            s[j * n + i] = value;
        }
        s
    }

    #[test]
    fn a_chain_of_pairs_is_no_group() {
        // 0 goes with 1, 1 with 2, 2 with 3, and no others: joined pair by
        // pair they would be one group of four. Every two must go
        // together, so there are two groups of two.
        let s = matrix(4, &[(0, 1, 0.9), (1, 2, 0.6), (2, 3, 0.8)]);
        assert_eq!(
            groups(&s, &items(4), 0.5, 2),
            vec![vec!["a0", "a1"], vec!["a2", "a3"]]
        );
    }

    #[test]
    fn every_two_items_of_a_group_reach_the_threshold() {
        // Three that all go together, a fourth that goes with two of them.
        let s = matrix(
            5,
            &[
                (0, 1, 0.9),
                (0, 2, 0.8),
                (1, 2, 0.7),
                (3, 0, 0.9),
                (3, 1, 0.6),
                (3, 2, 0.2),
            ],
        );
        // The strongest pairs are joined first: 0 with 1 (the first of the
        // two pairs at 0.9), then 2 to them (its least is 0.7); 3 falls
        // short with 2 and stays alone, as does 4.
        assert_eq!(groups(&s, &items(5), 0.5, 2), vec![vec!["a0", "a1", "a2"]]);
        // Asked for less, 3 still falls short of 2.
        assert_eq!(groups(&s, &items(5), 0.3, 2), vec![vec!["a0", "a1", "a2"]]);
        assert_eq!(
            groups(&s, &items(5), 0.2, 2),
            vec![vec!["a0", "a1", "a2", "a3"]]
        );
        // Asked for more, the group gets smaller: 2 goes with 1 at 0.7 only.
        assert_eq!(groups(&s, &items(5), 0.7, 2), vec![vec!["a0", "a1", "a2"]]);
        assert_eq!(groups(&s, &items(5), 0.75, 2), vec![vec!["a0", "a1"]]);
        assert!(groups(&s, &items(5), 0.95, 2).is_empty());
    }

    #[test]
    fn small_groups_are_left_out_and_nothing_joins_at_zero() {
        let s = matrix(5, &[(0, 1, 0.8), (2, 3, 0.8), (2, 4, 0.8), (3, 4, 0.8)]);
        assert_eq!(groups(&s, &items(5), 0.5, 3), vec![vec!["a2", "a3", "a4"]]);
        assert_eq!(groups(&s, &items(5), 0.5, 2).len(), 2);
        // A pair with a similarity of zero is never together, whatever is asked.
        assert_eq!(groups(&s, &items(5), 0.0, 2).len(), 2);
        assert!(groups(&[], &[], 0.5, 2).is_empty());
        assert_eq!(groups(&[0.0], &items(1), 0.5, 1), vec![vec!["a0"]]);
    }
}
