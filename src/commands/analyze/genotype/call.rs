//! Calling a diploid genotype from allele read counts of one gene.

use crate::commands::analyze::written::Written;
use crate::frame::round_digits;

/// The decimals of `ratio` as it is written; the call is made on the
/// ratio so written.
const RATIO_DECIMALS: i32 = 3;

/// Genotype class of a gene in one donor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Zygosity {
    Homozygous,
    Heterozygous,
    /// More than two alleles reach the ratio threshold.
    MoreThanTwo,
}

impl Zygosity {
    pub fn as_str(self) -> &'static str {
        match self {
            Zygosity::Homozygous => "homozygous",
            Zygosity::Heterozygous => "heterozygous",
            Zygosity::MoreThanTwo => "more than two alleles",
        }
    }
}

/// Genotype call for one donor and gene.
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypeCall {
    pub zygosity: Zygosity,
    pub allele_1: String,
    /// Empty for homozygous calls.
    pub allele_2: String,
    pub count_1: i64,
    /// Count of the second most frequent allele, also when it is not called.
    pub count_2: i64,
    pub share_1: f64,
    pub share_2: f64,
    /// `count_2 / count_1`, as it is written.
    pub ratio: f64,
    pub total_count: i64,
    /// The alleles that are neither `allele_1` nor `allele_2`, most reads
    /// first, comma-separated.
    pub other_alleles: String,
    /// Positions (in the input order) of `allele_1` and `allele_2`; the
    /// second is `None` when `allele_2` is empty.
    pub called: [Option<usize>; 2],
}

/// Call a genotype from `(label, count)` pairs of one gene.
///
/// Alleles are ranked by count; those with the same count by their
/// label, so that the order in which they are given decides nothing
/// (two with the same count and label stay as they are given). An allele
/// is "effective" when its count is at least `min_ratio` of the top
/// count, that share rounded as `ratio` is written: a share written as
/// 0.1 is at least 0.1.
pub fn call_genotype(alleles: &[(String, i64)], min_ratio: f64) -> GenotypeCall {
    let mut order: Vec<usize> = (0..alleles.len()).collect();
    order.sort_by(|&a, &b| {
        alleles[b]
            .1
            .cmp(&alleles[a].1)
            .then_with(|| alleles[a].0.cmp(&alleles[b].0))
    });
    let counts: Vec<i64> = order.iter().map(|&i| alleles[i].1).collect();
    let labels: Vec<&str> = order.iter().map(|&i| alleles[i].0.as_str()).collect();
    let total: i64 = counts.iter().sum();

    let top = counts.first().copied().unwrap_or(0);
    let ratio_of = |count: i64| {
        let ratio = if top > 0 {
            count as f64 / top as f64
        } else {
            0.0
        };
        Written::to(RATIO_DECIMALS, ratio)
    };
    let effective = counts
        .iter()
        .filter(|&&count| ratio_of(count).at_least(min_ratio))
        .count();
    let zygosity = match effective {
        0 | 1 => Zygosity::Homozygous,
        2 => Zygosity::Heterozygous,
        _ => Zygosity::MoreThanTwo,
    };
    let named = if zygosity == Zygosity::Homozygous {
        1
    } else {
        2
    };

    let label = |i: usize| labels.get(i).map_or(String::new(), |l| l.to_string());
    let count_1 = counts.first().copied().unwrap_or(0);
    let count_2 = counts.get(1).copied().unwrap_or(0);
    let share = |count: i64| {
        if total > 0 {
            count as f64 / total as f64
        } else {
            0.0
        }
    };

    GenotypeCall {
        zygosity,
        allele_1: label(0),
        allele_2: if named == 2 { label(1) } else { String::new() },
        count_1,
        count_2,
        share_1: round_digits(share(count_1), 3),
        share_2: round_digits(share(count_2), 3),
        ratio: ratio_of(count_2).value(),
        total_count: total,
        other_alleles: labels
            .iter()
            .skip(named)
            .copied()
            .collect::<Vec<_>>()
            .join(","),
        called: [
            order.first().copied(),
            order.get(1).copied().filter(|_| named == 2),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alleles(counts: &[i64]) -> Vec<(String, i64)> {
        counts
            .iter()
            .enumerate()
            .map(|(i, c)| (format!("a{i}"), *c))
            .collect()
    }

    #[test]
    fn homozygous_keeps_second_count_but_not_second_allele() {
        let call = call_genotype(&alleles(&[100, 5]), 0.1);
        assert_eq!(call.zygosity, Zygosity::Homozygous);
        assert_eq!((call.allele_1.as_str(), call.allele_2.as_str()), ("a0", ""));
        assert_eq!((call.count_1, call.count_2), (100, 5));
        assert_eq!(call.ratio, 0.05);
        assert_eq!(call.share_1, 0.952);
    }

    #[test]
    fn heterozygous_lists_minor_alleles_as_other() {
        let call = call_genotype(&alleles(&[8, 10, 1]), 0.2);
        assert_eq!(call.zygosity, Zygosity::Heterozygous);
        assert_eq!(
            (call.allele_1.as_str(), call.allele_2.as_str()),
            ("a1", "a0")
        );
        assert_eq!(call.other_alleles, "a2");
        assert_eq!(call.called, [Some(1), Some(0)]);
    }

    #[test]
    fn every_allele_that_is_not_called_is_another_allele() {
        // More than two: the two with most reads are called, the others
        // are named, whether they reach the ratio (a2) or not (a3).
        let call = call_genotype(&alleles(&[10, 9, 8, 1]), 0.5);
        assert_eq!(call.zygosity, Zygosity::MoreThanTwo);
        assert_eq!(call.other_alleles, "a2,a3");
        assert_eq!(call.total_count, 28);
        // Homozygous: the second is not called, and is named with the others.
        let call = call_genotype(&alleles(&[100, 9, 6]), 0.1);
        assert_eq!(call.zygosity, Zygosity::Homozygous);
        assert_eq!((call.allele_2.as_str(), call.count_2), ("", 9));
        assert_eq!(call.other_alleles, "a1,a2");
        assert_eq!(call.called, [Some(0), None]);
        // Heterozygous: the third, below the ratio, is another allele.
        let call = call_genotype(&alleles(&[100, 90, 6]), 0.1);
        assert_eq!(call.zygosity, Zygosity::Heterozygous);
        assert_eq!(call.other_alleles, "a2");
        // A single allele has no others.
        assert_eq!(call_genotype(&alleles(&[40]), 0.1).other_alleles, "");
    }

    #[test]
    fn the_call_is_made_on_the_ratio_as_it_is_written() {
        // 299 reads of 3000 are 0.09967, written as 0.1: at --min-ratio
        // 0.1 the donor is heterozygous, as the row shows.
        let call = call_genotype(&alleles(&[3000, 299]), 0.1);
        assert_eq!(call.ratio, 0.1);
        assert_eq!(call.zygosity, Zygosity::Heterozygous);
        // 20 of 201 are 0.0995, written as 0.1 too.
        let call = call_genotype(&alleles(&[201, 20]), 0.1);
        assert_eq!((call.ratio, call.zygosity), (0.1, Zygosity::Heterozygous));
        // 298 of 3000 are 0.09933, written as 0.099: homozygous.
        let call = call_genotype(&alleles(&[3000, 298]), 0.1);
        assert_eq!((call.ratio, call.zygosity), (0.099, Zygosity::Homozygous));
        // The third allele is judged the same way: 2994 of 3000 are
        // 0.998, which is at least a limit of 0.998.
        let call = call_genotype(&alleles(&[3000, 2999, 2994]), 0.998);
        assert_eq!(call.zygosity, Zygosity::MoreThanTwo);
    }

    #[test]
    fn alleles_with_the_same_reads_are_ranked_by_name() {
        let call = call_genotype(&alleles(&[7, 7]), 0.1);
        assert_eq!(
            (call.allele_1.as_str(), call.allele_2.as_str()),
            ("a0", "a1")
        );
        // The same two given the other way round.
        let turned = [("a1".to_string(), 7), ("a0".to_string(), 7)];
        let call = call_genotype(&turned, 0.1);
        assert_eq!(
            (call.allele_1.as_str(), call.allele_2.as_str()),
            ("a0", "a1")
        );
        assert_eq!(call.called, [Some(1), Some(0)]);
    }
}
