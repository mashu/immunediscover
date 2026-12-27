//! Calling a diploid genotype from allele read counts of one gene.

use crate::commands::analyze::written::Written;
use crate::frame::round_digits;
use crate::stats::tails::binomial_lower_tail;

/// The decimals of `ratio` as it is written; the call is made on the
/// ratio so written.
const RATIO_DECIMALS: i32 = 3;

/// The decimals of `second_missed`; the call is made on what is written.
const CHANCE_DECIMALS: i32 = 4;

/// The share of the reads of a gene that the fainter of two alleles is
/// taken to have at least. Chosen: two reads for every three of the
/// other, since the alleles of a donor are not copied equally well.
const FAINTER_ALLELE: f64 = 0.4;

/// What an allele needs to be called, and how sure a donor with one
/// allele has to be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// The fewest reads of an allele. The alleles that are given have
    /// them; it says below which number an allele is not seen.
    pub min_count: i64,
    /// The fewest reads of an allele relative to the one with the most.
    pub min_ratio: f64,
    /// The highest chance of having missed a second allele with which a
    /// donor with one allele is called homozygous.
    pub max_missed: f64,
}

impl Limits {
    /// The chance that a donor with two alleles shows this many reads of
    /// one and too few of the other for it to be seen.
    ///
    /// The reads of the two come in some order. The fainter one is missed
    /// if it has fewer than `min_count` when the other has all its reads:
    /// if, of so many reads of both, no more than that belong to it.
    fn second_missed(&self, reads: i64) -> f64 {
        let unseen = (self.min_count - 1).max(0) as u64;
        let of_both = reads.max(0) as u64 + unseen;
        binomial_lower_tail(unseen, of_both, FAINTER_ALLELE)
    }
}

/// Genotype class of a gene in one donor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Zygosity {
    /// One allele, with so many reads that a second would have been seen.
    Homozygous,
    /// One allele, with so few reads that a second may have been missed.
    Undecided,
    Heterozygous,
    /// More than two alleles reach the ratio threshold.
    MoreThanTwo,
}

impl Zygosity {
    pub fn as_str(self) -> &'static str {
        match self {
            Zygosity::Homozygous => "homozygous",
            Zygosity::Undecided => "undecided",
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
    /// Empty where one allele is called.
    pub allele_2: String,
    pub count_1: i64,
    /// Count of the second most frequent allele, also when it is not called.
    pub count_2: i64,
    pub share_1: f64,
    pub share_2: f64,
    /// `count_2 / count_1`, as it is written.
    pub ratio: f64,
    /// Where one allele is called: the chance that a second one of the
    /// donor was missed, as it is written.
    pub second_missed: Option<f64>,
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
/// 0.1 is at least 0.1. A donor with one such allele is homozygous only
/// if a second one would have been seen ([`Limits::max_missed`]).
pub fn call_genotype(alleles: &[(String, i64)], limits: Limits) -> GenotypeCall {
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
        .filter(|&&count| ratio_of(count).at_least(limits.min_ratio))
        .count();
    let one_allele = effective <= 1;
    let second_missed = Written::to(CHANCE_DECIMALS, limits.second_missed(top));
    let zygosity = match effective {
        0 | 1 if second_missed.at_most(limits.max_missed) => Zygosity::Homozygous,
        0 | 1 => Zygosity::Undecided,
        2 => Zygosity::Heterozygous,
        _ => Zygosity::MoreThanTwo,
    };
    let named = if one_allele { 1 } else { 2 };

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
        second_missed: one_allele.then_some(second_missed.value()),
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

    /// The limits of the command, with another ratio.
    fn at(min_ratio: f64) -> Limits {
        Limits {
            min_count: 5,
            min_ratio,
            max_missed: 0.01,
        }
    }

    fn alleles(counts: &[i64]) -> Vec<(String, i64)> {
        counts
            .iter()
            .enumerate()
            .map(|(i, c)| (format!("a{i}"), *c))
            .collect()
    }

    #[test]
    fn homozygous_keeps_second_count_but_not_second_allele() {
        let call = call_genotype(&alleles(&[100, 5]), at(0.1));
        assert_eq!(call.zygosity, Zygosity::Homozygous);
        assert_eq!((call.allele_1.as_str(), call.allele_2.as_str()), ("a0", ""));
        assert_eq!((call.count_1, call.count_2), (100, 5));
        assert_eq!(call.ratio, 0.05);
        assert_eq!(call.share_1, 0.952);
    }

    #[test]
    fn heterozygous_lists_minor_alleles_as_other() {
        let call = call_genotype(&alleles(&[8, 10, 1]), at(0.2));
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
        let call = call_genotype(&alleles(&[10, 9, 8, 1]), at(0.5));
        assert_eq!(call.zygosity, Zygosity::MoreThanTwo);
        assert_eq!(call.other_alleles, "a2,a3");
        assert_eq!(call.total_count, 28);
        // Homozygous: the second is not called, and is named with the others.
        let call = call_genotype(&alleles(&[100, 9, 6]), at(0.1));
        assert_eq!(call.zygosity, Zygosity::Homozygous);
        assert_eq!((call.allele_2.as_str(), call.count_2), ("", 9));
        assert_eq!(call.other_alleles, "a1,a2");
        assert_eq!(call.called, [Some(0), None]);
        // Heterozygous: the third, below the ratio, is another allele.
        let call = call_genotype(&alleles(&[100, 90, 6]), at(0.1));
        assert_eq!(call.zygosity, Zygosity::Heterozygous);
        assert_eq!(call.other_alleles, "a2");
        // A single allele has no others.
        assert_eq!(call_genotype(&alleles(&[40]), at(0.1)).other_alleles, "");
    }

    #[test]
    fn the_call_is_made_on_the_ratio_as_it_is_written() {
        // 299 reads of 3000 are 0.09967, written as 0.1: at --min-ratio
        // 0.1 the donor is heterozygous, as the row shows.
        let call = call_genotype(&alleles(&[3000, 299]), at(0.1));
        assert_eq!(call.ratio, 0.1);
        assert_eq!(call.zygosity, Zygosity::Heterozygous);
        // 20 of 201 are 0.0995, written as 0.1 too.
        let call = call_genotype(&alleles(&[201, 20]), at(0.1));
        assert_eq!((call.ratio, call.zygosity), (0.1, Zygosity::Heterozygous));
        // 298 of 3000 are 0.09933, written as 0.099: homozygous.
        let call = call_genotype(&alleles(&[3000, 298]), at(0.1));
        assert_eq!((call.ratio, call.zygosity), (0.099, Zygosity::Homozygous));
        // The third allele is judged the same way: 2994 of 3000 are
        // 0.998, which is at least a limit of 0.998.
        let call = call_genotype(&alleles(&[3000, 2999, 2994]), at(0.998));
        assert_eq!(call.zygosity, Zygosity::MoreThanTwo);
    }

    /// Which a table can hold that another program wrote.
    #[test]
    fn a_donor_without_reads_is_undecided_and_every_number_is_one() {
        for counts in [&[][..], &[0], &[0, 0]] {
            let call = call_genotype(&alleles(counts), at(0.1));
            assert_eq!(call.zygosity, Zygosity::Undecided, "{counts:?}");
            assert_eq!((call.share_1, call.share_2, call.ratio), (0.0, 0.0, 0.0));
            assert_eq!(call.second_missed, Some(1.0));
        }
    }

    #[test]
    fn alleles_with_the_same_reads_are_ranked_by_name() {
        let call = call_genotype(&alleles(&[7, 7]), at(0.1));
        assert_eq!(
            (call.allele_1.as_str(), call.allele_2.as_str()),
            ("a0", "a1")
        );
        // The same two given the other way round.
        let turned = [("a1".to_string(), 7), ("a0".to_string(), 7)];
        let call = call_genotype(&turned, at(0.1));
        assert_eq!(
            (call.allele_1.as_str(), call.allele_2.as_str()),
            ("a0", "a1")
        );
        assert_eq!(call.called, [Some(1), Some(0)]);
    }

    #[test]
    fn one_allele_with_few_reads_does_not_make_a_donor_homozygous() {
        // An allele needs 5 reads to be seen. Of a donor with 7 reads of
        // one allele the other may well have 4.
        let call = call_genotype(&alleles(&[7]), at(0.1));
        assert_eq!(call.zygosity, Zygosity::Undecided);
        assert_eq!((call.allele_1.as_str(), call.allele_2.as_str()), ("a0", ""));
        assert_eq!(call.called, [Some(0), None]);
        // P(X <= 4) for 11 reads of both and a share of 0.4.
        assert_eq!(call.second_missed, Some(0.5328));
        // The first number of reads with which the chance is 1 in 100.
        let fewest = (1..200)
            .find(|&n| call_genotype(&alleles(&[n]), at(0.1)).zygosity == Zygosity::Homozygous);
        assert_eq!(fewest, Some(21));
        // An allele that is seen from its first read on is never missed
        // for want of reads, but by chance: 0.6^n.
        let from_one = Limits {
            min_count: 1,
            ..at(0.1)
        };
        assert_eq!(
            call_genotype(&alleles(&[4]), from_one).second_missed,
            Some(0.1296)
        );
        // Whoever takes every donor with one allele for homozygous can.
        let all = Limits {
            max_missed: 1.0,
            ..at(0.1)
        };
        assert_eq!(
            call_genotype(&alleles(&[5]), all).zygosity,
            Zygosity::Homozygous
        );
        // Nothing is said of a second allele that was seen.
        let call = call_genotype(&alleles(&[6, 5]), at(0.1));
        assert_eq!(
            (call.zygosity, call.second_missed),
            (Zygosity::Heterozygous, None)
        );
    }
}
