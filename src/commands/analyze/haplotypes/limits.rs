//! The limits of `analyze haplotypes`, each in one place.
//!
//! What the command decides, it decides on the numbers as its tables
//! show them ([`Written`]): a number of chromosomes to one decimal, a
//! share and a probability to three. The number that is compared is the
//! number that is written.

use crate::commands::analyze::written::Written;

/// A pair of haplotypes, or what the pairs of a donor say together, is
/// sure when it is at least this likely.
const SURE: f64 = 0.9;

/// Two alleles lie together when at least this many chromosomes carry
/// both: one, to the nearest whole.
const TOGETHER: f64 = 0.5;

/// One allele comes with another when at least this share of the
/// chromosomes with it carry the other as well,
const COMES_WITH: f64 = 0.9;
/// and at most this share of the chromosomes without it do. Without the
/// second every allele would come with an allele that nearly all
/// chromosomes have.
const WITHOUT: f64 = 0.4;

/// Two alleles of one gene are in the same donors more often than
/// chance brings about when the q-value is at most this.
const BY_CHANCE: f64 = 0.05;
/// The same for a warning that the genotypes of the gene are wrong. Of
/// twenty plates without such a gene, one has a pair below the limit
/// above; of a thousand, one has a pair below this. On made-up plates that
/// lacked genes in the database (`scripts/check-genomic.py --unlisted 2`)
/// the q-values were 0.0002 and less, on eleven without such genes 0.04
/// and more.
const HARDLY_BY_CHANCE: f64 = 0.001;

/// A number of chromosomes as the tables show it: to one decimal.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Chromosomes(Written);

/// The expected chromosomes `expected`, as they are written.
pub fn chromosomes(expected: f64) -> Chromosomes {
    Chromosomes(Written::to(1, expected))
}

impl Chromosomes {
    pub fn value(self) -> f64 {
        self.0.value()
    }

    /// Whether this is at least `min_chromosomes`: a haplotype on so
    /// many chromosomes is common, two alleles and a block on so many
    /// count.
    pub fn on_at_least(self, min_chromosomes: usize) -> bool {
        self.0.at_least(min_chromosomes as f64)
    }

    /// Whether two alleles on this many chromosomes lie together.
    pub fn lie_together(self) -> bool {
        self.0.at_least(TOGETHER)
    }

    /// Whether these are any chromosomes at all.
    pub fn any(self) -> bool {
        self.0.more_than(0.0)
    }
}

/// A share of chromosomes as the tables show it: to three decimals.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Share(Written);

/// `part` of `of` chromosomes as a share, as it is written; nought of no
/// chromosomes. A share is never written as more than the whole.
pub fn share(part: f64, of: f64) -> Share {
    let share = if of > 0.0 {
        (part / of).clamp(0.0, 1.0)
    } else {
        0.0
    };
    Share(Written::to(3, share))
}

impl Share {
    pub fn value(self) -> f64 {
        self.0.value()
    }

    /// Whether this share of the chromosomes with an allele is nearly
    /// all of them.
    pub fn nearly_all(self) -> bool {
        self.0.at_least(COMES_WITH)
    }

    /// Whether this share of the chromosomes without an allele is few
    /// of them.
    pub fn few(self) -> bool {
        self.0.at_most(WITHOUT)
    }
}

/// How likely something is of a donor, as the tables show it: to three
/// decimals.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Probability(Written);

/// The probability `likely`, as it is written.
pub fn probability(likely: f64) -> Probability {
    Probability(Written::to(3, likely))
}

impl Probability {
    pub fn value(self) -> f64 {
        self.0.value()
    }

    /// Whether a donor is sure to carry what is this likely.
    pub fn sure(self) -> bool {
        self.0.at_least(SURE)
    }
}

/// Whether two alleles of one gene with this q-value are in the same
/// donors more often than chance brings about. The q-value is written in
/// full, and compared as it is.
pub fn more_than_chance(q_value: f64) -> bool {
    q_value <= BY_CHANCE
}

/// Whether they are so much more often that a warning is due.
pub fn far_more_than_chance(q_value: f64) -> bool {
    q_value <= HARDLY_BY_CHANCE
}

/// How well the donors support a haplotype, or two alleles on one
/// chromosome: by the number of donors who are sure to carry it. On
/// simulated cohorts 99 in 100 haplotypes with five sure donors or more
/// were real, 30 of 31 with three or four, and 7 in 10 of the others
/// (`scripts/check-haplotypes.py`, nine cohorts of 96 donors and 40
/// genes).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Support {
    Strong,
    Moderate,
    Weak,
}

impl Support {
    /// Sure donors from which the support is strong.
    pub const STRONG: usize = 5;
    /// Sure donors from which the support is moderate.
    pub const MODERATE: usize = 3;

    pub fn of(donors_sure: usize) -> Self {
        if donors_sure >= Self::STRONG {
            Self::Strong
        } else if donors_sure >= Self::MODERATE {
            Self::Moderate
        } else {
            Self::Weak
        }
    }

    /// As it is written in a table.
    pub fn word(self) -> &'static str {
        match self {
            Self::Strong => "strong",
            Self::Moderate => "moderate",
            Self::Weak => "weak",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_haplotype_written_as_on_four_chromosomes_is_on_four() {
        // What the fit gives a haplotype that four chromosomes carry,
        // when a missed allele could explain a little of each: a hair
        // under four. The table shows 4.0, and four it is.
        for expected in [4.0, 3.996, 4.0 - 1e-9, 3.95001, 4.04] {
            let written = chromosomes(expected);
            assert_eq!(written.value(), 4.0, "{expected}");
            assert!(written.on_at_least(4), "{expected}");
            assert!(!written.on_at_least(5), "{expected}");
        }
        // Written as 3.9, it is not on four.
        for expected in [3.94, 3.9, 3.86] {
            let written = chromosomes(expected);
            assert_eq!(written.value(), 3.9, "{expected}");
            assert!(!written.on_at_least(4), "{expected}");
        }
    }

    #[test]
    fn two_alleles_lie_together_on_a_chromosome_to_the_nearest_whole() {
        assert!(chromosomes(0.5).lie_together());
        assert!(chromosomes(0.46).lie_together());
        assert!(!chromosomes(0.44).lie_together());
        assert!(chromosomes(0.06).any());
        assert!(!chromosomes(0.04).any());
    }

    #[test]
    fn shares_and_probabilities_are_judged_as_they_are_written() {
        // 0.8996 is written as 0.9: nearly all, and sure.
        assert_eq!(share(8.996, 10.0).value(), 0.9);
        assert!(share(8.996, 10.0).nearly_all());
        assert!(!share(8.99, 10.0).nearly_all());
        assert!(probability(0.8996).sure());
        assert_eq!(probability(0.8996).value(), 0.9);
        assert!(!probability(0.8994).sure());
        // 0.4004 is written as 0.4: few.
        assert!(share(4.004, 10.0).few());
        assert!(!share(4.006, 10.0).few());
        // More chromosomes with both than with one, by the last digit of
        // a sum: the whole, not more.
        assert_eq!(share(4.0 + 1e-12, 4.0).value(), 1.0);
        // Of no chromosomes, no share.
        assert_eq!(share(0.0, 0.0).value(), 0.0);
    }

    #[test]
    fn support_goes_by_the_donors_who_are_sure() {
        assert_eq!(Support::of(0), Support::Weak);
        assert_eq!(Support::of(2), Support::Weak);
        assert_eq!(Support::of(3), Support::Moderate);
        assert_eq!(Support::of(4), Support::Moderate);
        assert_eq!(Support::of(5), Support::Strong);
        assert_eq!(Support::of(60).word(), "strong");
        assert_eq!(Support::Moderate.word(), "moderate");
        assert_eq!(Support::Weak.word(), "weak");
        assert!(more_than_chance(0.05) && !more_than_chance(0.0501));
    }
}
