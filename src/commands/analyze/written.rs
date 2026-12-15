//! A number as a table shows it.
//!
//! A number that goes into a table is rounded to the decimals of its
//! column. Whatever is decided about such a number (is the haplotype on
//! at least four chromosomes, is the ratio at least 0.1) is decided on
//! the number as it is written: it is rounded once, here, and that one
//! value is compared and written. A row can then never show `4.0`
//! chromosomes and say that the haplotype is not on four, and a result
//! does not turn on the digits that nobody sees.

use crate::frame::round_digits;

/// A number rounded to the decimals of the column it is written into.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Written(f64);

impl Written {
    /// `value` as a column of `decimals` decimals shows it. A value
    /// exactly between two is rounded to the even one, as everywhere in
    /// the tables ([`round_digits`]).
    pub fn to(decimals: i32, value: f64) -> Self {
        Written(round_digits(value, decimals))
    }

    /// The number that is written.
    pub fn value(self) -> f64 {
        self.0
    }

    pub fn at_least(self, limit: f64) -> bool {
        self.0 >= limit
    }

    pub fn at_most(self, limit: f64) -> bool {
        self.0 <= limit
    }

    pub fn more_than(self, limit: f64) -> bool {
        self.0 > limit
    }

    pub fn less_than(self, limit: f64) -> bool {
        self.0 < limit
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_compared_is_what_is_written() {
        // 3.96 chromosomes are written as 4.0, and are at least four.
        let chromosomes = Written::to(1, 3.96);
        assert_eq!(chromosomes.value(), 4.0);
        assert!(chromosomes.at_least(4.0));
        // 3.94 are written as 3.9, and are not.
        let chromosomes = Written::to(1, 3.94);
        assert_eq!(chromosomes.value(), 3.9);
        assert!(!chromosomes.at_least(4.0) && chromosomes.less_than(4.0));
        // A ratio of 20 reads to 201 is written as 0.1 and is at least 0.1.
        let ratio = Written::to(3, 20.0 / 201.0);
        assert_eq!(ratio.value(), 0.1);
        assert!(ratio.at_least(0.1) && ratio.at_most(0.1) && !ratio.more_than(0.1));
        // A sum that comes out a hair under its true value decides the same.
        assert!(Written::to(1, 4.0 - 1e-9).at_least(4.0));
    }
}
