//! What makes a layout a match, whoever made it: the aligner of this
//! program or another one.

use crate::align::edits::share_of;
use crate::align::gotoh::Path;

/// A layout of a subject on a read, in the numbers that decide whether it
/// is a match.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Fit {
    /// The bases of the subject.
    pub length: usize,
    /// Of them, those beyond an end of the read.
    pub beyond: usize,
    /// The pairs with a base that was not read, in either of the two.
    pub unread: usize,
    /// Changed, missing and added bases.
    pub differences: usize,
}

impl Fit {
    /// The numbers of the alignment of a subject of `length` bases.
    pub fn of(path: &Path, length: usize) -> Fit {
        Fit {
            length,
            beyond: length.saturating_sub(path.subject_end - path.subject_start),
            unread: path.unread(),
            differences: path.differences(),
        }
    }

    /// Whether at least the share `min_coverage` of the subject lies
    /// inside the read.
    pub fn covers(&self, min_coverage: f64) -> bool {
        self.beyond <= share_of(1.0 - min_coverage, self.length)
    }

    /// The bases of the subject that say something: those inside the read
    /// that are not paired with a base that was not read, nor are such a
    /// base themselves.
    pub fn compared(&self) -> usize {
        self.length
            .saturating_sub(self.beyond)
            .saturating_sub(self.unread)
    }

    /// Whether the differences are within what `most` allows for the
    /// bases that were compared; not if it allows no comparison of so few
    /// bases (`None`), as chance does ([`crate::align::chance`]).
    pub fn is_within(&self, most: impl FnOnce(usize) -> Option<usize>) -> bool {
        most(self.compared()).is_some_and(|most| self.differences <= most)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_with_a_base_that_was_not_read_is_no_difference_and_no_evidence() {
        let fit = Fit {
            length: 60,
            beyond: 10,
            unread: 8,
            differences: 4,
        };
        assert_eq!(fit.compared(), 42);
        assert!(fit.is_within(|compared| (compared >= 42).then_some(4)));
        assert!(!fit.is_within(|_| Some(3)));
        assert!(!fit.is_within(|compared| (compared > 42).then_some(4)));
        // 50 of 60 bases lie inside the read.
        assert!(fit.covers(0.8) && !fit.covers(0.85));
    }
}
