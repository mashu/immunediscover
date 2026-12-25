//! How near a sequence lies to a place of a genome.

use std::cmp::Ordering;

/// How a sequence compares with the genome at one place.
///
/// Every base of the sequence is equal there, or different, or nothing is
/// known of it, because the sequence or the genome has an N
/// ([`crate::distance::same_base`]). What was not read is unknown: it is
/// counted neither as a difference nor as an agreement, and that decides
/// two things.
///
/// * Whether the place counts at all ([`Nearness::unconfirmed`]). The
///   bases that are not known to be equal, the unread ones among them,
///   must be few. If only the differences were held to a limit, the edge
///   of every stretch of N would be a place without a difference for any
///   sequence that shares its first ten bases with what stands before it.
/// * Which of two places is nearer ([`Nearness::share`]): the one where
///   the smaller share of the bases that were read differs. The unread
///   ones are so taken to differ as often as the others. A gene with five
///   unread bases and no difference is nearer than a relative of it with
///   one; and a place with 10 differences in the 247 bases that were read
///   is not nearer than one with 11 in 296.
///
/// Where every base was read, both come down to the number of
/// differences.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nearness {
    /// Bases of the sequence.
    pub length: usize,
    /// Mismatches, and bases that only the sequence or only the genome
    /// has.
    pub differences: usize,
    /// Pairs of bases with an N in the sequence or in the genome.
    pub unread: usize,
}

impl Nearness {
    /// The nearness of a place at which every base was read.
    pub fn read_in_full(length: usize, differences: usize) -> Self {
        Nearness {
            length,
            differences,
            unread: 0,
        }
    }

    /// What is not known to be equal: the differences and the unread
    /// bases.
    pub fn unconfirmed(&self) -> usize {
        self.differences + self.unread
    }

    /// The share of the bases of the sequence that were read in which the
    /// two differ.
    pub fn share(&self) -> Share {
        match self.length.saturating_sub(self.unread) {
            0 => Share::UNKNOWN,
            read => Share {
                differing: self.differences,
                read,
            },
        }
    }

    /// The most differences with which a place that was read in full is
    /// as near as this one, or nearer.
    pub fn differences_if_read_in_full(&self) -> usize {
        let share = self.share();
        (share.differing * self.length)
            .checked_div(share.read)
            .unwrap_or(usize::MAX)
    }
}

/// So many differing of so many bases that were read. Two shares are
/// compared exactly: 2 of 200 are as many as 1 of 100.
#[derive(Debug, Clone, Copy)]
pub struct Share {
    differing: usize,
    read: usize,
}

impl Share {
    /// The share where no base was read. A place that says nothing is
    /// farther than any other.
    const UNKNOWN: Share = Share {
        differing: 1,
        read: 0,
    };
}

impl Ord for Share {
    fn cmp(&self, other: &Self) -> Ordering {
        let across = |of: &Share, by: &Share| of.differing as u128 * by.read as u128;
        across(self, other).cmp(&across(other, self))
    }
}

impl PartialOrd for Share {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Share {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Share {}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(length: usize, differences: usize, unread: usize) -> Nearness {
        Nearness {
            length,
            differences,
            unread,
        }
    }

    #[test]
    fn where_every_base_was_read_the_fewer_differences_are_nearer() {
        for differences in 0..60 {
            let place = Nearness::read_in_full(296, differences);
            assert_eq!(place.unconfirmed(), differences);
            assert_eq!(place.differences_if_read_in_full(), differences);
            assert!(place.share() < Nearness::read_in_full(296, differences + 1).share());
        }
    }

    #[test]
    fn unread_bases_are_taken_to_differ_as_often_as_the_others() {
        // No difference among the bases that were read: nearer than any
        // place with one.
        assert!(of(296, 0, 5).share() < of(296, 1, 0).share());
        assert_eq!(of(296, 0, 5).share(), of(296, 0, 0).share());
        // 10 of 247 are more than 11 of 296, and fewer than 12.
        assert!(of(296, 10, 49).share() > of(296, 11, 0).share());
        assert!(of(296, 10, 49).share() < of(296, 12, 0).share());
        assert_eq!(of(296, 10, 49).differences_if_read_in_full(), 11);
        // Exactly as many.
        assert_eq!(of(200, 5, 100).share(), of(200, 10, 0).share());
        assert_eq!(of(200, 5, 100).differences_if_read_in_full(), 10);
    }

    #[test]
    fn a_place_of_which_nothing_was_read_is_farther_than_any_other() {
        assert!(of(20, 0, 20).share() > of(20, 20, 0).share());
        assert_eq!(of(20, 0, 20).share(), of(20, 3, 20).share());
        assert_eq!(of(20, 0, 20).unconfirmed(), 20);
        assert_eq!(of(20, 0, 20).differences_if_read_in_full(), usize::MAX);
    }
}
