//! Which layouts are looked at: where the read may end, and the
//! diagonals of the table that are computed.

use super::scoring::Scoring;

/// What happens where the read ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ends {
    /// The whole subject must lie inside the read.
    SubjectInsideRead,
    /// The read may start or end inside the subject; the part of the
    /// subject beyond the read is left out.
    ReadMayEndInside,
}

/// The part of the table that is computed, in diagonals (read position
/// minus subject position). A subject that starts `s` bases before the
/// read starts on diagonal `-s`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Band {
    /// The lowest and the highest diagonal on which an alignment may
    /// start.
    pub starts: (isize, isize),
    /// The lowest and the highest diagonal whose cells are computed: an
    /// alignment does not leave them.
    pub cells: (isize, isize),
}

impl Band {
    /// Every cell of the alignment of a subject of `subject_length` with
    /// a read of `read_length`, and every start.
    pub fn whole(subject_length: usize, read_length: usize) -> Band {
        let all = (
            -isize::try_from(subject_length).unwrap_or(isize::MAX),
            isize::try_from(read_length).unwrap_or(isize::MAX),
        );
        Band {
            starts: all,
            cells: all,
        }
    }

    /// The diagonals of every layout that costs at most `cost`.
    ///
    /// A layout moves one diagonal down with every base of the subject
    /// that the read lacks, and starts one diagonal lower with every base
    /// of the subject before the read. Both cost something, so it never
    /// lies lower than there are such bases in `cost`. The same holds
    /// from its other end, where the last bases of the two meet on
    /// diagonal `read_length - subject_length`: no layout lies higher
    /// than as many diagonals above that one.
    pub(super) fn of_cost(
        cost: i64,
        subject_length: usize,
        read_length: usize,
        scoring: &Scoring,
        ends: Ends,
    ) -> Band {
        let least = match ends {
            Ends::SubjectInsideRead => scoring.difference_cost(),
            Ends::ReadMayEndInside => scoring.difference_cost().min(scoring.beyond_cost()),
        };
        let bases = isize::try_from(cost / least).unwrap_or(isize::MAX);
        let last = read_length as isize - subject_length as isize;
        let cells = (bases.saturating_neg(), last.saturating_add(bases));
        Band {
            starts: cells,
            cells,
        }
    }

    /// Whether the band leaves out no cell of the table.
    pub(super) fn is_whole(&self, subject_length: usize, read_length: usize) -> bool {
        let whole = Band::whole(subject_length, read_length);
        self.cells.0 <= whole.cells.0 && self.cells.1 >= whole.cells.1
    }
}
