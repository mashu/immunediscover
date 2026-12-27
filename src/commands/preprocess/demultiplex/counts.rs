//! What became of the reads of a run, counted by outcome, and the table
//! of these counts.

use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};

/// What became of the reads of the run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts {
    /// Reads in the file.
    pub reads: usize,
    /// Reads given to a donor: the rows of the table.
    pub assigned: usize,
    /// How many of these lay the other way and were turned round.
    pub turned: usize,
    /// Reads that carry the pair of indices of a donor that was not asked
    /// for (`--donor-pattern`).
    pub left_out: usize,
    /// Reads that carry a pair of indices but are shorter than asked for.
    pub too_short: usize,
    /// Reads that carry a pair of indices and are long enough, but have
    /// more expected errors than asked for.
    pub too_many_errors: usize,
    /// Reads that carry no pair of indices of the sheet, in either
    /// direction.
    pub unassigned: usize,
}

/// The outcome of a read whose donor `--donor-pattern` leaves out.
pub const DONOR_LEFT_OUT: &str = "donor left out";

impl Counts {
    /// What became of the reads, as a table: `outcome`, `reads`, `share`.
    /// The reads given to a donor first, then every reason that
    /// occurred.
    pub fn outcomes_table(&self) -> Result<Frame> {
        let mut rows = vec![("given to a donor", self.assigned)];
        for (reason, count) in [
            (DONOR_LEFT_OUT, self.left_out),
            ("too short", self.too_short),
            ("too many expected errors", self.too_many_errors),
            ("no pair of indices", self.unassigned),
        ] {
            if count > 0 {
                rows.push((reason, count));
            }
        }
        Frame::from_columns([
            (
                "outcome",
                Column::from_strings(rows.iter().map(|(outcome, _)| *outcome)),
            ),
            (
                "reads",
                Column::from_ints(rows.iter().map(|(_, reads)| *reads as i64)),
            ),
            (
                "share",
                Column::from_floats(
                    rows.iter().map(|(_, reads)| {
                        round_digits(*reads as f64 / self.reads.max(1) as f64, 4)
                    }),
                ),
            ),
        ])
    }

    /// Count the reads of a further file with these.
    pub(super) fn add(&mut self, other: &Counts) {
        self.reads += other.reads;
        self.assigned += other.assigned;
        self.turned += other.turned;
        self.left_out += other.left_out;
        self.too_short += other.too_short;
        self.too_many_errors += other.too_many_errors;
        self.unassigned += other.unassigned;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reads of several files are said in one line each: whatever is
    /// counted of a file is counted of all.
    #[test]
    fn what_is_counted_of_every_file_is_added_up() {
        let of_a_file = |first: usize| Counts {
            reads: first,
            assigned: first + 1,
            turned: first + 2,
            left_out: first + 3,
            too_short: first + 4,
            too_many_errors: first + 5,
            unassigned: first + 6,
        };
        let mut all = Counts::default();
        all.add(&of_a_file(10));
        assert_eq!(all, of_a_file(10));
        all.add(&of_a_file(100));
        let both = Counts {
            reads: 110,
            assigned: 112,
            turned: 114,
            left_out: 116,
            too_short: 118,
            too_many_errors: 120,
            unassigned: 122,
        };
        assert_eq!(all, both);
    }
}
