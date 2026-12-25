//! What an alignment scores, and what it costs.

use super::path::Op;

/// Scores of an alignment. A gap of `n` bases costs
/// `gap_open + n * gap_extend`, as in BLAST.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Scoring {
    /// Score of two equal bases (positive).
    pub matched: i32,
    /// Score of two different bases (negative).
    pub mismatched: i32,
    /// Cost of starting a gap (zero or positive).
    pub gap_open: i32,
    /// Cost of every base of a gap (positive).
    pub gap_extend: i32,
}

impl Default for Scoring {
    /// The scores `blastn` uses by default.
    fn default() -> Self {
        Scoring {
            matched: 2,
            mismatched: -3,
            gap_open: 5,
            gap_extend: 2,
        }
    }
}

impl Scoring {
    /// The largest value of a score. The scores only weigh one layout
    /// against another, which small numbers do as well as large ones; a
    /// limit keeps the score of the longest alignment a number that can
    /// be written ([`crate::align::search::LONGEST_SUBJECT`]).
    pub const LARGEST: i32 = 1000;

    /// Whether the values make sense for an alignment.
    pub fn is_valid(&self) -> bool {
        (1..=Self::LARGEST).contains(&self.matched)
            && (-Self::LARGEST..0).contains(&self.mismatched)
            && (0..=Self::LARGEST).contains(&self.gap_open)
            && (1..=Self::LARGEST).contains(&self.gap_extend)
    }

    /// What a difference (a mismatch, a base in a gap) costs: what a
    /// pair of different bases scores below a pair of equal ones.
    pub fn difference_cost(&self) -> i64 {
        i64::from(self.matched) - i64::from(self.mismatched)
    }

    /// What a base of the subject beyond the end of the read costs: the
    /// score of the pair of equal bases it might have been. With the
    /// usual scores that is two fifths of a difference.
    pub fn beyond_cost(&self) -> i64 {
        i64::from(self.matched)
    }

    /// The score of an alignment with the columns `ops`. A pair with a
    /// base that was not read scores nothing. A score beyond what the
    /// number can hold is cut there.
    pub fn score_of(&self, ops: &[Op]) -> i32 {
        let mut score = 0i64;
        let mut before: Option<Op> = None;
        for &op in ops {
            score += i64::from(match op {
                Op::Match => self.matched,
                Op::Mismatch => self.mismatched,
                Op::Unread => 0,
                Op::Insertion | Op::Deletion if before == Some(op) => -self.gap_extend,
                Op::Insertion | Op::Deletion => -(self.gap_open + self.gap_extend),
            });
            before = Some(op);
        }
        score.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
    }

    /// The cost of an alignment with the columns `ops` that leaves
    /// `beyond` bases of the subject beyond the read.
    pub fn cost_of(&self, ops: &[Op], beyond: usize) -> i64 {
        let differences = ops.iter().filter(|op| op.is_difference()).count();
        self.difference_cost() * differences as i64 + self.beyond_cost() * beyond as i64
    }
}
