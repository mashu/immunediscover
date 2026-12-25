//! An alignment: its columns and what they say.

use super::scoring::Scoring;
use crate::distance::same_base;

/// One column of an alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// The same base in subject and read.
    Match,
    /// Different bases.
    Mismatch,
    /// A pair with a base that was not read (N), in the subject or in
    /// the read: neither the same nor different
    /// ([`crate::distance::same_base`]).
    Unread,
    /// A read base without a partner in the subject.
    Insertion,
    /// A subject base without a partner in the read.
    Deletion,
}

impl Op {
    fn letter(self) -> char {
        match self {
            Op::Match => '=',
            Op::Mismatch => 'X',
            Op::Unread => 'M',
            Op::Insertion => 'I',
            Op::Deletion => 'D',
        }
    }

    /// The column of the pair of `subject` and `read`.
    pub fn of_pair(subject: u8, read: u8) -> Op {
        match same_base(subject, read) {
            Some(true) => Op::Match,
            Some(false) => Op::Mismatch,
            None => Op::Unread,
        }
    }

    /// Whether the column is a difference: a mismatch or a base in a gap.
    pub fn is_difference(self) -> bool {
        matches!(self, Op::Mismatch | Op::Insertion | Op::Deletion)
    }
}

/// An alignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Path {
    /// The score of the columns ([`Scoring::score_of`]).
    pub score: i32,
    /// Aligned part of the subject, `subject_start..subject_end`.
    pub subject_start: usize,
    pub subject_end: usize,
    /// Aligned part of the read, `read_start..read_end`.
    pub read_start: usize,
    pub read_end: usize,
    /// Columns from left to right.
    pub ops: Vec<Op>,
}

impl Path {
    pub(super) fn count(&self, op: Op) -> usize {
        self.ops.iter().filter(|&&o| o == op).count()
    }

    /// The alignment without a gap on `diagonal`: every base of the
    /// subject that has a base of the read there, paired with it. `None`
    /// if none has.
    pub fn on_diagonal(
        subject: &[u8],
        read: &[u8],
        diagonal: isize,
        scoring: &Scoring,
    ) -> Option<Path> {
        let subject_start = diagonal.checked_neg()?.max(0) as usize;
        let read_start = diagonal.max(0) as usize;
        let ops: Vec<Op> = subject
            .get(subject_start..)?
            .iter()
            .zip(read.get(read_start..)?)
            .map(|(&a, &b)| Op::of_pair(a, b))
            .collect();
        if ops.is_empty() {
            return None;
        }
        Some(Path {
            score: scoring.score_of(&ops),
            subject_start,
            subject_end: subject_start + ops.len(),
            read_start,
            read_end: read_start + ops.len(),
            ops,
        })
    }

    pub fn matches(&self) -> usize {
        self.count(Op::Match)
    }

    pub fn mismatches(&self) -> usize {
        self.count(Op::Mismatch)
    }

    /// Pairs with a base that was not read.
    pub fn unread(&self) -> usize {
        self.count(Op::Unread)
    }

    /// Bases that lie in a gap, in the subject or in the read.
    pub fn gap_bases(&self) -> usize {
        self.count(Op::Insertion) + self.count(Op::Deletion)
    }

    /// Number of separate gaps.
    pub fn gap_openings(&self) -> usize {
        let is_gap = |op: Op| matches!(op, Op::Insertion | Op::Deletion);
        let first = usize::from(self.ops.first().is_some_and(|&op| is_gap(op)));
        first
            + self
                .ops
                .windows(2)
                .filter(|pair| is_gap(pair[1]) && pair[0] != pair[1])
                .count()
    }

    /// Mismatches plus gap bases.
    pub fn differences(&self) -> usize {
        self.mismatches() + self.gap_bases()
    }

    /// Number of alignment columns.
    pub fn columns(&self) -> usize {
        self.ops.len()
    }

    /// The columns that say something: all but the pairs with a base
    /// that was not read.
    pub fn compared(&self) -> usize {
        self.columns() - self.unread()
    }

    /// The columns in CIGAR notation with `=` for a match, `X` for a
    /// mismatch, `I` for a base only in the read, `D` for a base only in
    /// the subject and `M` for a pair with a base that was not read, for
    /// example `120=1X30=2D144=`.
    pub fn cigar(&self) -> String {
        let mut text = String::new();
        let mut ops = self.ops.iter().copied().peekable();
        while let Some(op) = ops.next() {
            let mut run = 1usize;
            while ops.next_if_eq(&op).is_some() {
                run += 1;
            }
            text.push_str(&run.to_string());
            text.push(op.letter());
        }
        text
    }
}
