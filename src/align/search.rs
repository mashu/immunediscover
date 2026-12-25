//! Finding, for every read, the database sequence nearest to it.
//!
//! A read is compared with the database in both orientations. A subject
//! is laid on the read in the way that costs least: every difference (a
//! mismatch, an inserted or a deleted base) costs the same, and where the
//! read ends inside the subject, every base of the subject beyond it
//! costs a fraction of a difference, so that a subject that fits is
//! preferred. A pair with a base that was not read costs nothing
//! ([`crate::distance::same_base`]). The nearest subject is the one with
//! the least cost per base; between equally near ones the longer subject
//! wins, then the order of the database, then the read as written.
//!
//! A subject matches a read when, laid so, enough of it lies inside the
//! read ([`Settings::min_coverage`]) and it has few differences for the
//! bases that were compared ([`Settings::min_identity`]): with half of a
//! subject beyond the read, half as many differences are allowed. And
//! never more than chance leaves room for ([`super::chance`]): so few
//! bases, with so many differences, that they lie somewhere in any read
//! are no match, whatever the settings. A subject of fewer than 15 bases
//! therefore matches nothing, not even where it lies unchanged. The
//! layout that costs least is the one that is judged: a subject is never
//! laid in a dearer way to make it pass.
//!
//! How the nearest subject is found:
//!
//! * A subject that lies in the read unchanged is seen by one pass over
//!   the read that looks for all subjects at once.
//! * A subject of fewer than [`EVERY_DIAGONAL`] bases is laid on the read
//!   from every place in it.
//! * A longer subject is laid on the read where the two share words: if
//!   they share at least [`MIN_SHARED`] words, from every place no further
//!   from one of those words than the subject may have differences
//!   ([`super::seeds::start_window`]). This is the one place where the
//!   search is not exhaustive.
//! * What a subject costs at least is counted without an alignment
//!   ([`super::edits`]), and only as far as the nearest subject so far
//!   and the settings leave room. A subject is passed over without
//!   counting when it shares too few words with the read to cost so
//!   little ([`super::seeds::least_shared`]), or when a subject it
//!   differs from in a few places is already too far.
//! * The nearest subject is aligned once ([`super::gotoh`]), in the band
//!   the count has shown to hold the alignment.
//!
//! None of the numbers that steer this work can change what is found:
//! the families of the index only save lookups, and every dismissal is a
//! proof that the subject cannot match or cannot be the nearest.

mod database;
mod fit;
mod nearest;
mod reads;
#[cfg(test)]
mod tests;

pub use self::database::Database;
pub use self::fit::Fit;
pub use self::nearest::Scratch;
pub use self::reads::{Hits, Remembered};

use super::gotoh::{Ends, Op, Path, Scoring};
use crate::seq::dna::reverse_complement_into;

/// Subjects shorter than this are compared with every read from every
/// place in it. Words find a subject for certain only while its
/// differences leave [`MIN_SHARED`] words whole: one difference spoils at
/// most ten words, so a subject of this length is safe with five
/// differences and one of 31 bases with two. A D or J allele that differs
/// from the nearest known one in three places is what is being looked
/// for, so subjects of that length are not left to the words.
pub const EVERY_DIAGONAL: usize = 64;
/// A longer subject is compared with a read that shares at least this
/// many words with it: one shared word is what chance gives.
pub const MIN_SHARED: usize = 2;
/// The longest subject a database may hold. The aligner is made for
/// genes with the bases around them, a few thousand bases at most; the
/// limit keeps the score of an alignment a number that can be written.
pub const LONGEST_SUBJECT: usize = 100_000;

// An alignment that is looked at has at most as many pairs as the subject
// has bases, and at most twice as many bases in gaps; a pair scores
// `LARGEST` at most and a base in a gap twice that.
const _: () = assert!(5 * (Scoring::LARGEST as i64) * (LONGEST_SUBJECT as i64) <= i32::MAX as i64);

/// What counts as a match.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Scores that place the gaps of the reported alignment. They also
    /// set what a base beyond the end of the read counts for: the score
    /// of a match relative to the loss of a mismatch.
    pub scoring: Scoring,
    /// A read matches a subject with at most `1 - min_identity`
    /// differences per base of the subject that lies inside the read and
    /// is compared with a base that was read (0-1).
    pub min_identity: f64,
    /// Smallest share of the subject that must lie inside the read (0-1).
    pub min_coverage: f64,
    /// Whether a read may end inside a subject.
    pub ends: Ends,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            scoring: Scoring::default(),
            min_identity: 0.9,
            min_coverage: 0.5,
            ends: Ends::ReadMayEndInside,
        }
    }
}

/// A database sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Subject {
    pub name: String,
    /// Upper-case nucleotides.
    pub sequence: Vec<u8>,
}

/// The best match of a read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hit {
    /// Number of the subject in the database.
    pub subject: usize,
    /// The reverse complement of the read matches the subject.
    pub minus_strand: bool,
    pub read_length: usize,
    /// The alignment; read positions refer to the read in the orientation
    /// that matches the subject.
    pub path: Path,
}

impl Hit {
    /// Share of equal bases among the aligned positions that say
    /// something: a pair with a base that was not read is left out.
    pub fn identity(&self) -> f64 {
        match self.path.compared() {
            0 => 0.0,
            compared => self.path.matches() as f64 / compared as f64,
        }
    }

    /// Aligned part of the read as written in the input,
    /// `start..end` counted from 0.
    pub fn read_range(&self) -> (usize, usize) {
        if self.minus_strand {
            (
                self.read_length.saturating_sub(self.path.read_end),
                self.read_length.saturating_sub(self.path.read_start),
            )
        } else {
            (self.path.read_start, self.path.read_end)
        }
    }

    /// Number of aligned subject bases.
    pub fn subject_span(&self) -> usize {
        self.path.subject_end - self.path.subject_start
    }

    /// The aligned part of `read` (the read this hit was found for),
    /// written like the subject: upper case, and reverse-complemented when
    /// the read matches the other strand.
    pub fn segment(&self, read: &str) -> String {
        let (start, end) = self.read_range();
        let part = read
            .trim()
            .as_bytes()
            .get(start..end)
            .unwrap_or_default()
            .to_ascii_uppercase();
        let bytes = if self.minus_strand {
            let mut turned = Vec::new();
            reverse_complement_into(&part, &mut turned);
            turned
        } else {
            part
        };
        String::from_utf8_lossy(&bytes).into_owned()
    }

    /// [`Hit::segment`] with `-` where the subject has a base the read
    /// lacks.
    pub fn gapped_segment(&self, read: &str) -> String {
        let segment = self.segment(read);
        let mut bases = segment.chars();
        self.path
            .ops
            .iter()
            .map(|op| match op {
                Op::Deletion => '-',
                _ => bases.next().unwrap_or('N'),
            })
            .collect()
    }

    /// The aligned read bases as BLAST writes them (`qseq`): in the
    /// orientation of the read, with gaps.
    pub fn gapped_read(&self, read: &str) -> String {
        let gapped = self.gapped_segment(read);
        if !self.minus_strand {
            return gapped;
        }
        let mut turned = Vec::new();
        reverse_complement_into(gapped.as_bytes(), &mut turned);
        String::from_utf8_lossy(&turned).into_owned()
    }
}
