//! The two files of a run read side by side, pair by pair. Files whose
//! reads do not belong together are refused.

use std::path::Path;

use crate::commands::preprocess::check_qualities;
use crate::error::{Error, Result};
use crate::io::fastq::{FastqReader, FastqRecord};
use crate::logging::with_thousands;

/// Whether two read names, each up to its first space, belong to one
/// pair: they are the same, or they are the same up to a read number at
/// their end, which is 1 in the first file and 2 in the second (3 where
/// the second read of the pair is the third read of the run), as in
/// `read7/1` and `read7/2`. The number is the last character of the
/// name and stands after a character that is neither a letter nor a
/// digit; a number anywhere else is part of the name.
fn names_pair_up(forward: &str, reverse: &str) -> bool {
    if forward == reverse {
        return true;
    }
    match (forward.as_bytes(), reverse.as_bytes()) {
        ([name @ .., b'1'], [mate @ .., b'2' | b'3']) => {
            name == mate
                && name
                    .last()
                    .is_some_and(|before| !before.is_ascii_alphanumeric())
        }
        _ => false,
    }
}

/// Reads the two files side by side.
pub(super) struct PairReader<'a> {
    forward: FastqReader,
    reverse: FastqReader,
    forward_path: &'a Path,
    reverse_path: &'a Path,
}

impl<'a> PairReader<'a> {
    pub(super) fn open(forward: &'a Path, reverse: &'a Path) -> Result<Self> {
        Ok(PairReader {
            forward: FastqReader::open(forward)?,
            reverse: FastqReader::open(reverse)?,
            forward_path: forward,
            reverse_path: reverse,
        })
    }

    /// Read the next pair; `false` when both files have ended.
    pub(super) fn read_into(&mut self, pair: &mut (FastqRecord, FastqRecord)) -> Result<bool> {
        let has_forward = self.forward.read_into(&mut pair.0)?;
        let has_reverse = self.reverse.read_into(&mut pair.1)?;
        let number = self.forward.records_read().max(self.reverse.records_read());
        let unequal = |shorter: &Path, longer: &Path, reads: usize| {
            Error::parse(
                shorter,
                format!(
                    "the file ends after {} {}, but {} has more. The two files must hold the two reads of the same pairs, in the same order; one of them may be incomplete, or they are not from the same run",
                    with_thousands(reads),
                    if reads == 1 { "read" } else { "reads" },
                    longer.display()
                ),
            )
        };
        match (has_forward, has_reverse) {
            (false, false) => return Ok(false),
            (true, false) => {
                return Err(unequal(
                    self.reverse_path,
                    self.forward_path,
                    self.reverse.records_read(),
                ))
            }
            (false, true) => {
                return Err(unequal(
                    self.forward_path,
                    self.reverse_path,
                    self.forward.records_read(),
                ))
            }
            (true, true) => {}
        }
        if !names_pair_up(pair.0.identifier(), pair.1.identifier()) {
            return Err(Error::parse(
                self.reverse_path,
                format!(
                    "read {number} is named '{}', but read {number} of {} is named '{}'. The two files must hold the two reads of the same pairs, in the same order",
                    pair.1.identifier(),
                    self.forward_path.display(),
                    pair.0.identifier()
                ),
            ));
        }
        check_qualities(&pair.0, number, self.forward_path)?;
        check_qualities(&pair.1, number, self.reverse_path)?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_a_pair_agree_or_differ_in_the_read_number() {
        assert!(names_pair_up(
            "M01:1:000:1:1101:15:13",
            "M01:1:000:1:1101:15:13"
        ));
        assert!(names_pair_up("read7/1", "read7/2"));
        assert!(names_pair_up("read7.1", "read7.3"));
        assert!(names_pair_up("M01:15:13_1", "M01:15:13_2"));
        assert!(!names_pair_up("read7/2", "read7/1"));
        assert!(!names_pair_up("read7/1", "read7/4"));
        assert!(!names_pair_up("read7", "read8"));
        assert!(!names_pair_up("read7", "read71"));
        assert!(!names_pair_up("r1/1", "r2/2"));
        // A number that is not the read number at the end of the name
        // is part of the name: these are reads of two samples, and two
        // reads that follow each other.
        assert!(!names_pair_up("sample1_read5", "sample2_read5"));
        assert!(!names_pair_up("run1:77:5", "run2:77:5"));
        assert!(!names_pair_up("read1", "read2"));
        assert!(!names_pair_up("read11", "read12"));
        assert!(!names_pair_up("1", "2"));
        assert!(!names_pair_up("read7/1", "read8/2"));
        assert!(!names_pair_up("read7/1", "read7/2/"));
    }
}
