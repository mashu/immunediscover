//! What becomes of a read: given to the donor of its well, or left out
//! and why, as the wells of the sheet and the limits of the run decide.

use std::path::Path;

use crate::commands::preprocess::check_qualities;
use crate::commands::preprocess::pattern::Index;
use crate::commands::preprocess::wells::{well_of, Well};
use crate::error::{Error, Result};
use crate::io::fastq::FastqRecord;
use crate::pairs::expected::{annotation_of, expected_errors};

/// The expected number of errors of a read: from its qualities, or, for
/// a read without qualities, from `ee=` in its name (as `preprocess
/// merge-pairs` writes it). Either way it is the number counted to
/// [`DECIMALS`](crate::pairs::expected::DECIMALS) decimal places
/// ([`crate::pairs::expected`]).
fn expected_errors_of(record: &FastqRecord, number: usize, path: &Path) -> Result<Option<f64>> {
    if record.quality.is_empty() {
        return Ok(annotation_of(record.identifier()));
    }
    check_qualities(record, number, path)?;
    Ok(Some(expected_errors(record.quality.as_bytes())))
}

/// What decides what becomes of a read: the wells of the sheet and the
/// limits of the run.
pub(super) struct Rule<'a> {
    pub(super) wells: &'a [Well],
    pub(super) min_length: usize,
    pub(super) max_expected_errors: Option<f64>,
}

/// What becomes of a read, in the order in which it is decided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Fate<'a> {
    /// The read carries no pair of indices of the sheet.
    NoIndices,
    /// It carries the pair of a donor that was not asked for
    /// (`--donor-pattern`).
    DonorLeftOut,
    /// It is shorter than asked for (`--min-length`).
    TooShort,
    /// It has more expected errors than asked for
    /// (`--max-expected-errors`).
    TooManyErrors,
    /// It is given to the donor of this well; with its expected errors,
    /// where they are known.
    Given {
        well: &'a Well,
        expected_errors: Option<f64>,
    },
}

impl<'a> Rule<'a> {
    /// What becomes of `record`, read `number` of the file `path`, whose
    /// reads carry `array_index` before the forward index of their well
    /// (or none).
    pub(super) fn fate_of(
        &self,
        record: &FastqRecord,
        number: usize,
        path: &Path,
        array_index: Option<&Index>,
    ) -> Result<Fate<'a>> {
        let Some(well) = well_of(self.wells, record.sequence.as_bytes(), array_index) else {
            return Ok(Fate::NoIndices);
        };
        if !well.kept {
            return Ok(Fate::DonorLeftOut);
        }
        if record.sequence.len() < self.min_length {
            return Ok(Fate::TooShort);
        }
        let expected_errors = expected_errors_of(record, number, path)?;
        if let Some(limit) = self.max_expected_errors {
            let Some(expected) = expected_errors else {
                return Err(Error::parse(
                    path,
                    format!(
                        "read {number}: --max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name. Give the reads with their qualities (FASTQ), or merge them with `preprocess merge-pairs` without --plain-names"
                    ),
                ));
            };
            if expected > limit {
                return Ok(Fate::TooManyErrors);
            }
        }
        Ok(Fate::Given {
            well,
            expected_errors,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::of_wells::tests::well;
    use super::*;

    fn record(name: &str, sequence: &str, quality: &str) -> FastqRecord {
        FastqRecord {
            description: name.to_string(),
            sequence: sequence.to_string(),
            quality: quality.to_string(),
        }
    }

    /// What becomes of a read is decided in a fixed order: its indices,
    /// its donor, its length, its expected errors.
    #[test]
    fn what_becomes_of_a_read_follows_from_its_indices_and_the_limits() {
        let wells = [
            well(1, "AACG", "GGTA", "D1", true),
            well(2, "CCAA", "TTGG", "D2", false),
        ];
        let rule = |min_length, max_expected_errors| Rule {
            wells: &wells,
            min_length,
            max_expected_errors,
        };
        fn fate<'a>(rule: &Rule<'a>, read: &FastqRecord) -> Result<Fate<'a>> {
            rule.fate_of(read, 7, Path::new("reads.fastq"), None)
        }
        // 20 bases of quality 40 ('I'): 20 times one error in 10,000.
        let sure = record("r1", "AACGTTTTTTTTTTTTGGTA", &"I".repeat(20));
        assert_eq!(
            fate(&rule(20, Some(0.002)), &sure).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: Some(0.002)
            }
        );
        assert_eq!(fate(&rule(21, None), &sure).unwrap(), Fate::TooShort);
        assert_eq!(
            fate(&rule(0, Some(0.0019)), &sure).unwrap(),
            Fate::TooManyErrors
        );
        // The donor of well 2 was not asked for, whatever the read is like.
        let other = record("r2", "CCAATTGG", "########");
        assert_eq!(
            fate(&rule(200, Some(0.0)), &other).unwrap(),
            Fate::DonorLeftOut
        );
        // No pair of indices, whatever else is wrong with the read.
        let stray = record("r3", "AACGTTTT", "II II II");
        assert_eq!(
            fate(&rule(200, Some(0.0)), &stray).unwrap(),
            Fate::NoIndices
        );

        // Without qualities the expected errors are those of the name.
        let named = record("r4;ee=0.5;", "AACGTTTTGGTA", "");
        assert_eq!(
            fate(&rule(0, Some(0.5)), &named).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: Some(0.5)
            }
        );
        assert_eq!(
            fate(&rule(0, Some(0.4999)), &named).unwrap(),
            Fate::TooManyErrors
        );
        let plain = record("r5", "AACGTTTTGGTA", "");
        assert_eq!(
            fate(&rule(0, None), &plain).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: None
            }
        );
        let refused = fate(&rule(0, Some(1.0)), &plain).unwrap_err().to_string();
        assert!(
            refused.contains("reads.fastq")
                && refused.contains("read 7: --max-expected-errors needs the expected errors"),
            "{refused}"
        );
        // A character that stands for no quality, in a read that is kept.
        let damaged = record("r6", "AACGTTTTGGTA", "IIII IIIIIII");
        let refused = fate(&rule(0, None), &damaged).unwrap_err().to_string();
        assert!(
            refused
                .contains("read 7: the quality line holds a character that stands for no quality"),
            "{refused}"
        );
    }
}
