//! Data preparation commands.

use std::path::Path;

use crate::error::{Error, Result};
use crate::io::fastq::FastqRecord;
use crate::io::record::same_file;
use crate::pairs::merge::is_quality_line;

pub mod array_index;
pub mod demultiplex;
pub mod merge_pairs;
pub mod pattern;
pub mod wells;

/// `part` of `whole` in per cent; 0 of nothing.
fn percent(part: usize, whole: usize) -> f64 {
    if whole == 0 {
        0.0
    } else {
        100.0 * part as f64 / whole as f64
    }
}

/// Refuse read `number` of the file `path` when its quality line holds
/// a character that stands for no quality.
fn check_qualities(record: &FastqRecord, number: usize, path: &Path) -> Result<()> {
    if is_quality_line(record.quality.as_bytes()) {
        return Ok(());
    }
    Err(Error::parse(
        path,
        format!(
            "read {number}: the quality line holds a character that stands for no quality. Qualities are expected as in files from Illumina instruments since 2011 (characters from '!' on)"
        ),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_share_is_given_in_per_cent() {
        assert_eq!(percent(1, 4), 25.0);
        assert_eq!(percent(3, 3), 100.0);
        assert_eq!(percent(0, 0), 0.0);
    }

    #[test]
    fn two_names_of_one_file_are_the_same_file() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("reads.fastq");
        std::fs::write(&file, "").unwrap();
        std::fs::create_dir(dir.path().join("sub")).unwrap();
        let other_name = dir.path().join("sub").join("..").join("reads.fastq");
        assert!(same_file(&file, &other_name));
        assert!(!same_file(&file, &dir.path().join("sub")));
        // A file that is not there yet is the file its name will lead
        // to: two names of one place in one folder are one file.
        let missing = dir.path().join("missing.fastq");
        assert!(same_file(&missing, &missing.clone()));
        assert!(!same_file(&missing, &file));
        let other_way = dir.path().join("sub").join("..").join("missing.fastq");
        assert!(same_file(&missing, &other_way));
        // What is written under the one name is there under the other.
        std::fs::write(&other_way, "@r").unwrap();
        assert_eq!(std::fs::read_to_string(&missing).unwrap(), "@r");
    }

    #[test]
    fn a_quality_line_with_a_character_that_is_no_quality_is_refused() {
        let record = |quality: &str| FastqRecord {
            description: "read7".to_string(),
            sequence: "ACGT".to_string(),
            quality: quality.to_string(),
        };
        assert!(check_qualities(&record("II#!"), 3, Path::new("reads.fastq")).is_ok());
        assert!(check_qualities(&record("II~I"), 3, Path::new("reads.fastq")).is_ok());
        let refused = check_qualities(&record("II I"), 3, Path::new("reads.fastq"))
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("reads.fastq")
                && refused.contains(
                    "read 3: the quality line holds a character that stands for no quality"
                ),
            "{refused}"
        );
    }
}
