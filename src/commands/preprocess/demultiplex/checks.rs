//! The inputs refused before a read is read: a file of reads given twice,
//! a `--donor-pattern` that keeps no donor, a donor whose name cannot name
//! a file, and rows of the sheet that cannot be told apart.

use std::collections::HashSet;
use std::path::Path;

use fancy_regex::Regex;

use crate::commands::preprocess::same_file;
use crate::commands::preprocess::wells::Well;
use crate::error::{Error, Result};
use crate::io::index_sheet::{
    rows_that_are_their_own_turn, rows_turned_round, turned_round, SheetRow,
};
use crate::logging::{counted, some_of};
use crate::{info, warn};

use super::read_files::not_a_file_name;

/// The files of reads that are given more than once, as problems of the
/// inputs. The reads of a file given twice would be counted twice, and
/// every allele of the plate with them.
pub(super) fn given_twice(files: &[&Path]) -> Result<()> {
    let mut problems = Vec::new();
    for (at, file) in files.iter().enumerate() {
        let first = files
            .iter()
            .take(at)
            .all(|earlier| !same_file(earlier, file));
        let again = files
            .iter()
            .skip(at + 1)
            .any(|later| same_file(later, file));
        if first && again {
            problems.push(format!(
                "{}: this file of reads is given more than once, so every read of it would be counted more than once. Give every file of reads once: the first as READS, the others after --more-reads",
                file.display()
            ));
        }
    }
    if problems.is_empty() {
        Ok(())
    } else {
        Err(Error::Inputs {
            problems,
            misplaced: false,
        })
    }
}

/// A pattern of `--donor-pattern` that is found in no donor of the sheet
/// is refused: the table would be empty. Says how many donors are kept.
pub(super) fn some_donor_is_kept(pattern: &Regex, wells: &[Well], indices: &Path) -> Result<()> {
    let donors: HashSet<&str> = wells.iter().map(|well| well.donor.as_str()).collect();
    let kept: HashSet<&str> = wells
        .iter()
        .filter(|well| well.kept)
        .map(|well| well.donor.as_str())
        .collect();
    if kept.is_empty() {
        return Err(Error::invalid(format!(
            "--donor-pattern: the pattern '{}' is found in the name of none of the {} donors of {}, so no read would be kept. The pattern is a regular expression that is looked for anywhere in the name: 'D1' keeps D1, D10 and AD1; '^D1$' keeps D1 alone. Capital and small letters differ",
            pattern.as_str(),
            donors.len(),
            indices.display()
        )));
    }
    info!(
        "--donor-pattern '{}': {} of the {} donors of the index sheet are kept",
        pattern.as_str(),
        kept.len(),
        donors.len()
    );
    Ok(())
}

/// With `--split` the name of a donor becomes the name of a file: refuse
/// a sheet with a name that cannot be one. A file of reads that has the
/// name of a file per donor is refused with the other names the run
/// writes ([`inputs::check_written`](crate::io::inputs::check_written)).
pub(super) fn donors_can_name_files(sheet: &[SheetRow], indices: &Path) -> Result<()> {
    for (at, row) in sheet.iter().enumerate().filter(|(_, row)| row.is_used()) {
        if let Some(why) = not_a_file_name(&row.donor) {
            return Err(Error::parse(
                indices,
                format!(
                    "row {} of the index sheet: with --split the reads of every donor are written to a file named after the donor, and the name of this donor cannot be the name of a file ({why}). Rename the donor, or leave --split out",
                    at + 1
                ),
            ));
        }
    }
    Ok(())
}

/// Refuse a sheet in which two rows are each other turned round, for
/// reads that start with the forward index of their well
/// ([`rows_turned_round`]). A row that is itself turned round
/// ([`rows_that_are_their_own_turn`]) gives no read to a wrong donor, and
/// a warning says what it does.
pub(super) fn rows_are_told_apart_either_way(sheet: &[SheetRow], indices: &Path) -> Result<()> {
    if let Some((first, second)) = rows_turned_round(sheet) {
        return Err(turned_round(indices, first, second));
    }
    /// Chosen: a row of a plate has 12 wells.
    const NAMED: usize = 12;
    let own_turn: Vec<String> = rows_that_are_their_own_turn(sheet)
        .into_iter()
        .map(|at| (at + 1).to_string())
        .collect();
    if !own_turn.is_empty() {
        warn!(
            "{} of the index sheet {} a reverse index that is the forward index read from its other end (rows {}). If the library holds fragments in both directions, the reads of {} that lie the other way are given to the donor as they lie: they count as reads of the well, but no later step finds an allele in them. In the other wells such reads carry no pair of indices, and the log says how many they are",
            counted(own_turn.len(), "row", "rows"),
            if own_turn.len() == 1 { "has" } else { "have" },
            some_of(&own_turn, NAMED),
            if own_turn.len() == 1 {
                "this well"
            } else {
                "these wells"
            }
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::super::read_files::split_file;
    use super::super::Written;
    use super::*;

    /// The name of a donor becomes the name of a file with `--split`.
    #[test]
    fn a_donor_whose_name_cannot_name_a_file_is_refused() {
        let folder = Written::of(Path::new("demux.tsv")).split;
        assert_eq!(folder, PathBuf::from("demux.tsv.split"));
        assert_eq!(
            split_file(&folder, "D1", true),
            PathBuf::from("demux.tsv.split/D1.fastq")
        );
        let indices = Path::new("indices.tsv");
        let usable = [SheetRow {
            forward_index: "AACG".to_string(),
            reverse_index: "GGTA".to_string(),
            donor: "D1".to_string(),
        }];
        assert!(donors_can_name_files(&usable, indices).is_ok());
        let unusable = [SheetRow {
            forward_index: "AACG".to_string(),
            reverse_index: "GGTA".to_string(),
            donor: "a/b".to_string(),
        }];
        let refused = donors_can_name_files(&unusable, indices)
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("row 1 of the index sheet: with --split"),
            "{refused}"
        );
    }
}
