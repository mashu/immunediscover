//! The table of flanks: the sequences of the search database as they
//! are stored in the work folder, and read again by a later run.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use super::{Source, Subject};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress;
use crate::io::tsv::{read_work_table, write_work_table, ReadOptions, WriteOptions};
use crate::seq::Allele;

/// Write the search database (FASTA) and the table of its flanks.
pub fn save_subjects(
    subjects: &[Subject],
    db: &[Allele],
    fasta: &Path,
    table: &Path,
) -> Result<()> {
    let sequence_of: HashMap<&str, &str> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    let mut out = compress::create_work_file(fasta, false)?;
    for subject in subjects {
        let allele = sequence_of.get(subject.allele.as_str()).ok_or_else(|| {
            Error::invalid(format!(
                "The allele '{}' has flanks but is not among the known alleles",
                subject.allele
            ))
        })?;
        writeln!(out, ">{}\n{}", subject.name, subject.sequence(allele))
            .map_err(|e| Error::io(fasta, e))?;
    }
    out.finish()?;
    write_subjects(table, subjects)
}

/// Write the table of flanks: one row per sequence of the search
/// database.
pub fn write_subjects(path: &Path, subjects: &[Subject]) -> Result<()> {
    let table = Frame::from_columns([
        (
            "name",
            Column::from_strings(subjects.iter().map(|s| s.name.as_str())),
        ),
        (
            "allele",
            Column::from_strings(subjects.iter().map(|s| s.allele.as_str())),
        ),
        (
            "prefix",
            Column::from_strings(subjects.iter().map(|s| s.prefix.as_str())),
        ),
        (
            "suffix",
            Column::from_strings(subjects.iter().map(|s| s.suffix.as_str())),
        ),
        (
            "reads",
            Column::from_ints(subjects.iter().map(|s| i64::from(s.reads))),
        ),
        (
            "source",
            Column::from_strings(subjects.iter().map(|s| s.source.word())),
        ),
    ])?;
    write_work_table(path, &table, WriteOptions::tsv())
}

/// Read a table of flanks.
pub fn load_subjects(path: &Path) -> Result<Vec<Subject>> {
    let options = ReadOptions::tsv()
        .text_column("name")
        .text_column("allele")
        .text_column("prefix")
        .text_column("suffix")
        .text_column("source");
    let table = read_work_table(path, &options)?;
    let text = |column: &str, row: usize| -> Result<String> {
        let value = table.value(row, column)?;
        Ok(if value.is_missing() {
            String::new()
        } else {
            value.text()
        })
    };
    let reads = table.ints("reads")?;
    let mut subjects = Vec::with_capacity(table.nrows());
    for (row, reads) in reads.iter().enumerate() {
        let source = text("source", row)?;
        subjects.push(Subject {
            name: text("name", row)?,
            allele: text("allele", row)?,
            prefix: text("prefix", row)?,
            suffix: text("suffix", row)?,
            reads: reads.unwrap_or(0).max(0) as u32,
            source: Source::of_word(&source).ok_or_else(|| {
                Error::parse(
                    path,
                    format!(
                        "the table of flanks names a source that is not known: '{source}'. Run again with --ignore-cache to write the table anew"
                    ),
                )
            })?,
        });
    }
    Ok(subjects)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_of_flanks_is_read_as_it_was_written() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.flanks.tsv");
        let subjects = vec![
            Subject {
                name: "A*01.f1".into(),
                allele: "A*01".into(),
                prefix: "ACG".into(),
                suffix: String::new(),
                reads: 12,
                source: Source::Reads,
            },
            Subject {
                name: "007.f1".into(),
                allele: "007".into(),
                prefix: String::new(),
                suffix: "TTT".into(),
                reads: 0,
                source: Source::Relative,
            },
        ];
        write_subjects(&path, &subjects).unwrap();
        assert_eq!(load_subjects(&path).unwrap(), subjects);
    }
}
