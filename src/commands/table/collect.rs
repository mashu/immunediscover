//! `table collect`: put the tables that a pattern names one under the
//! other.
//!
//! The result is never one of the tables that are read. A pattern like
//! `*.tsv.gz` also names the result of an earlier run in the same folder:
//! that file is left out, so that a second run gives what the first gave.
//! What a run leaves beside its results (a file still being written, the
//! record of a run) is no table to collect either.
//!
//! Every cell is passed on as the text that stands in its file: a column
//! that holds numbers in one table and names in another is put together
//! without a cell being rewritten. The tables are read and written piece
//! by piece and never held.

use std::path::{Path, PathBuf};

use crate::commands::table::common::{check_table, same_file};
use crate::error::{describe_io, Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::inputs;
use crate::io::path::always_gz;
use crate::io::record;
use crate::io::tsv::{column_names, for_each_piece, ReadOptions, TablePieces, WriteOptions};
use crate::logging::counted;

/// What `table collect` is asked for.
#[derive(Debug, Clone)]
pub struct CollectParams {
    /// Which files to take, with `*` for any text: for example
    /// `plates/*.tsv.gz`.
    pub pattern: String,
    /// Where the tables are written, one under the other; `.gz` is added
    /// to the name when it is missing.
    pub output: PathBuf,
}

/// The column that says where a row came from.
const FILE: &str = "file";

/// The ending of a file that is still being written.
const PART: &str = ".part";

/// Whether the name is one that a run gives to what it leaves beside its
/// results: such a file is never a table to collect.
fn beside_a_result(path: &Path) -> bool {
    let name = path.to_string_lossy();
    name.ends_with(PART) || name.ends_with(record::ENDING) || name.ends_with(record::LOCK_ENDING)
}

/// The files the pattern names, in the order of their names.
///
/// A folder that cannot be read while the files are looked for stops the
/// command: the tables in it would be missing from the result, and a
/// table put together of some of the files looks like one of all.
fn matching(pattern: &str) -> Result<Vec<PathBuf>> {
    let found = glob::glob(pattern).map_err(|e| {
        Error::settings(format!(
            "'{pattern}' is not a valid file pattern ({e}). Use * for any text, for example 'results/*.tsv.gz', and keep the quotes"
        ))
    })?;
    found
        .map(|entry| {
            entry.map_err(|unread| {
                Error::parse(
                    unread.path(),
                    format!(
                        "this cannot be read ({}), so the files that the pattern '{pattern}' names there are not known, and nothing was collected. Make it readable, or give a pattern that does not lead there",
                        describe_io(unread.error())
                    ),
                )
            })
        })
        .collect()
}

/// Whether the table has the column that this command adds: it is a
/// table that was collected before. An error says why the file cannot be
/// read as a table.
fn was_collected(path: &Path) -> Result<bool> {
    Ok(column_names(path)?.iter().any(|name| name == FILE))
}

/// The refusal of a result that is also one of the tables the pattern
/// names, and is not the result of an earlier run; `why` says what it is
/// instead.
fn would_be_written_over(written: &Path, pattern: &str, why: &str) -> Error {
    Error::Inputs {
        problems: vec![format!(
            "{} (output): the pattern '{pattern}' also names this file, and {why}: it would be read and then written over. Choose another name for the result, or a pattern that does not name it",
            written.display()
        )],
        misplaced: false,
    }
}

/// Put all tables that `pattern` names one under the other, with a
/// column `file` that says where a row came from. The result is
/// gzip-compressed and written to `output`, with `.gz` added to the name
/// when it is missing.
pub fn run(params: &CollectParams) -> Result<()> {
    let (pattern, output) = (params.pattern.as_str(), params.output.as_path());
    let written = always_gz(output);
    let found = matching(pattern)?;
    // What is not collected, and why.
    let mut files: Vec<PathBuf> = Vec::new();
    let mut left_out: Vec<String> = Vec::new();
    for file in found {
        if same_file(&file, &written) {
            match was_collected(&file) {
                Ok(true) => {}
                Ok(false) => {
                    return Err(would_be_written_over(
                        &written,
                        pattern,
                        "it is not a table written by `table collect`",
                    ))
                }
                Err(unread) => {
                    return Err(would_be_written_over(
                        &written,
                        pattern,
                        &format!(
                            "it cannot be read as a table written by `table collect` ({unread})"
                        ),
                    ))
                }
            }
            left_out.push(format!(
                "{}: this is the result of an earlier run, which is written anew",
                file.display()
            ));
        } else if beside_a_result(&file) {
            left_out.push(format!(
                "{}: a run left this file beside its result; it is no table to collect",
                file.display()
            ));
        } else {
            files.push(file);
        }
    }
    if files.is_empty() {
        return Err(Error::invalid(if left_out.is_empty() {
            format!(
                "no file matches '{pattern}'. Put the pattern in quotes and check the folder, for example 'results/*.tsv.gz'"
            )
        } else {
            format!(
                "no file to collect matches '{pattern}': it names only what is left out ({}). Put the pattern in quotes and check the folder, for example 'results/*.tsv.gz'",
                left_out.join("; ")
            )
        }));
    }
    for file in &files {
        check_table(file, "table to collect")?;
    }
    // The columns of every table, before anything is written.
    let mut first: Option<(&Path, Vec<String>)> = None;
    for file in &files {
        let names = column_names(file)?;
        if names.iter().any(|name| name == FILE) {
            return Err(Error::parse(
                file,
                format!(
                    "the table already has a column '{FILE}', the column this command adds to say where a row came from: it seems to be a table that was collected before. Collect the tables it was made of, give the pattern so that it does not name this file, or leave the column out first (`table select`)"
                ),
            ));
        }
        match &first {
            None => first = Some((file, names)),
            Some((first_file, columns)) if names != *columns => {
                return Err(Error::invalid(format!(
                    "{}: the columns differ from those of the first file ({}), so the tables cannot be put together.\n  first file: {}\n  this file:  {}",
                    file.display(),
                    first_file.display(),
                    columns.join(", "),
                    names.join(", ")
                )));
            }
            Some(_) => {}
        }
    }
    let columns = first.map(|(_, columns)| columns).unwrap_or_default();
    let read: Vec<&Path> = files.iter().map(PathBuf::as_path).collect();
    inputs::check_output_gz(output, &read)?;

    info!(
        "The pattern '{pattern}' names {} to collect",
        counted(files.len(), "table", "tables")
    );
    for file in &left_out {
        info!("Left out {file}");
    }
    // Every cell is passed on as the text that stands in its file, piece
    // by piece: the tables are never held, and no cell is rewritten.
    let piece_of = |cells: Vec<Vec<Option<String>>>, name: &str| -> Result<Frame> {
        let rows = cells.first().map_or(0, Vec::len);
        let mut piece = Frame::from_columns(
            columns
                .iter()
                .cloned()
                .zip(cells.into_iter().map(Column::Str)),
        )?;
        piece.push_column(FILE, Column::from_strings(std::iter::repeat_n(name, rows)))?;
        Ok(piece)
    };
    let mut collected = TablePieces::create(&written, WriteOptions::tsv_gz())?;
    let mut rows = 0usize;
    for file in &files {
        let name = file.to_string_lossy();
        for_each_piece(file, &ReadOptions::tsv(), |names, cells| {
            if names != columns.as_slice() {
                return Err(Error::parse(
                    file,
                    "the first line of the file is no longer the one that was read when the columns of the tables were compared: the file was changed while it was collected. Run the command again when the file is complete",
                ));
            }
            rows += cells.first().map_or(0, Vec::len);
            collected.write(&piece_of(cells, &name)?)
        })?;
    }
    if rows == 0 {
        // No table has a row: the result has the columns and no row.
        collected.write(&piece_of(vec![Vec::new(); columns.len()], "")?)?;
    }
    collected.finish()?;
    info!(
        "Collected {} into {}",
        counted(rows, "row", "rows"),
        written.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_a_run_leaves_beside_a_result_is_no_table() {
        for name in [
            "all.tsv.gz.part",
            "plates/x.tsv.part",
            "all.tsv.run.tsv",
            "all.tsv.gz.lock",
        ] {
            assert!(beside_a_result(Path::new(name)), "{name}");
        }
        for name in ["all.tsv.gz", "part.tsv", "run.tsv", "x.partial.tsv"] {
            assert!(!beside_a_result(Path::new(name)), "{name}");
        }
    }
}
