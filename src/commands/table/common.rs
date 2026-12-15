//! Helpers shared by the table utilities.
//!
//! A table command passes cells on: it writes every cell as the text
//! that stands in the file it read. `1.50` stays `1.50`, and two cells
//! are the same when their text is the same. Numbers are read only where
//! a command asks for them: the order of `table sort`, the comparison of
//! `table filter`.

use std::path::{Path, PathBuf};

use fancy_regex::Regex;

use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_table, write_tsv_gz, ReadOptions};

/// The number a cell stands for, where a command reads numbers. The
/// order of `table sort` and the comparison of `table filter` read a
/// cell alike: `7`, `07`, `+7`, `7.0` and `7e0` are all seven, and
/// spaces around a number do not count. `None` for a cell that is no
/// number. (What a cell is when a table is typed is another question:
/// there `07` is a name, because it must be written back as `07`. Here
/// no cell is rewritten, so nothing is lost by reading it.)
pub fn number(cell: &str) -> Option<f64> {
    cell.trim().parse().ok()
}

/// Split a comma-separated option value.
pub fn split_list(list: &str) -> Vec<String> {
    list.split(',').map(str::to_string).collect()
}

/// Check that `path` is a table before it is read; `role` says what the
/// table is for. A table without rows is accepted.
pub fn check_table(path: &Path, role: &str) -> Result<()> {
    inputs::check(&[Input::table(path, role).may_be_empty()])
}

/// The file a table command writes for the result named `output`: `.gz`
/// is added to the name. It is refused before any work starts when it
/// cannot be written, or is one of the files that are read.
pub fn result_path(output: &Path, inputs: &[&Path]) -> Result<PathBuf> {
    let written = always_gz(output);
    check_result(&written, inputs)?;
    Ok(written)
}

/// Check that the file `written` can take a result: it is no folder, its
/// folder is there, and it is none of the files that are read. The file
/// that is written counts, not the name that was given: `t.tsv` names
/// the result `t.tsv.gz`, which may be the table that is read.
pub fn check_result(written: &Path, inputs: &[&Path]) -> Result<()> {
    let problem = |text: String| Error::Inputs {
        problems: vec![format!("{} (output): {text}", written.display())],
        misplaced: false,
    };
    if written.is_dir() {
        return Err(problem(
            "this is a folder; give the name of the file to write".to_string(),
        ));
    }
    let folder = match written.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    };
    if !folder.is_dir() {
        return Err(problem(format!(
            "the folder {} does not exist; create it first",
            folder.display()
        )));
    }
    if inputs.iter().any(|input| same_file(input, written)) {
        return Err(problem(
            "this is also an input file and would be overwritten; choose another name".to_string(),
        ));
    }
    // The run hears of the file it writes: its log is not written there.
    inputs::check_written(written)
}

/// Whether two names stand for one file.
pub fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => a == b,
    }
}

/// Check the table `path` and the result named `output` of a command,
/// before its first message.
pub fn check(path: &Path, output: &Path) -> Result<()> {
    check_table(path, "table")?;
    result_path(output, &[path]).map(|_| ())
}

/// Read a table with every cell as the text that stands in the file.
pub fn read_cells(path: &Path) -> Result<Frame> {
    read_table(path, &ReadOptions::tsv().all_text())
}

/// Load the table `path` of a command that writes its result to
/// `output`, logging its shape. Both are checked first. Every cell is
/// the text that stands in the file.
pub fn load(path: &Path, output: &Path) -> Result<Frame> {
    check(path, output)?;
    info!("Loading input file: {}", path.display());
    let table = read_cells(path)?;
    info!(
        "Input file: {} rows, {} columns",
        table.nrows(),
        table.ncols()
    );
    Ok(table)
}

/// Fail early with the list of available columns.
pub fn require_columns(table: &Frame, columns: &[String]) -> Result<()> {
    columns
        .iter()
        .try_for_each(|c| table.index_of(c).map(|_| ()))
}

/// Write gzip-compressed, adding `.gz` to the name when missing.
pub fn save_gz(path: &Path, table: &Frame) -> Result<PathBuf> {
    let output = always_gz(path);
    write_tsv_gz(&output, table)?;
    Ok(output)
}

/// Compile a user-supplied regular expression.
pub fn regex(pattern: &str) -> Result<Regex> {
    Regex::new(pattern).map_err(|e| Error::Regex {
        pattern: pattern.to_string(),
        message: e.to_string(),
    })
}

/// `occursin(regex, text)`.
pub fn is_match(regex: &Regex, text: &str) -> bool {
    regex.is_match(text).unwrap_or(false)
}

/// `replace(text, regex => "")`: delete every match.
pub fn remove_matches(regex: &Regex, text: &str) -> String {
    regex.replace_all(text, "").into_owned()
}
