//! `table collect`: concatenate tables matched by a glob pattern.

use std::path::Path;

use crate::commands::table::common::check_table;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::path::always_gz;
use crate::io::tsv::{read_tsv, write_tsv_gz};

/// Concatenate all TSV files matching `pattern`, adding a `file` column.
/// The result is gzip-compressed and written to `output` with a `.gz`
/// suffix.
pub fn run(pattern: &str, output: &Path) -> Result<()> {
    info!("Collecting TSV files");
    let files: Vec<String> = glob::glob(pattern)
        .map_err(|e| {
            Error::invalid(format!(
                "'{pattern}' is not a valid file pattern ({e}). Use * for any text, for example 'results/*.tsv.gz', and keep the quotes"
            ))
        })?
        .filter_map(|entry| entry.ok())
        .map(|path| path.to_string_lossy().into_owned())
        .collect();
    info!("Found {} files matching pattern {pattern}", files.len());
    if files.is_empty() {
        return Err(Error::invalid(format!(
            "no file matches '{pattern}'. Put the pattern in quotes and check the folder, for example 'results/*.tsv.gz'"
        )));
    }
    let mut tables: Vec<Frame> = Vec::with_capacity(files.len());
    for file in &files {
        check_table(Path::new(file), "table to collect")?;
        let mut table = read_tsv(Path::new(file))?;
        table.set_column(
            "file",
            Column::from_strings(std::iter::repeat_n(file.as_str(), table.nrows())),
        )?;
        if let Some(first) = tables.first() {
            if first.names() != table.names() {
                return Err(Error::invalid(format!(
                    "{file}: the columns differ from those of the first file ({}), so the tables cannot be put together.\n  first file: {}\n  this file:  {}",
                    files[0],
                    first.names()[..first.ncols() - 1].join(", "),
                    table.names()[..table.ncols() - 1].join(", ")
                )));
            }
        }
        tables.push(table);
    }
    let collected = Frame::vcat(tables)?;
    let output = always_gz(output);
    write_tsv_gz(&output, &collected)?;
    info!(
        "Collected {} rows into {}",
        collected.nrows(),
        output.display()
    );
    Ok(())
}
