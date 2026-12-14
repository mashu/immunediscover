//! `table unique`, `table sort`, `table select`, `table count`.
//!
//! Every cell is written as it stands in the table that is read. Two
//! rows are the same, or of one group, when their cells are the same
//! text; only the order of `table sort` reads numbers.

use std::path::Path;

use super::common::{load, number, require_columns, save_gz};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame, SortKey};
use crate::info;

/// The columns a table is sorted by, each as what its cells are: a
/// column in which every filled cell is a number is put in the order of
/// its numbers (2 before 10), any other column in the order of its text.
/// Only the order is taken from them.
fn order_columns(table: &Frame, columns: &[String]) -> Result<Frame> {
    let mut by = Frame::new();
    for name in columns {
        if !by.has_column(name) {
            by.push_column(name.as_str(), order_of(table.strs(name)?))?;
        }
    }
    Ok(by)
}

/// What the rows are ordered by in one column. A cell is a number here
/// when `table filter` compares it as one ([`number`]): `07` is seven
/// and `+3` three, so a column that holds them is still a column of
/// numbers. Whole numbers are compared as whole numbers, so that two
/// that differ only beyond what a float holds are still told apart.
fn order_of(cells: &[Option<String>]) -> Column {
    fn filled(cell: &Option<String>) -> Option<&str> {
        cell.as_deref()
            .map(str::trim)
            .filter(|text| !text.is_empty())
    }
    let whole: Option<Vec<Option<i64>>> = cells
        .iter()
        .map(|cell| match filled(cell) {
            None => Some(None),
            Some(text) => text.parse().ok().map(Some),
        })
        .collect();
    if let Some(whole) = whole {
        return Column::Int(whole);
    }
    let numbers: Option<Vec<Option<f64>>> = cells
        .iter()
        .map(|cell| match filled(cell) {
            None => Some(None),
            Some(text) => number(text).map(Some),
        })
        .collect();
    match numbers {
        Some(numbers) => Column::Float(numbers),
        None => Column::Str(cells.to_vec()),
    }
}

/// Distinct rows over `columns` (only those columns are kept).
pub fn unique(input: &Path, output: &Path, columns: &[String]) -> Result<Frame> {
    let table = load(input, output)?;
    require_columns(&table, columns)?;
    let distinct = table.select(columns)?.unique();
    info!(
        "Unique rows: {} (removed {} duplicates)",
        distinct.nrows(),
        table.nrows() - distinct.nrows()
    );
    save_gz(output, &distinct)?;
    Ok(distinct)
}

/// Stable sort by `columns`, all ascending or all descending.
pub fn sort(input: &Path, output: &Path, columns: &[String], descending: bool) -> Result<Frame> {
    let table = load(input, output)?;
    require_columns(&table, columns)?;
    let keys: Vec<SortKey> = columns
        .iter()
        .map(|c| SortKey {
            column: c.clone(),
            descending,
        })
        .collect();
    let sorted = table.take(&order_columns(&table, columns)?.sort_permutation(&keys)?);
    info!(
        "Sorted {} rows by {columns:?} ({})",
        sorted.nrows(),
        if descending { "desc" } else { "asc" }
    );
    save_gz(output, &sorted)?;
    Ok(sorted)
}

/// Projection onto `columns`.
pub fn select(input: &Path, output: &Path, columns: &[String]) -> Result<Frame> {
    let table = load(input, output)?;
    require_columns(&table, columns)?;
    let selected = table.select(columns)?;
    info!(
        "Selected {} columns from {}",
        selected.ncols(),
        table.ncols()
    );
    save_gz(output, &selected)?;
    Ok(selected)
}

/// Count rows per group; additional columns carry the group's first value.
///
/// `keep_columns = None` keeps every non-group column.
pub fn aggregate(
    input: &Path,
    output: &Path,
    group_by: &[String],
    keep_columns: Option<&[String]>,
    count_column: &str,
) -> Result<Frame> {
    let table = load(input, output)?;
    require_columns(&table, group_by)?;
    let keep: Vec<String> = match keep_columns {
        Some(columns) => {
            require_columns(&table, columns)?;
            columns.to_vec()
        }
        None => table
            .names()
            .iter()
            .filter(|n| !group_by.contains(n))
            .cloned()
            .collect(),
    };

    // The new column must not take the name of a column that is kept:
    // the column of the table would be gone, and the numbers under its
    // name would be other numbers.
    if group_by
        .iter()
        .chain(&keep)
        .any(|name| name == count_column)
    {
        return Err(Error::invalid(format!(
            "the table already has a column '{count_column}', so the number of rows of every group cannot be written under this name. Give the new column another name with --count-column (for example --count-column rows), or name the columns to keep with --keep-columns and leave '{count_column}' out"
        )));
    }

    let groups = table.group_by(group_by)?;
    let first_rows = groups.first_rows();
    let mut grouped = table.take(&first_rows).select(group_by)?;
    grouped.push_column(
        count_column,
        Column::from_ints(groups.iter().map(|rows| rows.len() as i64)),
    )?;

    let carried: Vec<&String> = keep.iter().filter(|c| !grouped.has_column(c)).collect();
    if !carried.is_empty() {
        // Each kept column takes the value of the group's first row; groups
        // with missing keys are groups like any other.
        let firsts = table.take(&first_rows);
        for column in carried {
            if !grouped.has_column(column) {
                grouped.push_column(column.as_str(), firsts.column(column)?.clone())?;
            }
        }
    }
    info!(
        "Aggregated from {} rows to {} unique groups",
        table.nrows(),
        grouped.nrows()
    );
    save_gz(output, &grouped)?;
    Ok(grouped)
}
