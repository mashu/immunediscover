//! `table unique`, `table sort`, `table select`, `table count`.
//!
//! Every cell is written as it stands in the table that is read. Two
//! rows are the same, or of one group, when their cells are the same
//! text; only the order of `table sort` reads numbers.
//!
//! The order of what is written is the order of the table: `table
//! unique` and `table count` write the first row of every distinct
//! combination, in the order in which the combinations first stand in
//! the table, however large it is. `table sort` keeps rows that are
//! equal in the columns it sorts by in the order they had.

use std::path::PathBuf;

use super::common::{load, number, require_columns, save_gz};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame, Number, SortKey};
use crate::info;
use crate::logging::counted;

/// What `table unique` is asked for; an option is named in the field of
/// its name.
#[derive(Debug, Clone)]
pub struct UniqueParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The columns whose distinct combinations are written.
    pub columns: Vec<String>,
}

/// What `table sort` is asked for; an option is named in the field of
/// its name.
#[derive(Debug, Clone)]
pub struct SortParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The columns to sort by; the first counts most.
    pub columns: Vec<String>,
    /// Largest first; else smallest first.
    pub descending: bool,
}

/// What `table select` is asked for; an option is named in the field of
/// its name.
#[derive(Debug, Clone)]
pub struct SelectParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The columns to keep, in the order they are written.
    pub columns: Vec<String>,
}

/// What `table count` is asked for; an option is named in the field of
/// its name.
#[derive(Debug, Clone)]
pub struct CountParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The columns whose distinct combinations are the groups.
    pub group_by: Vec<String>,
    /// The other columns to keep, each with the cell of the first row of
    /// the group; `None` keeps them all.
    pub keep_columns: Option<Vec<String>>,
    /// The name of the column with the number of rows of every group.
    pub count_column: String,
}

/// Which rows come first in `table sort`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Order {
    SmallestFirst,
    LargestFirst,
}

impl Order {
    fn of(params: &SortParams) -> Self {
        if params.descending {
            Order::LargestFirst
        } else {
            Order::SmallestFirst
        }
    }

    fn in_words(self) -> &'static str {
        match self {
            Order::SmallestFirst => "smallest first",
            Order::LargestFirst => "largest first",
        }
    }
}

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
/// numbers. A column of whole numbers is ordered as whole numbers, so
/// that two that differ only beyond what a float holds are still told
/// apart. A cell of blanks alone is an empty cell here.
fn order_of(cells: &[Option<String>]) -> Column {
    let read: Option<Vec<Option<Number>>> = cells
        .iter()
        .map(|cell| match cell.as_deref().map(str::trim) {
            None | Some("") => Some(None),
            Some(text) => number(text).map(Some),
        })
        .collect();
    let Some(numbers) = read else {
        return Column::Str(cells.to_vec());
    };
    let whole: Option<Vec<Option<i64>>> = numbers
        .iter()
        .map(|number| match number {
            None => Some(None),
            Some(Number::Whole(whole)) => Some(Some(*whole)),
            Some(Number::Float(_)) => None,
        })
        .collect();
    match whole {
        Some(whole) => Column::Int(whole),
        None => Column::Float(
            numbers
                .iter()
                .map(|number| number.map(Number::as_f64))
                .collect(),
        ),
    }
}

/// The first row of every distinct combination of `columns`, with these
/// columns only, in the order of the table.
pub fn unique(params: &UniqueParams) -> Result<Frame> {
    let (output, columns) = (&params.output, params.columns.as_slice());
    let table = load(&params.input, output)?;
    require_columns(&table, columns)?;
    let distinct = table.select(columns)?.unique();
    let saved = save_gz(output, &distinct)?;
    info!(
        "{} of {} in {}: {}",
        counted(
            distinct.nrows(),
            "distinct combination",
            "distinct combinations"
        ),
        columns.join(", "),
        counted(table.nrows(), "row", "rows"),
        saved.display()
    );
    Ok(distinct)
}

/// The rows in the order of `columns`, the first of which counts most.
/// Rows that are equal in all of them keep the order they had.
pub fn sort(params: &SortParams) -> Result<Frame> {
    let (output, columns) = (&params.output, params.columns.as_slice());
    let order = Order::of(params);
    let table = load(&params.input, output)?;
    require_columns(&table, columns)?;
    let keys: Vec<SortKey> = columns
        .iter()
        .map(|c| SortKey {
            column: c.clone(),
            descending: order == Order::LargestFirst,
        })
        .collect();
    let sorted = table.take(&order_columns(&table, columns)?.sort_permutation(&keys)?);
    let saved = save_gz(output, &sorted)?;
    info!(
        "{} sorted by {}, {}: {}",
        counted(sorted.nrows(), "row", "rows"),
        columns.join(", "),
        order.in_words(),
        saved.display()
    );
    Ok(sorted)
}

/// The table with the `columns` only, in the order they are named.
pub fn select(params: &SelectParams) -> Result<Frame> {
    let (output, columns) = (&params.output, params.columns.as_slice());
    let table = load(&params.input, output)?;
    require_columns(&table, columns)?;
    let selected = table.select(columns)?;
    let saved = save_gz(output, &selected)?;
    info!(
        "{} of {} kept: {}",
        selected.ncols(),
        counted(table.ncols(), "column", "columns"),
        saved.display()
    );
    Ok(selected)
}

/// `table count`: one row for every group, with the number of rows the
/// group has. A group is a distinct combination of the cells of
/// `group_by`; the groups come in the order in which they first stand
/// in the table. The other columns that are kept hold the cell of the
/// first row of the group; `keep_columns = None` keeps them all.
pub fn count(params: &CountParams) -> Result<Frame> {
    let output = &params.output;
    let group_by = params.group_by.as_slice();
    let count_column = params.count_column.as_str();
    let table = load(&params.input, output)?;
    require_columns(&table, group_by)?;
    let keep: Vec<String> = match params.keep_columns.as_deref() {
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
    // The first row of every group: its cells of the grouping columns
    // are those of the group, and its other cells are the ones kept.
    let firsts = table.take(&groups.first_rows());
    let mut grouped = firsts.select(group_by)?;
    grouped.push_column(
        count_column,
        Column::from_ints(groups.iter().map(|rows| rows.len() as i64)),
    )?;
    for column in &keep {
        if !grouped.has_column(column) {
            grouped.push_column(column.as_str(), firsts.column(column)?.clone())?;
        }
    }
    let saved = save_gz(output, &grouped)?;
    info!(
        "{} in {} by {}: {}",
        counted(table.nrows(), "row", "rows"),
        counted(grouped.nrows(), "group", "groups"),
        group_by.join(", "),
        saved.display()
    );
    Ok(grouped)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cells(cells: &[&str]) -> Vec<Option<String>> {
        cells
            .iter()
            .map(|cell| (!cell.is_empty()).then(|| cell.to_string()))
            .collect()
    }

    /// The same definition of a number as `table filter` has: a column
    /// that holds `07` and `+3` is a column of numbers.
    #[test]
    fn a_column_of_numbers_is_ordered_by_its_numbers() {
        assert_eq!(
            order_of(&cells(&["10", "2", "", "07", "+3", " 5 "])),
            Column::Int(vec![Some(10), Some(2), None, Some(7), Some(3), Some(5)])
        );
        assert_eq!(
            order_of(&cells(&["10", "2.5", "1e1"])),
            Column::from_floats([10.0, 2.5, 10.0])
        );
        // Whole numbers beyond what a float tells apart stay apart.
        assert_eq!(
            order_of(&cells(&["9007199254740993", "9007199254740992"])),
            Column::from_ints([9_007_199_254_740_993, 9_007_199_254_740_992])
        );
        // One cell that is no number, and the column is text as it stands.
        let text = cells(&["10", "2", "x"]);
        assert_eq!(order_of(&text), Column::Str(text.clone()));
        let no_float = cells(&["1", "1e400"]);
        assert_eq!(order_of(&no_float), Column::Str(no_float.clone()));
    }
}
