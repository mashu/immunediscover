//! `table outer-join` / `table left-join`.
//!
//! Keys are compared as the text that stands in the two files, and every
//! cell is written as it was read. How many rows found no partner is
//! said, because nothing else tells why cells of the other table are
//! empty; so is the name a column of the second table is given when the
//! first table has a column of its name.

use std::collections::HashSet;
use std::path::PathBuf;

use super::common::{read_cells, result_path, save_gz};
use crate::error::Result;
use crate::frame::{join, Frame, JoinKind, Key};
use crate::io::inputs::{self, Input};
use crate::{info, warn};

#[derive(Debug, Clone)]
pub struct JoinParams {
    pub left: PathBuf,
    pub right: PathBuf,
    pub output: PathBuf,
    pub kind: JoinKind,
    pub left_keys: Vec<String>,
    /// Defaults to `left_keys`.
    pub right_keys: Option<Vec<String>>,
    /// Prefix (joined with `_`) for non-key columns of the left table.
    pub left_prefix: Option<String>,
    pub right_prefix: Option<String>,
    /// Columns to keep from the left table before joining.
    pub left_select: Option<Vec<String>>,
    pub right_select: Option<Vec<String>>,
}

fn selected(table: Frame, side: &str, select: &Option<Vec<String>>) -> Result<Frame> {
    match select {
        Some(columns) => {
            info!("Selecting columns from {side} file: {columns:?}");
            table.select(columns)
        }
        None => Ok(table),
    }
}

/// How many rows of `table` have no row with the same keys in `other`.
fn rows_alone(
    table: &Frame,
    keys: &[String],
    other: &Frame,
    other_keys: &[String],
) -> Result<usize> {
    let at = table.indices_of(keys)?;
    let other_at = other.indices_of(other_keys)?;
    let there: HashSet<Vec<Key<'_>>> = (0..other.nrows())
        .map(|row| other.row_key(row, &other_at))
        .collect();
    Ok((0..table.nrows())
        .filter(|row| !there.contains(&table.row_key(*row, &at)))
        .count())
}

fn add_prefix(table: &mut Frame, keys: &[String], prefix: &Option<String>) -> Result<()> {
    let Some(prefix) = prefix.as_deref().filter(|p| !p.is_empty()) else {
        return Ok(());
    };
    for name in table.names().to_vec() {
        if !keys.contains(&name) {
            table.rename(&name, format!("{prefix}_{name}"))?;
        }
    }
    Ok(())
}

/// Join two TSV files and write the result.
pub fn run(params: &JoinParams) -> Result<Frame> {
    inputs::check(&[
        Input::table(&params.left, "left table").may_be_empty(),
        Input::table(&params.right, "right table").may_be_empty(),
    ])?;
    result_path(&params.output, &[&params.left, &params.right])?;
    info!("Performing {} join", params.kind.label());
    let right_keys = params
        .right_keys
        .clone()
        .unwrap_or_else(|| params.left_keys.clone());
    // Every cell is the text that stands in its file: two rows have the
    // same keys when the text of their key cells is the same, whatever
    // the cells look like, and no cell is rewritten.
    info!("Loading left file: {}", params.left.display());
    let left = read_cells(&params.left)?;
    info!("Loading right file: {}", params.right.display());
    let right = read_cells(&params.right)?;
    let mut left = selected(left, "left", &params.left_select)?;
    let mut right = selected(right, "right", &params.right_select)?;
    info!("Left file: {} rows, {} columns", left.nrows(), left.ncols());
    info!(
        "Right file: {} rows, {} columns",
        right.nrows(),
        right.ncols()
    );
    info!(
        "Join keys - Left: {:?}, Right: {right_keys:?}",
        params.left_keys
    );

    add_prefix(&mut left, &params.left_keys, &params.left_prefix)?;
    add_prefix(&mut right, &right_keys, &params.right_prefix)?;
    let result = join(&left, &right, &params.left_keys, &right_keys, params.kind)?;
    // A column of the right table that has the name of a column of the
    // left one is given another name, and which one is said: nothing
    // else tells which of the two columns is whose.
    let from_right: Vec<&String> = right
        .names()
        .iter()
        .filter(|name| !right_keys.contains(name))
        .collect();
    let given = &result.names()[result.ncols() - from_right.len()..];
    let renamed: Vec<String> = from_right
        .iter()
        .zip(given)
        .filter(|(was, now)| was.as_str() != now.as_str())
        .map(|(was, now)| format!("{was} is {now}"))
        .collect();
    if !renamed.is_empty() {
        info!(
            "Both tables have a column of the same name: in the result, the column of the right table has another name ({}). --left-prefix and --right-prefix give the columns of each table names of your choice",
            renamed.join(", ")
        );
    }
    // Rows without a partner are said: their cells of the other table
    // are empty, and nothing else would tell why.
    let left_alone = rows_alone(&left, &params.left_keys, &right, &right_keys)?;
    let right_alone = rows_alone(&right, &right_keys, &left, &params.left_keys)?;
    info!(
        "{} of {} rows of the left table have no row with the same keys in the right table; {} of {} rows of the right table have none in the left table{}",
        left_alone,
        left.nrows(),
        right_alone,
        right.nrows(),
        match params.kind {
            JoinKind::Left => " and are left out",
            JoinKind::Outer => "",
        }
    );
    if left.nrows() > 0 && right.nrows() > 0 && left_alone == left.nrows() {
        warn!(
            "No row of the left table has a row with the same keys in the right table: nothing was joined. Check that the key columns hold the same names in both tables, written the same way"
        );
    }
    info!(
        "Result: {} rows, {} columns",
        result.nrows(),
        result.ncols()
    );
    let output = save_gz(&params.output, &result)?;
    info!("Output saved to: {}", output.display());
    Ok(result)
}
