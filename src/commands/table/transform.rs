//! `table transform`: rewrite the cells of a column with a pattern and
//! a replacement.
//!
//! Every place of a cell where the pattern is found is rewritten, from
//! left to right, as every program does that replaces by pattern; what
//! stands between the matches stays. An empty cell is the empty text,
//! which a pattern such as `^$` finds.

use std::path::PathBuf;

use fancy_regex::Captures;

use super::common::{load, save_gz, Pattern};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::logging::counted;

/// What becomes of one cell.
#[derive(Debug, PartialEq, Eq)]
struct Rewritten {
    /// The cell with every match replaced.
    cell: String,
    /// What the brackets of the pattern enclosed, of every match in the
    /// order of the cell: the text for `--new-column`.
    parts: String,
}

/// Rewrite one cell: every match of `pattern` is replaced by
/// `replacement`, in which `\1`, `\2`, ... stand for the parts of the
/// match that the brackets of the pattern enclose. A cell without a
/// match stays as it is.
fn rewrite(
    pattern: &Pattern,
    cell: &str,
    replacement: &str,
    place: &dyn Fn() -> String,
) -> Result<Rewritten> {
    let groups = pattern.groups();
    let mut parts = String::new();
    let part = |found: &Captures<'_>, group: usize| -> String {
        found
            .get(group)
            .map_or_else(String::new, |part| part.as_str().to_string())
    };
    let cell = pattern.replaced_in(cell, place, |found| {
        for group in 1..=groups {
            parts.push_str(&part(found, group));
        }
        expand(replacement, groups, |group| part(found, group))
    })?;
    Ok(Rewritten { cell, parts })
}

/// The replacement with every `\1`, `\2`, ... put in place: the number
/// after a backslash is read as far as it names a group of the pattern
/// (`\10` is group 10 when there are ten groups, else group 1 followed by
/// `0`). The replacement is read once from left to right, so the text of
/// a group is never read as a reference itself. A backslash that names
/// no group stays as it is.
fn expand(replacement: &str, groups: usize, text_of: impl Fn(usize) -> String) -> String {
    let mut out = String::with_capacity(replacement.len());
    let mut rest = replacement;
    while let Some((before, after)) = rest.split_once('\\') {
        out.push_str(before);
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        // The longest number that names a group.
        let named = (1..=digits).rev().find_map(|length| {
            let (number, rest) = after.split_at_checked(length)?;
            match number.parse::<usize>() {
                Ok(group) if (1..=groups).contains(&group) => Some((group, rest)),
                _ => None,
            }
        });
        match named {
            Some((group, after_the_number)) => {
                out.push_str(&text_of(group));
                rest = after_the_number;
            }
            None => {
                out.push('\\');
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// What `table transform` is asked for; an option is named in the field
/// of its name.
#[derive(Debug, Clone)]
pub struct TransformParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The column to rewrite (`--column`).
    pub column: String,
    /// What to look for (`--pattern`).
    pub pattern: String,
    /// What to put in the place of every match (`--replacement`).
    pub replacement: String,
    /// The column that takes the bracketed parts (`--new-column`).
    pub new_column: Option<String>,
}

/// Rewrite the column of `input` and write the table to `output`.
pub fn run(params: &TransformParams) -> Result<Frame> {
    let output = &params.output;
    let mut table = load(&params.input, output)?;
    let column = params.column.as_str();
    let pattern = Pattern::new(&params.pattern)?;
    if let Some(name) = params.new_column.as_deref() {
        if table.has_column(name) {
            return Err(Error::invalid(format!(
                "--new-column: the table already has a column '{name}', and it would be written over. Give the new column a name the table does not have"
            )));
        }
        if pattern.groups() == 0 {
            return Err(Error::invalid(format!(
                "--new-column: the column '{name}' takes the parts of a match that stand in brackets in the pattern, and the pattern '{}' has no brackets. Put brackets around what the column is to hold, for example '_(\\d+)', or leave --new-column out",
                pattern.as_str()
            )));
        }
    }
    let cells = table.strs(column)?;
    let mut rewritten: Vec<Option<String>> = Vec::with_capacity(cells.len());
    let mut parts: Vec<Option<String>> = Vec::with_capacity(cells.len());
    let mut changed = 0usize;
    for (row, cell) in cells.iter().enumerate() {
        let before = cell.as_deref().unwrap_or("");
        let after = rewrite(&pattern, before, &params.replacement, &|| {
            format!("{}, column '{column}'", table.place_of(row))
        })?;
        changed += usize::from(after.cell != before);
        // A cell that is left without a character is an empty cell.
        rewritten.push(Some(after.cell).filter(|cell| !cell.is_empty()));
        parts.push(Some(after.parts).filter(|parts| !parts.is_empty()));
    }
    table.set_column(column, Column::Str(rewritten))?;
    if let Some(name) = params.new_column.as_deref() {
        table.set_column(name, Column::Str(parts))?;
    }
    let saved = save_gz(output, &table)?;
    info!(
        "{changed} of {} in the column '{column}' rewritten: {}",
        counted(table.nrows(), "cell", "cells"),
        saved.display()
    );
    if let Some(name) = params.new_column.as_deref() {
        info!(
            "The column '{name}' holds the bracketed parts of every match of the pattern {}",
            pattern.as_str()
        );
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rewritten(pattern: &str, cell: &str, replacement: &str) -> (String, String) {
        let pattern = Pattern::new(pattern).unwrap();
        let after = rewrite(&pattern, cell, replacement, &String::new).unwrap();
        (after.cell, after.parts)
    }

    /// A replace command replaces wherever the pattern is found: both
    /// underscores of `Donor_1_a`, not the first alone.
    #[test]
    fn every_match_of_a_cell_is_replaced() {
        assert_eq!(rewritten("_", "Donor_1_a", "-").0, "Donor-1-a");
        assert_eq!(rewritten("a", "banana", "o").0, "bonono");
        // What stands between the matches stays, and so does a cell
        // without a match.
        assert_eq!(
            rewritten(r"(\d+)", "ID_123_x_45", r"<\1>").0,
            "ID_<123>_x_<45>"
        );
        assert_eq!(
            rewritten(r"(\d+)", "none", r"\1"),
            ("none".into(), String::new())
        );
        // A pattern tied to the start or the end of the cell is found
        // there once.
        assert_eq!(rewritten("^Donor_", "Donor_Donor_12", "D").0, "DDonor_12");
        assert_eq!(rewritten("^$", "", "none").0, "none");
        assert_eq!(rewritten("^$", "x", "none").0, "x");
    }

    #[test]
    fn the_bracketed_parts_of_every_match_stand_in_the_replacement() {
        assert_eq!(
            rewritten("(.*)_(.*)", "ABC_123", r"\1-\2"),
            ("ABC-123".into(), "ABC123".into())
        );
        // Two matches: each is replaced with its own parts, and the new
        // column holds the parts of both, in the order of the cell.
        assert_eq!(
            rewritten(r"(\w)=(\d)", "a=1;b=2", r"\2\1"),
            ("1a;2b".into(), "a1b2".into())
        );
        // A part that did not take part in a match is nothing.
        assert_eq!(
            rewritten("a(b)?c", "xacx", r"[\1]"),
            ("x[]x".into(), String::new())
        );
    }

    /// The replacement is read once: what a part holds is put in as it
    /// is, also when it looks like a reference.
    #[test]
    fn the_text_of_a_part_is_never_read_as_a_reference() {
        let two = r"(\w+) (.+)";
        assert_eq!(rewritten(two, r"A B\1C", r"\2-\1").0, r"B\1C-A");
        // A number that names no group stays, and so does a lone backslash.
        assert_eq!(rewritten(two, "A B", r"\3|\1|\x|\").0, r"\3|A|\x|\");
        // `\10` is group 1 and a nought when the pattern has two groups.
        assert_eq!(rewritten(two, "A B", r"\10").0, "A0");
        let ten = "(a)(b)(c)(d)(e)(f)(g)(h)(i)(j)";
        assert_eq!(rewritten(ten, "abcdefghij", r"\10\1").0, "ja");
        // Letters of several bytes after a backslash are letters.
        assert_eq!(rewritten("x", "x", r"\é1").0, r"\é1");
    }

    #[test]
    fn a_pattern_that_cannot_be_decided_stops_the_command() {
        let pattern = Pattern::new(r"^(?:(a+)+\1!|a+b)$").unwrap();
        let cell = format!("{}b", "a".repeat(40));
        let error = rewrite(&pattern, &cell, "x", &|| {
            "t.tsv: line 2, column 'name'".to_string()
        })
        .unwrap_err()
        .to_string();
        assert!(
            error.starts_with("t.tsv: line 2, column 'name': the pattern"),
            "{error}"
        );
    }
}
