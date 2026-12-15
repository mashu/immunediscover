//! The tables the program writes, read back as columns of text.

use std::collections::BTreeMap;
use std::path::PathBuf;

use immunediscover::frame::Frame;
use immunediscover::io::tsv::read_tsv;

pub fn column(frame: &Frame, name: &str) -> Vec<String> {
    frame
        .column(name)
        .unwrap_or_else(|_| panic!("column {name} is missing"))
        .iter()
        .map(|v| {
            if v.is_missing() {
                String::new()
            } else {
                v.text()
            }
        })
        .collect()
}

pub fn table(path: PathBuf) -> Frame {
    read_tsv(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// A table as rows of cells by column name.
pub fn rows_of(frame: &Frame) -> Vec<BTreeMap<String, String>> {
    let columns: Vec<(String, Vec<String>)> = frame
        .names()
        .iter()
        .map(|name| (name.to_string(), column(frame, name)))
        .collect();
    (0..frame.nrows())
        .map(|row| {
            columns
                .iter()
                .map(|(name, cells)| (name.clone(), cells[row].clone()))
                .collect()
        })
        .collect()
}

/// The rows in which every named column holds the value beside it.
pub fn rows_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> Vec<&'a BTreeMap<String, String>> {
    rows.iter()
        .filter(|row| wanted.iter().all(|(name, value)| row[*name] == *value))
        .collect()
}

/// The one row in which every named column holds the value beside it.
pub fn row_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> &'a BTreeMap<String, String> {
    let found = rows_with(rows, wanted);
    assert_eq!(found.len(), 1, "rows with {wanted:?}");
    found[0]
}

/// The cell of a row as a number, which it must be.
pub fn number(row: &BTreeMap<String, String>, name: &str) -> f64 {
    row[name]
        .parse()
        .unwrap_or_else(|_| panic!("{name} is '{}', not a number", row[name]))
}

/// The named columns of every row.
pub fn rows(frame: &Frame, names: &[&str]) -> Vec<Vec<String>> {
    let columns: Vec<Vec<String>> = names.iter().map(|name| column(frame, name)).collect();
    (0..frame.nrows())
        .map(|row| columns.iter().map(|column| column[row].clone()).collect())
        .collect()
}

/// Every row of a table as text, in a fixed order.
pub fn sorted_rows(frame: &Frame) -> Vec<Vec<String>> {
    let names: Vec<&str> = frame.names().iter().map(String::as_str).collect();
    let mut found = rows(frame, &names);
    found.sort();
    found
}

/// Rows written out in a test, as [`rows`] gives them.
pub fn texts(expected: &[&[&str]]) -> Vec<Vec<String>> {
    expected
        .iter()
        .map(|row| row.iter().map(|cell| cell.to_string()).collect())
        .collect()
}
