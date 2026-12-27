//! `Frame`: a small column-oriented table.
//!
//! This is deliberately not a general data-frame library. It implements the
//! handful of relational operations the pipelines need. Rows keep the
//! order they came in wherever an operation allows it (groups in the order
//! of their first row, joins in the order of the left table), so that a
//! result never depends on how a hash happens to fall; an empty cell is
//! a value of its own (`missing`) that equals itself and sorts last.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use super::column::Column;
use super::value::{Key, Value};
use crate::error::{Error, Result};

/// A table: columns of equal length, each under a name of its own.
#[derive(Debug, Clone, Default)]
pub struct Frame {
    names: Vec<String>,
    columns: Vec<Column>,
    /// The file the table was read from, named when a column is missing
    /// or a cell is. It is no part of the content of the table.
    origin: Option<Origin>,
}

/// Where a table was read from.
#[derive(Debug, Clone)]
struct Origin {
    file: Arc<str>,
    /// In which line of the file every row stands. Known as long as the
    /// rows of the table are the rows of the file in their order.
    lines: Option<Arc<Lines>>,
}

/// The lines of a file its rows stand in.
#[derive(Debug)]
struct Lines {
    /// The line of the first row.
    first: usize,
    /// The lines from there on that are no rows, in rising order.
    no_rows: Vec<usize>,
}

impl Lines {
    fn of(&self, row: usize) -> usize {
        let mut line = self.first + row;
        for &passed in &self.no_rows {
            if passed > line {
                break;
            }
            line += 1;
        }
        line
    }
}

/// Two tables are equal when they hold the same columns under the same
/// names, wherever they were read from.
impl PartialEq for Frame {
    fn eq(&self, other: &Self) -> bool {
        self.names == other.names && self.columns == other.columns
    }
}

impl Frame {
    pub fn new() -> Self {
        Self::default()
    }

    /// Build from `(name, column)` pairs; all columns must be equally long.
    pub fn from_columns<I, S>(columns: I) -> Result<Self>
    where
        I: IntoIterator<Item = (S, Column)>,
        S: Into<String>,
    {
        let mut frame = Frame::new();
        for (name, column) in columns {
            frame.push_column(name, column)?;
        }
        Ok(frame)
    }

    /// Remember the file the table was read from.
    pub fn set_origin(&mut self, file: &str) {
        self.origin = Some(Origin {
            file: Arc::from(file),
            lines: None,
        });
    }

    /// Remember the file the table was read from and where its rows stand
    /// in it: the first row in the line `first_row`, the others in the
    /// lines that follow, except the lines `no_rows` (in rising order),
    /// which hold no row.
    pub fn set_origin_with_lines(&mut self, file: &str, first_row: usize, no_rows: Vec<usize>) {
        self.origin = Some(Origin {
            file: Arc::from(file),
            lines: Some(Arc::new(Lines {
                first: first_row,
                no_rows,
            })),
        });
    }

    /// The file the table was read from, if it was read from one.
    fn file(&self) -> Option<&str> {
        self.origin.as_ref().map(|origin| &*origin.file)
    }

    /// The origin of a table made of some of the rows of this one: the
    /// same file, but the place of a row no longer says its line.
    fn origin_of_other_rows(&self) -> Option<Origin> {
        self.origin.as_ref().map(|origin| Origin {
            file: origin.file.clone(),
            lines: None,
        })
    }

    /// How a message names a row: the file and the line it stands in
    /// (`plate.tsv: line 7`) when both are known, the file and the row
    /// counted in the table as it is now, or the row alone.
    pub fn place_of(&self, row: usize) -> String {
        match &self.origin {
            Some(Origin {
                file,
                lines: Some(lines),
            }) => format!("{file}: line {}", lines.of(row)),
            Some(Origin { file, lines: None }) => {
                format!("{file}: row {} of the table", row + 1)
            }
            None => format!("row {} of the table", row + 1),
        }
    }

    pub fn nrows(&self) -> usize {
        self.columns.first().map_or(0, Column::len)
    }

    pub fn ncols(&self) -> usize {
        self.columns.len()
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    pub fn has_column(&self, name: &str) -> bool {
        self.names.iter().any(|n| n == name)
    }

    /// Whether the table has the column `name`, for a column that a
    /// command reads when it is there. A table that has it under the name
    /// it had in an earlier version (`crate::renamed`) is refused: read
    /// as if it had none, it would give another result without a word.
    pub fn has_column_as_named_now(&self, name: &str) -> Result<bool> {
        if self.has_column(name) {
            return Ok(true);
        }
        match crate::renamed::column_note(name, &self.names) {
            Some(_) => Err(Error::MissingColumn {
                file: self.file().map(str::to_string),
                column: name.to_string(),
                available: self.names.clone(),
            }),
            None => Ok(false),
        }
    }

    pub fn index_of(&self, name: &str) -> Result<usize> {
        self.names
            .iter()
            .position(|n| n == name)
            .ok_or_else(|| Error::MissingColumn {
                file: self.file().map(str::to_string),
                column: name.to_string(),
                available: self.names.clone(),
            })
    }

    pub fn column(&self, name: &str) -> Result<&Column> {
        Ok(&self.columns[self.index_of(name)?])
    }

    /// The first row with nothing in one of `columns`, and that column.
    /// A cell of blanks alone holds nothing.
    pub fn first_empty_cell<'a>(&self, columns: &[&'a str]) -> Result<Option<(usize, &'a str)>> {
        let mut lacking: Option<(usize, &str)> = None;
        for &column in columns {
            let row = self.column(column)?.iter().position(|cell| match cell {
                Value::Missing => true,
                Value::Str(text) => text.trim().is_empty(),
                _ => false,
            });
            if let Some(row) = row {
                if lacking.is_none_or(|(first, _)| row < first) {
                    lacking = Some((row, column));
                }
            }
        }
        Ok(lacking)
    }

    /// Refuse the table if a row has nothing in one of `columns`: the
    /// cells that say what a row is about (its donor, its allele). An
    /// empty one would become a donor or an allele without a name.
    pub fn require_cells(&self, columns: &[&str]) -> Result<()> {
        match self.first_empty_cell(columns)? {
            None => Ok(()),
            Some((row, column)) => Err(Error::invalid(format!(
                "{} has nothing in the column {column}. Every row needs it: fill in the cell, or remove the line",
                self.place_of(row)
            ))),
        }
    }

    pub fn column_at(&self, index: usize) -> &Column {
        &self.columns[index]
    }

    pub fn columns(&self) -> &[Column] {
        &self.columns
    }

    /// Text column, with a typed error otherwise.
    pub fn strs(&self, name: &str) -> Result<&[Option<String>]> {
        let column = self.column(name)?;
        column.as_strs().ok_or_else(|| Error::ColumnType {
            column: name.to_string(),
            expected: "String",
            found: column.type_name(),
        })
    }

    /// Text column with an empty text where a cell is empty, with a typed
    /// error for a column of another type ([`Frame::strs`]).
    pub fn texts(&self, name: &str) -> Result<Vec<String>> {
        Ok(self
            .strs(name)?
            .iter()
            .map(|cell| cell.clone().unwrap_or_default())
            .collect())
    }

    /// Every cell of a column, of whatever kind, as it is written into a
    /// table ([`Value::text`]): an empty cell is the empty text.
    pub fn written(&self, name: &str) -> Result<Vec<String>> {
        Ok(self.column(name)?.iter().map(|cell| cell.text()).collect())
    }

    /// Integer column, with a typed error otherwise. A column without any
    /// value (for instance in a table with no rows) reads as all-missing.
    pub fn ints(&self, name: &str) -> Result<Vec<Option<i64>>> {
        let column = self.column(name)?;
        if let Some(values) = column.as_ints() {
            return Ok(values.to_vec());
        }
        if column.iter().all(|v| v.is_missing()) {
            return Ok(vec![None; column.len()]);
        }
        Err(Error::ColumnType {
            column: name.to_string(),
            expected: "Int",
            found: column.type_name(),
        })
    }

    /// Numeric column widened to `f64` (all-missing columns are accepted).
    pub fn floats(&self, name: &str) -> Result<Vec<Option<f64>>> {
        let column = self.column(name)?;
        if let Some(values) = column.to_f64() {
            return Ok(values);
        }
        if column.iter().all(|v| v.is_missing()) {
            return Ok(vec![None; column.len()]);
        }
        Err(Error::ColumnType {
            column: name.to_string(),
            expected: "numeric",
            found: column.type_name(),
        })
    }

    pub fn value(&self, row: usize, name: &str) -> Result<Value<'_>> {
        Ok(self.column(name)?.get(row))
    }

    /// Append a column. A table has no name twice, and columns of one
    /// length.
    pub fn push_column(&mut self, name: impl Into<String>, column: Column) -> Result<()> {
        let name = name.into();
        if self.has_column(&name) {
            return Err(Error::invalid(format!(
                "The table has a column '{name}' already: a table cannot hold two columns of one name"
            )));
        }
        if !self.columns.is_empty() && column.len() != self.nrows() {
            return Err(Error::invalid(format!(
                "Column '{name}' has {} rows, table has {}",
                column.len(),
                self.nrows()
            )));
        }
        self.names.push(name);
        self.columns.push(column);
        Ok(())
    }

    /// Replace an existing column or append a new one.
    pub fn set_column(&mut self, name: &str, column: Column) -> Result<()> {
        match self.names.iter().position(|n| n == name) {
            Some(index) => {
                if column.len() != self.nrows() {
                    return Err(Error::invalid(format!(
                        "Column '{name}' has {} rows, table has {}",
                        column.len(),
                        self.nrows()
                    )));
                }
                self.columns[index] = column;
                Ok(())
            }
            None => self.push_column(name, column),
        }
    }

    /// Give the column `from` the name `to`, which no other column of
    /// the table may have.
    pub fn rename(&mut self, from: &str, to: impl Into<String>) -> Result<()> {
        let index = self.index_of(from)?;
        let to = to.into();
        if self
            .names
            .iter()
            .enumerate()
            .any(|(i, name)| i != index && *name == to)
        {
            return Err(Error::invalid(format!(
                "The column '{from}' cannot be named '{to}': the table has a column of that name already"
            )));
        }
        self.names[index] = to;
        Ok(())
    }

    /// Give every column the name `to` makes of its name, all at once: a
    /// column may take the name that another gives up. No two columns may
    /// have one name in the end.
    pub fn rename_all(&mut self, to: impl Fn(&str) -> String) -> Result<()> {
        let names: Vec<String> = self.names.iter().map(|name| to(name)).collect();
        let mut taken: HashMap<&str, &str> = HashMap::new();
        for (from, name) in self.names.iter().zip(&names) {
            if let Some(other) = taken.insert(name, from) {
                return Err(Error::invalid(format!(
                    "The columns '{other}' and '{from}' would both be named '{name}': a table cannot hold two columns of one name"
                )));
            }
        }
        self.names = names;
        Ok(())
    }

    /// The columns `names`, in that order.
    pub fn select<S: AsRef<str>>(&self, names: &[S]) -> Result<Frame> {
        let mut out = Frame {
            origin: self.origin.clone(),
            ..Frame::new()
        };
        for name in names {
            let name = name.as_ref();
            out.push_column(name, self.columns[self.index_of(name)?].clone())?;
        }
        Ok(out)
    }

    /// Rows `rows`, in that order.
    pub fn take(&self, rows: &[usize]) -> Frame {
        Frame {
            names: self.names.clone(),
            columns: self.columns.iter().map(|c| c.take(rows)).collect(),
            origin: self.origin_of_other_rows(),
        }
    }

    /// Rows whose mask entry is `true`.
    pub fn filter(&self, mask: &[bool]) -> Frame {
        Frame {
            names: self.names.clone(),
            columns: self.columns.iter().map(|c| c.filter(mask)).collect(),
            origin: self.origin_of_other_rows(),
        }
    }

    /// Hashable identity of `row` over the given column indices.
    pub fn row_key(&self, row: usize, column_indices: &[usize]) -> Vec<Key<'_>> {
        column_indices
            .iter()
            .map(|&c| self.columns[c].get(row).key())
            .collect()
    }

    /// The first of every set of rows that are equal in all columns.
    pub fn unique(&self) -> Frame {
        let all: Vec<usize> = (0..self.ncols()).collect();
        let mut seen: HashSet<Vec<Key<'_>>> = HashSet::with_capacity(self.nrows());
        let rows: Vec<usize> = (0..self.nrows())
            .filter(|&row| seen.insert(self.row_key(row, &all)))
            .collect();
        self.take(&rows)
    }

    pub fn indices_of<S: AsRef<str>>(&self, names: &[S]) -> Result<Vec<usize>> {
        names.iter().map(|n| self.index_of(n.as_ref())).collect()
    }

    /// Vertical concatenation; column names must match exactly.
    pub fn vcat(frames: Vec<Frame>) -> Result<Frame> {
        let mut iter = frames.into_iter();
        let Some(first) = iter.next() else {
            return Ok(Frame::new());
        };
        let first_file = first.file().map(str::to_string);
        let names = first.names;
        let mut columns = first.columns;
        for frame in iter {
            if frame.names != names {
                let file =
                    |file: Option<&str>, fallback: &str| file.unwrap_or(fallback).to_string();
                return Err(Error::invalid(format!(
                    "the tables cannot be joined one under the other, because their columns differ.\n  {}: {}\n  {}: {}",
                    file(first_file.as_deref(), "first table"),
                    names.join(", "),
                    file(frame.file(), "another table"),
                    frame.names.join(", ")
                )));
            }
            columns = columns
                .into_iter()
                .zip(frame.columns)
                .map(|(a, b)| a.append(b))
                .collect();
        }
        Ok(Frame {
            names,
            columns,
            origin: None,
        })
    }

    /// Consume into `(name, column)` pairs.
    pub fn into_columns(self) -> impl Iterator<Item = (String, Column)> {
        self.names.into_iter().zip(self.columns)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Frame {
        Frame::from_columns([
            ("a", Column::from_strings(["x", "x", "y"])),
            ("b", Column::from_ints([1, 1, 2])),
        ])
        .unwrap()
    }

    #[test]
    fn unique_keeps_first_occurrence() {
        let out = sample().unique();
        assert_eq!(out.nrows(), 2);
        assert_eq!(out.strs("a").unwrap()[1].as_deref(), Some("y"));
    }

    #[test]
    fn vcat_promotes_int_and_float() {
        let a = Frame::from_columns([("v", Column::from_ints([1]))]).unwrap();
        let b = Frame::from_columns([("v", Column::from_floats([2.5]))]).unwrap();
        let out = Frame::vcat(vec![a, b]).unwrap();
        assert_eq!(out.column("v").unwrap(), &Column::from_floats([1.0, 2.5]));
    }

    #[test]
    fn a_table_has_no_name_twice() {
        let mut table = sample();
        let pushed = table.push_column("a", Column::from_ints([1, 2, 3]));
        assert!(pushed
            .unwrap_err()
            .to_string()
            .contains("a column 'a' already"));
        let renamed = table.rename("b", "a").unwrap_err().to_string();
        assert!(renamed.contains("cannot be named 'a'"), "{renamed}");
        // Its own name is no other column's.
        table.rename("b", "b").unwrap();
        table.rename("b", "c").unwrap();
        table.rename("c", "b").unwrap();
        // All at once, a column takes the name another gives up.
        table
            .rename_all(|name| if name == "a" { "b" } else { "x" }.to_string())
            .unwrap();
        assert_eq!(table.names(), ["b", "x"]);
        let said = table.rename_all(|_| "y".to_string()).unwrap_err();
        assert!(said.to_string().contains("'b' and 'x'"), "{said}");
        assert_eq!(table.names(), ["b", "x"]);
        table
            .rename_all(|name| if name == "b" { "a" } else { "c" }.to_string())
            .unwrap();
        assert_eq!(table.names(), ["a", "c"]);
    }

    #[test]
    fn a_row_is_named_by_the_line_of_the_file_it_stands_in() {
        // Names in line 1, rows in lines 2, 3, 5 and 7: lines 4 and 6
        // hold no row.
        let mut table = Frame::from_columns([(
            "donor",
            Column::Str(vec![
                Some("d1".into()),
                Some("d2".into()),
                None,
                Some(" ".into()),
            ]),
        )])
        .unwrap();
        assert_eq!(table.place_of(2), "row 3 of the table");
        table.set_origin_with_lines("plate.tsv", 2, vec![4, 6]);
        let lines: Vec<String> = (0..4).map(|row| table.place_of(row)).collect();
        assert_eq!(
            lines,
            [
                "plate.tsv: line 2",
                "plate.tsv: line 3",
                "plate.tsv: line 5",
                "plate.tsv: line 7"
            ]
        );
        let refused = table.require_cells(&["donor"]).unwrap_err().to_string();
        assert!(
            refused.starts_with("plate.tsv: line 5 has nothing in the column donor."),
            "{refused}"
        );
        // Of some of the rows the lines are no longer known: the row is
        // counted in the table that is left, and the message says so.
        let rest = table.filter(&[false, true, true, true]);
        assert_eq!(rest.place_of(1), "plate.tsv: row 2 of the table");
        // A table without a first line of names has its first row in
        // line 1.
        table.set_origin_with_lines("hits.tsv", 1, Vec::new());
        assert_eq!(table.place_of(3), "hits.tsv: line 4");
    }

    #[test]
    fn tables_are_equal_by_their_content() {
        let mut read = sample();
        read.set_origin("somewhere.tsv");
        assert_eq!(read, sample());
        assert_ne!(read.take(&[0, 1]), sample());
    }

    #[test]
    fn missing_column_error_lists_available() {
        let err = sample().column("zzz").unwrap_err().to_string();
        assert!(err.contains("zzz") && err.contains("a, b"));
    }
}
