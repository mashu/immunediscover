//! What is wrong with a line of a text file, said in the same words by
//! the check of the files a command is given ([`crate::io::inputs`]) and
//! by the reader of tables.

use crate::logging::counted;

/// A carriage return that no line feed follows, in the line `line`.
pub fn carriage_return(line: usize) -> String {
    format!(
        "line {line} holds a carriage return that no line feed follows. A line ends with a line feed, or with a carriage return and a line feed; a file whose lines end with carriage returns alone (as old Mac programs wrote them) is read as one long line. Save the file again with Unix or Windows line ends"
    )
}

/// Bytes that are no text in UTF-8, in the line `line`.
pub fn not_utf8(line: usize) -> String {
    format!(
        "line {line} is not written in UTF-8. The file was probably saved in another character set (Windows-1252 or Latin-1, as spreadsheet programs do on some computers), and a letter with an accent or another special character stands in that line. Save the file again as UTF-8 text"
    )
}

/// The first line of a table is empty.
pub fn no_names() -> String {
    "the first line is empty. The first line of a table names its columns".to_string()
}

/// A name of the first line is empty: the `position`th.
pub fn empty_name(position: usize, columns: usize) -> String {
    format!(
        "the first line names the columns, and the name of column {position} of {columns} is empty. Give every column a name (two separators that follow each other, or one at the end of the line, make a column without one)"
    )
}

/// Two columns have the name `name`.
pub fn name_twice(name: &str, first: usize, second: usize) -> String {
    format!(
        "the first line names two columns '{name}' (columns {first} and {second}). Every column needs a name of its own: rename one of them"
    )
}

/// The line `line` holds `found` cells where the table has `columns`.
pub fn cells(line: usize, found: usize, columns: usize, tab_separated: bool) -> String {
    let hint = match (tab_separated, found < columns) {
        (true, true) => "Check that the file is complete and that its cells are separated by tabs, not blanks",
        (true, false) => "Check that no cell holds a tab, and that no tab follows the last cell",
        (false, _) => "Check that the file is complete, and that a cell with a comma in it stands in double quotes",
    };
    format!(
        "line {line} has {}, but the first line names {}. {hint}",
        counted(found, "cell", "cells"),
        counted(columns, "column", "columns")
    )
}

/// The line `line` is empty in a table of several columns.
pub fn empty_line(line: usize, columns: usize) -> String {
    format!(
        "line {line} is empty. In a table of {columns} columns every line is a row with a cell for every column: remove the empty line"
    )
}

/// A quote that is opened in the line `line` and not closed in it.
pub fn open_quote(line: usize) -> String {
    format!(
        "line {line} has a cell that starts with a double quote and does not end with one. A cell in double quotes ends at the next double quote; write two for a double quote inside the cell"
    )
}

/// Text between the closing quote of a cell and its end, in the line `line`.
pub fn after_quote(line: usize) -> String {
    format!(
        "line {line} has a cell that goes on after its closing double quote. A cell that starts with a double quote ends with one; write two for a double quote inside the cell"
    )
}

/// A tab in a cell of a comma-separated sheet, in the line `line`.
pub fn tab_in_cell(line: usize) -> String {
    format!(
        "line {line} holds a tab, although the cells of the file are separated by commas (its first line holds no tab). No cell can hold a tab: remove it, or save the whole file as tab-separated text"
    )
}

/// The file holds no line at all.
pub fn no_lines() -> String {
    "the file is empty. A table has at least its first line, which names the columns".to_string()
}
