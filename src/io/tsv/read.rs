//! Reading a table. What a table is, is said in [`super`].

use std::io::Read;
use std::path::Path;

use memchr::{memchr, memchr2, memrchr};

use super::{fault, COMMA, DONOR_COLUMN, TAB};
use crate::error::{Error, Result};
use crate::frame::{infer_column, Frame};
use crate::io::compress;

/// What a reader is asked for.
#[derive(Debug, Clone, Default)]
pub struct ReadOptions {
    /// What separates the cells. `Some(b'\t')`: tabs, as in every table
    /// of the program. `None`: tabs, or commas when the first line holds
    /// no tab (a sheet from a spreadsheet, see [`super`]).
    pub delimiter: Option<u8>,
    /// Columns that are text whatever their cells look like.
    pub text_columns: Vec<String>,
    /// Every column is text: each cell is the text that stands in the
    /// file, for commands that pass cells on and must not rewrite them.
    pub all_text: bool,
    /// The largest number of rows to read.
    pub limit: Option<usize>,
    /// The names of the columns of a file that has no line of names:
    /// its first line is its first row.
    pub header: Option<Vec<String>>,
    /// In a table of several columns an empty line is a row whose cells
    /// are all empty, not a fault: for sheets in which the place of a
    /// row says something.
    pub blank_lines_are_rows: bool,
}

impl ReadOptions {
    /// A table of the program: tab-separated.
    pub fn tsv() -> Self {
        ReadOptions {
            delimiter: Some(TAB),
            ..Self::default()
        }
    }

    pub fn text_column(mut self, name: &str) -> Self {
        self.text_columns.push(name.to_string());
        self
    }

    /// Read every column as text, whatever its cells look like: `1.50`
    /// stays `1.50` and is not the number 1.5.
    pub fn all_text(mut self) -> Self {
        self.all_text = true;
        self
    }

    pub fn limit(mut self, limit: Option<usize>) -> Self {
        self.limit = limit;
        self
    }

    /// The file has no line of names; its columns have these.
    pub fn header<S: AsRef<str>>(mut self, names: &[S]) -> Self {
        self.header = Some(names.iter().map(|n| n.as_ref().to_string()).collect());
        self
    }

    /// Read an empty line of a table of several columns as a row of
    /// empty cells, so that every row keeps its place in the table.
    pub fn blank_lines_as_rows(mut self) -> Self {
        self.blank_lines_are_rows = true;
        self
    }
}

/// How much of a file is read before its rows are taken out of it.
const BLOCK: usize = 16 << 20;

/// Read a table of the program, the kind of every column found from its
/// cells ([`crate::frame::infer_column`]).
pub fn read_tsv(path: &Path) -> Result<Frame> {
    read_table(path, &ReadOptions::tsv())
}

/// Read a table.
///
/// The file is read block by block and never held as a whole: only the
/// table that comes out of it is.
pub fn read_table(path: &Path, options: &ReadOptions) -> Result<Frame> {
    read_blocks(compress::open_maybe_gzip(path)?, options, BLOCK, path)
}

/// Read a table of the work folder of the run, as [`read_table`] reads
/// a table the run is given: it is no input of the run
/// ([`compress::open_work_file`]).
pub fn read_work_table(path: &Path, options: &ReadOptions) -> Result<Frame> {
    read_blocks(compress::open_work_file(path)?, options, BLOCK, path)
}

fn read_blocks(
    source: impl Read,
    options: &ReadOptions,
    block: usize,
    path: &Path,
) -> Result<Frame> {
    let mut rows = Rows::new(options, path);
    scan_blocks(source, block, &mut rows, &mut |_| Ok(()))?;
    rows.warn_if_repeated();
    rows.into_frame()
}

/// Go through a table piece by piece, for tables too large to hold.
/// `each` is given the names of the columns and the cells read since it
/// was last called, column by column, as they stand in the file. A piece
/// is what one block of the file holds; a table without rows has none.
pub fn for_each_piece(
    path: &Path,
    options: &ReadOptions,
    each: impl FnMut(&[String], Vec<Vec<Option<String>>>) -> Result<()>,
) -> Result<()> {
    pieces(compress::open_maybe_gzip(path)?, options, BLOCK, path, each)
}

fn pieces(
    source: impl Read,
    options: &ReadOptions,
    block: usize,
    path: &Path,
    mut each: impl FnMut(&[String], Vec<Vec<Option<String>>>) -> Result<()>,
) -> Result<()> {
    let mut give = |rows: &mut Rows| -> Result<()> {
        if rows.cells.first().is_some_and(|column| !column.is_empty()) {
            let cells = rows.drain();
            each(rows.names(), cells)?;
        }
        Ok(())
    };
    let mut rows = Rows::new(options, path);
    scan_blocks(source, block, &mut rows, &mut give)?;
    give(&mut rows)?;
    rows.warn_if_repeated();
    Ok(())
}

/// The names of the columns of a table, read from its first line.
pub fn column_names(path: &Path) -> Result<Vec<String>> {
    let options = ReadOptions::tsv().limit(Some(0));
    let mut rows = Rows::new(&options, path);
    scan_blocks(
        compress::open_maybe_gzip(path)?,
        1 << 16,
        &mut rows,
        &mut |_| Ok(()),
    )?;
    Ok(rows.names().to_vec())
}

/// Read a table block by block and give its lines to `rows`. After every
/// block that held the end of a line, `after_block` may take out the rows
/// read so far ([`Rows::drain`]).
fn scan_blocks<'a>(
    mut source: impl Read,
    block: usize,
    rows: &mut Rows<'a>,
    after_block: &mut dyn FnMut(&mut Rows<'a>) -> Result<()>,
) -> Result<()> {
    // What was read and is not yet given to `rows`: the start of a line
    // whose end was not read yet.
    let mut pending: Vec<u8> = Vec::new();
    loop {
        let before = pending.len();
        pending.resize(before + block, 0);
        let mut read = 0;
        while read < block {
            match source.read(&mut pending[before + read..]) {
                Ok(0) => break,
                Ok(n) => read += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(Error::io(rows.path, e)),
            }
        }
        pending.truncate(before + read);
        if read == 0 {
            break;
        }
        if let Some(last) = memrchr(b'\n', &pending[before..]) {
            let end = before + last;
            rows.take(&pending[..=end])?;
            pending.drain(..=end);
            after_block(rows)?;
            if rows.full() {
                return Ok(());
            }
        }
    }
    // The last line, when no line end follows it.
    rows.take(&pending)?;
    rows.end()
}

/// What the first line of a table told: how its cells are separated and
/// what its columns are called.
struct Layout {
    separator: u8,
    names: Vec<String>,
    /// The cells of the first line, when it named the columns and there
    /// are several: a later line with the same cells is the first line
    /// of a second table written behind the first, and no row. (One name
    /// alone can also be a value of its column.)
    first_line: Option<Vec<Option<String>>>,
}

/// The rows of a table while it is read. The file is given to
/// [`Rows::take`] in pieces that end with the end of a line; only the
/// last piece may end without one.
struct Rows<'a> {
    options: &'a ReadOptions,
    path: &'a Path,
    /// How many lines of the file were read.
    lines: usize,
    /// `None` until the first line was read.
    layout: Option<Layout>,
    /// The cells that were read and not taken out, column by column.
    cells: Vec<Vec<Option<String>>>,
    nrows: usize,
    /// The lines that repeated the first line and are no rows.
    repeats: Vec<usize>,
}

impl<'a> Rows<'a> {
    fn new(options: &'a ReadOptions, path: &'a Path) -> Self {
        Rows {
            options,
            path,
            lines: 0,
            layout: None,
            cells: Vec::new(),
            nrows: 0,
            repeats: Vec::new(),
        }
    }

    fn names(&self) -> &[String] {
        self.layout
            .as_ref()
            .map_or(&[][..], |layout| layout.names.as_slice())
    }

    fn fault(&self, message: String) -> Error {
        Error::parse(self.path, message)
    }

    /// As many rows as were asked for have been read (and the first line
    /// with them).
    fn full(&self) -> bool {
        self.layout.is_some() && self.options.limit.is_some_and(|limit| self.nrows >= limit)
    }

    /// Read the lines of a piece of the file.
    fn take(&mut self, piece: &[u8]) -> Result<()> {
        // A byte-order mark before the first line is no part of it.
        let mut rest = match piece.strip_prefix(&[0xEF, 0xBB, 0xBF]) {
            Some(after) if self.lines == 0 => after,
            _ => piece,
        };
        while !rest.is_empty() && !self.full() {
            let (line, after) = match memchr(b'\n', rest) {
                // A carriage return before the line feed is part of the
                // line end.
                Some(end) => (
                    rest[..end].strip_suffix(b"\r").unwrap_or(&rest[..end]),
                    &rest[end + 1..],
                ),
                None => (rest, &rest[rest.len()..]),
            };
            self.lines += 1;
            // Until the columns are known, a line is the first line; it
            // is a row as well when the names came with the options.
            if self.layout.is_some() || self.first_line(line)? {
                self.row(line)?;
            }
            rest = after;
        }
        Ok(())
    }

    /// The file is read to its end.
    fn end(&mut self) -> Result<()> {
        if self.layout.is_some() {
            return Ok(());
        }
        match &self.options.header {
            // A file without a line of names and without a line: the
            // table without rows.
            Some(names) => {
                let names = names.clone();
                self.start(self.options.delimiter.unwrap_or(TAB), names, None);
                Ok(())
            }
            None => Err(self.fault(fault::no_lines())),
        }
    }

    fn start(
        &mut self,
        separator: u8,
        names: Vec<String>,
        first_line: Option<Vec<Option<String>>>,
    ) {
        self.cells = vec![Vec::new(); names.len()];
        self.layout = Some(Layout {
            separator,
            names,
            first_line,
        });
    }

    /// Learn from the first line of the file how the table is laid out.
    /// `true` when the line is a row as well: the names of the columns
    /// were given with the options.
    fn first_line(&mut self, line: &[u8]) -> Result<bool> {
        let separator = self.options.delimiter.unwrap_or_else(|| separator_of(line));
        if let Some(names) = &self.options.header {
            let names = names.clone();
            self.start(separator, names, None);
            return Ok(true);
        }
        let cells = self.cells_of(line, separator)?;
        let names = names_of(&cells).map_err(|message| self.fault(message))?;
        let repeated = (names.len() > 1).then_some(cells);
        self.start(separator, names, repeated);
        Ok(false)
    }

    /// Read a line after the first as a row.
    fn row(&mut self, line: &[u8]) -> Result<()> {
        let (separator, columns) = match &self.layout {
            Some(layout) => (layout.separator, layout.names.len()),
            None => return Ok(()),
        };
        if line.is_empty() && columns > 1 {
            if !self.options.blank_lines_are_rows {
                return Err(self.fault(fault::empty_line(self.lines, columns)));
            }
            for column in &mut self.cells {
                column.push(None);
            }
            self.nrows += 1;
            return Ok(());
        }
        let cells = self.cells_of(line, separator)?;
        if cells.len() != columns {
            return Err(self.fault(fault::cells(
                self.lines,
                cells.len(),
                columns,
                separator == TAB,
            )));
        }
        let repeats_the_first = self
            .layout
            .as_ref()
            .is_some_and(|layout| layout.first_line.as_ref() == Some(&cells));
        if repeats_the_first {
            self.repeats.push(self.lines);
            return Ok(());
        }
        for (column, cell) in self.cells.iter_mut().zip(cells) {
            column.push(cell);
        }
        self.nrows += 1;
        Ok(())
    }

    /// The cells of the line that was read last.
    fn cells_of(&self, line: &[u8], separator: u8) -> Result<Vec<Option<String>>> {
        let cells = if separator == COMMA {
            cells_of_sheet_line(line, self.lines)
        } else {
            cells_between(line, separator, self.lines)
        };
        cells.map_err(|message| self.fault(message))
    }

    /// Take out the rows read so far; reading goes on after them.
    fn drain(&mut self) -> Vec<Vec<Option<String>>> {
        let empty = vec![Vec::new(); self.cells.len()];
        std::mem::replace(&mut self.cells, empty)
    }

    /// Say that lines of the table repeated its first line.
    fn warn_if_repeated(&self) {
        let (Some(first), lines) = (self.repeats.first(), self.repeats.len()) else {
            return;
        };
        crate::warn!(
            "{}: {lines} {} the first line, which names the columns (first: line {first}). {} left out, as no {} of the table: the file seems to be several tables written one after another",
            self.path.display(),
            if lines == 1 { "line repeats" } else { "lines repeat" },
            if lines == 1 { "It was" } else { "They were" },
            if lines == 1 { "row" } else { "rows" }
        );
    }

    /// The table that was read.
    fn into_frame(self) -> Result<Frame> {
        let Some(layout) = self.layout else {
            return Err(Error::parse(self.path, fault::no_lines()));
        };
        let mut frame = Frame::new();
        for (name, column) in layout.names.into_iter().zip(self.cells) {
            let text = self.options.all_text
                || name == DONOR_COLUMN
                || self.options.text_columns.contains(&name);
            frame.push_column(name, infer_column(column, text))?;
        }
        // The first row stands in the second line, or in the first when
        // the file has no line of names.
        let first_row = if self.options.header.is_some() { 1 } else { 2 };
        frame.set_origin_with_lines(&self.path.display().to_string(), first_row, self.repeats);
        Ok(frame)
    }
}

/// What separates the cells of a file that may be a sheet from a
/// spreadsheet: tabs when its first line holds one, commas otherwise.
pub fn separator_of(first_line: &[u8]) -> u8 {
    if first_line.contains(&TAB) {
        TAB
    } else {
        COMMA
    }
}

/// The names of the columns that the first line `line` of a table gives,
/// its cells separated by `separator`. `Err` says why the line cannot
/// name the columns of a table.
pub fn names_of_first_line(line: &[u8], separator: u8) -> std::result::Result<Vec<String>, String> {
    let cells = if separator == COMMA {
        cells_of_sheet_line(line, 1)?
    } else {
        cells_between(line, separator, 1)?
    };
    names_of(&cells)
}

/// The cells of a first line as the names of the columns: every column
/// has a name, and no two the same.
fn names_of(cells: &[Option<String>]) -> std::result::Result<Vec<String>, String> {
    if cells == [None] {
        return Err(fault::no_names());
    }
    let mut names: Vec<String> = Vec::with_capacity(cells.len());
    for (at, cell) in cells.iter().enumerate() {
        let Some(name) = cell else {
            return Err(fault::empty_name(at + 1, cells.len()));
        };
        if let Some(first) = names.iter().position(|earlier| earlier == name) {
            return Err(fault::name_twice(name, first + 1, at + 1));
        }
        names.push(name.clone());
    }
    Ok(names)
}

/// A cell as it is kept: nothing for a cell without a character.
fn cell(bytes: &[u8], line: usize) -> std::result::Result<Option<String>, String> {
    if bytes.is_empty() {
        return Ok(None);
    }
    match std::str::from_utf8(bytes) {
        Ok(text) => Ok(Some(text.to_owned())),
        Err(_) => Err(fault::not_utf8(line)),
    }
}

/// The cells of a line of a table: the text between the separators, as
/// it stands. `line` is the number of the line, for the messages.
fn cells_between(
    bytes: &[u8],
    separator: u8,
    line: usize,
) -> std::result::Result<Vec<Option<String>>, String> {
    let mut cells = Vec::new();
    let mut rest = bytes;
    loop {
        match memchr2(separator, b'\r', rest) {
            Some(at) if rest[at] != separator => return Err(fault::carriage_return(line)),
            Some(at) => {
                cells.push(cell(&rest[..at], line)?);
                rest = &rest[at + 1..];
            }
            None => {
                cells.push(cell(rest, line)?);
                return Ok(cells);
            }
        }
    }
}

/// The cells of a line of a comma-separated sheet ([`super`]).
fn cells_of_sheet_line(
    bytes: &[u8],
    line: usize,
) -> std::result::Result<Vec<Option<String>>, String> {
    if bytes.contains(&b'\r') {
        return Err(fault::carriage_return(line));
    }
    if bytes.contains(&TAB) {
        return Err(fault::tab_in_cell(line));
    }
    let mut cells = Vec::new();
    let mut rest = bytes;
    loop {
        let after = match rest.strip_prefix(b"\"") {
            Some(mut quoted) => {
                // Up to the quote that closes the cell; two quotes are
                // one quote of the cell.
                let mut text: Vec<u8> = Vec::new();
                loop {
                    let Some(quote) = memchr(b'"', quoted) else {
                        return Err(fault::open_quote(line));
                    };
                    text.extend_from_slice(&quoted[..quote]);
                    quoted = &quoted[quote + 1..];
                    match quoted.strip_prefix(b"\"") {
                        Some(more) => {
                            text.push(b'"');
                            quoted = more;
                        }
                        None => break,
                    }
                }
                cells.push(cell(&text, line)?);
                match quoted.split_first() {
                    None => None,
                    Some((&COMMA, after)) => Some(after),
                    Some(_) => return Err(fault::after_quote(line)),
                }
            }
            None => {
                let end = memchr(COMMA, rest).unwrap_or(rest.len());
                cells.push(cell(&rest[..end], line)?);
                rest.get(end + 1..)
            }
        };
        match after {
            Some(after) => rest = after,
            None => return Ok(cells),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    const FILE: &str = "t.tsv";

    fn read_in_blocks(text: &[u8], options: &ReadOptions, block: usize) -> Result<Frame> {
        read_blocks(text, options, block, Path::new(FILE))
    }

    fn read(text: &str, options: &ReadOptions) -> Result<Frame> {
        read_in_blocks(text.as_bytes(), options, 1 << 20)
    }

    fn table(text: &str) -> Frame {
        read(text, &ReadOptions::tsv()).unwrap()
    }

    fn refused(text: &str, options: &ReadOptions) -> String {
        read(text, options).unwrap_err().to_string()
    }

    fn cells(frame: &Frame, name: &str) -> Vec<String> {
        frame
            .column(name)
            .unwrap()
            .iter()
            .map(|v| v.text())
            .collect()
    }

    /// The table that the definition in [`super::super`] gives for a
    /// text, worked out without the reader: lines are split at line
    /// feeds, cells at tabs, and the first line names the columns.
    fn by_the_definition(text: &str) -> (Vec<String>, Vec<Vec<String>>) {
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut lines: Vec<&str> = text.split('\n').collect();
        if lines.last() == Some(&"") {
            lines.pop();
        }
        let split = |line: &str| -> Vec<String> {
            line.strip_suffix('\r')
                .unwrap_or(line)
                .split('\t')
                .map(str::to_string)
                .collect()
        };
        let names = split(lines[0]);
        let rows = lines[1..].iter().map(|line| split(line)).collect();
        (names, rows)
    }

    #[test]
    fn a_cell_is_the_text_between_two_tabs() {
        // Quotes of every kind, blanks at both ends, a comma: all of it
        // is the cell.
        let text = "id\tnote\n\"dq\"\t\"abc\"def\n'sq'\ta \"b\" c\n \"\tx,y \n\"\"\t\"\n";
        let frame = read(text, &ReadOptions::tsv().all_text()).unwrap();
        let (names, rows) = by_the_definition(text);
        assert_eq!(frame.names(), names);
        assert_eq!(
            cells(&frame, "id"),
            rows.iter().map(|row| row[0].clone()).collect::<Vec<_>>()
        );
        assert_eq!(cells(&frame, "id"), ["\"dq\"", "'sq'", " \"", "\"\""]);
        assert_eq!(
            cells(&frame, "note"),
            ["\"abc\"def", "a \"b\" c", "x,y ", "\""]
        );
    }

    #[test]
    fn every_line_is_a_row() {
        // In a table of one column an empty line is the row whose cell
        // is empty: three rows here, two of them empty.
        let frame = table("donor\n\nD1\n\n");
        assert_eq!(
            frame.strs("donor").unwrap(),
            [None, Some("D1".to_string()), None]
        );
        // Without a line end after the last line the line is a row all
        // the same, and with Windows line ends the cells are the same.
        assert_eq!(cells(&table("a\tb\n1\tx\n2\ty"), "b"), ["x", "y"]);
        assert_eq!(cells(&table("a\tb\r\n1\tx\r\n2\ty\r\n"), "b"), ["x", "y"]);
        // A byte-order mark is no part of the first name.
        assert_eq!(table("\u{feff}a\tb\n1\t2\n").names(), ["a", "b"]);
        // The first line alone is a table without rows.
        let empty = table("a\tb\n");
        assert_eq!((empty.names().len(), empty.nrows()), (2, 0));
        // An empty cell holds nothing, wherever it stands in its line.
        let frame = read("a\tb\tc\n\tx\t\n\t\t\n", &ReadOptions::tsv().all_text()).unwrap();
        assert_eq!(frame.strs("a").unwrap(), [None, None]);
        assert_eq!(frame.strs("b").unwrap(), [Some("x".to_string()), None]);
        assert_eq!(frame.strs("c").unwrap(), [None, None]);
    }

    #[test]
    fn a_row_with_more_or_fewer_cells_is_refused_with_its_line() {
        let tsv = ReadOptions::tsv();
        // Line 4 of the file: the lines before it are counted, whatever
        // they hold.
        let few = refused("a\tb\tc\n1\t2\t3\n4\t5\t6\n7\t8\n", &tsv);
        assert!(
            few.starts_with("t.tsv: line 4 has 2 cells, but the first line names 3 columns."),
            "{few}"
        );
        let many = refused("a\tb\n1\t2\n3\t4\t5\n", &tsv);
        assert!(
            many.starts_with("t.tsv: line 3 has 3 cells, but the first line names 2 columns."),
            "{many}"
        );
        assert!(many.contains("no tab follows the last cell"), "{many}");
        // One cell where two are named, and the name of one column.
        let one = refused("a\tb\nx y\n", &tsv);
        assert!(
            one.contains("line 2 has 1 cell, but the first line names 2 columns"),
            "{one}"
        );
        let column = refused("a\n1\t2\n", &tsv);
        assert!(
            column.contains("line 2 has 2 cells, but the first line names 1 column."),
            "{column}"
        );
        // An empty line in a table of several columns, after a line that
        // repeats the first: line 5.
        let empty = refused("a\tb\n1\t2\na\tb\n3\t4\n\n5\t6\n", &tsv);
        assert!(empty.starts_with("t.tsv: line 5 is empty."), "{empty}");
        assert!(empty.contains("remove the empty line"), "{empty}");
    }

    #[test]
    fn the_first_line_names_every_column_once() {
        let tsv = ReadOptions::tsv();
        let twice = refused("id\tcount\tid\n1\t2\t3\n", &tsv);
        assert!(
            twice.starts_with("t.tsv: the first line names two columns 'id' (columns 1 and 3)."),
            "{twice}"
        );
        let unnamed = refused("id\t\tcount\n1\t2\t3\n", &tsv);
        assert!(
            unnamed.contains("the name of column 2 of 3 is empty"),
            "{unnamed}"
        );
        let at_the_end = refused("id\tcount\t\n", &tsv);
        assert!(
            at_the_end.contains("the name of column 3 of 3 is empty"),
            "{at_the_end}"
        );
        let no_names = refused("\na\tb\n1\t2\n", &tsv);
        assert!(
            no_names.starts_with("t.tsv: the first line is empty."),
            "{no_names}"
        );
        let nothing = refused("", &tsv);
        assert!(
            nothing.starts_with("t.tsv: the file is empty."),
            "{nothing}"
        );
        // The names of columns that were given stand in no line: a file
        // without a line is then the table without rows.
        let named = ReadOptions::tsv().header(&["a", "b"]);
        let frame = read("", &named).unwrap();
        assert_eq!((frame.names().len(), frame.nrows()), (2, 0));
        let frame = read("a\tb\n1\t2\n", &named).unwrap();
        assert_eq!(cells(&frame, "a"), ["a", "1"]);
    }

    #[test]
    fn a_carriage_return_without_a_line_feed_is_refused() {
        let tsv = ReadOptions::tsv();
        // The line ends of old Mac programs: the whole file is one line.
        let old_mac = refused("donor\tcount\rD1\t5\rD2\t6\r", &tsv);
        assert!(
            old_mac.starts_with("t.tsv: line 1 holds a carriage return that no line feed follows."),
            "{old_mac}"
        );
        assert!(
            old_mac.contains("Save the file again with Unix or Windows line ends"),
            "{old_mac}"
        );
        // One inside a cell, and one at the end of a file that ends
        // without a line feed.
        let inside = refused("a\tb\n1\tx\ry\n", &tsv);
        assert!(
            inside.contains("line 2 holds a carriage return"),
            "{inside}"
        );
        let at_the_end = refused("a\tb\n1\tx\n2\ty\r", &tsv);
        assert!(
            at_the_end.contains("line 3 holds a carriage return"),
            "{at_the_end}"
        );
        let sheet = refused("a,b\n1,x\ry\n", &ReadOptions::default());
        assert!(sheet.contains("line 2 holds a carriage return"), "{sheet}");
    }

    #[test]
    fn text_that_is_not_utf8_is_refused_with_its_line() {
        // "Zoë" in Windows-1252: the byte 0xEB is no character in UTF-8.
        let text = b"donor\tcount\nD1\t5\nZo\xeb\t6\n";
        let error = read_in_blocks(text, &ReadOptions::tsv(), 1 << 20)
            .unwrap_err()
            .to_string();
        assert!(
            error.starts_with("t.tsv: line 3 is not written in UTF-8."),
            "{error}"
        );
        assert!(
            error.contains("Save the file again as UTF-8 text"),
            "{error}"
        );
        // In the first line, which names the columns, the same words.
        let error = read_in_blocks(b"na\xefve\tb\n", &ReadOptions::tsv(), 1 << 20)
            .unwrap_err()
            .to_string();
        assert!(
            error.starts_with("t.tsv: line 1 is not written in UTF-8."),
            "{error}"
        );
    }

    #[test]
    fn a_line_that_repeats_the_first_line_is_no_row() {
        // Two tables written one after another, as `cat` does it: the
        // first line of the second is no read of a donor called "donor".
        let text =
            "well\tdonor\tcount\n1\tD1\t5\nwell\tdonor\tcount\n2\tD2\t6\nwell\tdonor\tcount\n";
        let options = ReadOptions::tsv();
        let path = Path::new(FILE);
        let mut rows = Rows::new(&options, path);
        scan_blocks(text.as_bytes(), 64, &mut rows, &mut |_| Ok(())).unwrap();
        assert_eq!(rows.repeats, [3, 5]);
        let frame = rows.into_frame().unwrap();
        assert_eq!(frame.nrows(), 2);
        // The wells are still numbers: no cell of the column is a name.
        assert_eq!(frame.column("well").unwrap(), &Column::from_ints([1, 2]));
        assert_eq!(frame.column("count").unwrap(), &Column::from_ints([5, 6]));
        // The rows are named by the lines they stand in: 2 and 4.
        assert_eq!(frame.place_of(0), "t.tsv: line 2");
        assert_eq!(frame.place_of(1), "t.tsv: line 4");

        // One name alone can be a value of its column, and names that
        // were given with the options stand in no line of the file.
        let frame = table("donor\ndonor\nD1\n");
        assert_eq!(cells(&frame, "donor"), ["donor", "D1"]);
        let named = ReadOptions::tsv().header(&["a", "b"]);
        let frame = read("a\tb\n1\t2\n", &named).unwrap();
        assert_eq!(frame.nrows(), 2);
        assert_eq!(frame.place_of(1), "t.tsv: line 2");
    }

    /// Where the place of a row says something, an empty line keeps it:
    /// it is a row of empty cells.
    #[test]
    fn an_empty_line_is_a_row_of_empty_cells_when_asked() {
        let options = ReadOptions::tsv().blank_lines_as_rows();
        let text = "a\tb\nx\t1\n\n\r\ny\t2\n\n";
        let frame = read(text, &options).unwrap();
        assert_eq!(
            frame.strs("a").unwrap(),
            [
                Some("x".to_string()),
                None,
                None,
                Some("y".to_string()),
                None
            ]
        );
        assert_eq!(frame.place_of(3), "t.tsv: line 5");
        // The first line names the columns here as everywhere.
        let error = refused("\na\tb\n", &options);
        assert!(error.contains("the first line is empty"), "{error}");
    }

    #[test]
    fn a_sheet_may_be_comma_separated() {
        let sheet = ReadOptions::default().all_text();
        // Commas when the first line holds no tab.
        let frame = read("x,y\n1,2\n3,4\n", &sheet).unwrap();
        assert_eq!(frame.names(), ["x", "y"]);
        assert_eq!(cells(&frame, "y"), ["2", "4"]);
        // Tabs when it holds one: a comma is then part of a name.
        let frame = read("x,y\tz\n1\t2\n", &sheet).unwrap();
        assert_eq!(frame.names(), ["x,y", "z"]);
        // A cell in double quotes: a comma in it is part of the cell,
        // two quotes are one, the quotes around it are no part of it.
        let text =
            "donor,note\n\"Smith, J\",\"said \"\"no\"\"\"\nplain,with \"quotes\" inside\n\"\",\n";
        let frame = read(text, &sheet).unwrap();
        assert_eq!(cells(&frame, "donor"), ["Smith, J", "plain", ""]);
        assert_eq!(
            cells(&frame, "note"),
            ["said \"no\"", "with \"quotes\" inside", ""]
        );
        assert_eq!(frame.strs("donor").unwrap()[2], None);
        // What is no cell of such a file is refused with its line.
        let open = refused("a,b\n1,\"x\n", &sheet);
        assert!(
            open.contains(
                "line 2 has a cell that starts with a double quote and does not end with one"
            ),
            "{open}"
        );
        let after = refused("a,b\n1,2\n\"x\"y,3\n", &sheet);
        assert!(
            after.contains("line 3 has a cell that goes on after its closing double quote"),
            "{after}"
        );
        let tab = refused("a,b\n1,x\ty\n", &sheet);
        assert!(tab.contains("line 2 holds a tab"), "{tab}");
        let cells_missing = refused("a,b,c\n1,2\n", &sheet);
        assert!(
            cells_missing.contains("line 2 has 2 cells, but the first line names 3 columns"),
            "{cells_missing}"
        );
        // In a table of the program a comma is a character like any other.
        assert_eq!(table("x,y\n1,2\n").names(), ["x,y"]);
    }

    #[test]
    fn the_kind_of_a_column_is_found_unless_it_is_text_by_name_or_by_order() {
        let text = "well\tlabel\tdonor\tcount\n1\t12\t007\t5\n2\t13\t12.10\t6\n";
        let frame = table(text);
        assert_eq!(frame.column("well").unwrap(), &Column::from_ints([1, 2]));
        assert_eq!(frame.column("label").unwrap(), &Column::from_ints([12, 13]));
        // Donors are names whatever they look like.
        assert_eq!(cells(&frame, DONOR_COLUMN), ["007", "12.10"]);
        let frame = read(text, &ReadOptions::tsv().text_column("label")).unwrap();
        assert_eq!(frame.strs("label").unwrap()[0].as_deref(), Some("12"));
        assert_eq!(frame.column("well").unwrap(), &Column::from_ints([1, 2]));
        // With every column as text each cell is what stands in the file.
        let text = "a\tb\n1.50\t1e400\n2\ttrue\n";
        let frame = read(text, &ReadOptions::tsv().all_text()).unwrap();
        assert_eq!(cells(&frame, "a"), ["1.50", "2"]);
        assert_eq!(cells(&frame, "b"), ["1e400", "true"]);
        assert_eq!(
            table(text).column("a").unwrap(),
            &Column::from_floats([1.5, 2.0])
        );
    }

    #[test]
    fn no_more_rows_are_read_than_asked_for() {
        let text = "a\tb\n1\tx\n2\ty\n3\tz\n";
        for (limit, rows) in [(Some(0), 0), (Some(2), 2), (Some(9), 3), (None, 3)] {
            let frame = read(text, &ReadOptions::tsv().limit(limit)).unwrap();
            assert_eq!(frame.nrows(), rows, "{limit:?}");
            assert_eq!(frame.names(), ["a", "b"]);
        }
        // What stands after the rows that were asked for is not read.
        let frame = read("a\tb\n1\tx\n2\n", &ReadOptions::tsv().limit(Some(1))).unwrap();
        assert_eq!(frame.nrows(), 1);
    }

    /// The size of a table and of the blocks it is read in change
    /// nothing: the table is the one the definition gives.
    #[test]
    fn a_table_read_in_blocks_is_the_table_read_in_one_piece() {
        let texts = [
            "a\tb\tc\n1\tx\t0.5\n2\ty\t1.5\n3\tz\t\n",
            // No line end after the last row; Windows line ends.
            "a\tb\n1\tx\n2\ty",
            "a\tb\r\n1\tx\r\n2\ty\r\n",
            // A byte-order mark; quotes; a line that repeats the first.
            "\u{feff}a\tb\n1\t\"x\n2\ty\"\n",
            "a\tb\n1\t\"two\n\"lines\t\"tab here\"\n3\tplain\n",
            "a\tb\n",
            // One column, with empty rows at the start, between and at
            // the end.
            "a\n\nx\n\n\n",
            "a",
        ];
        for text in texts {
            let (names, rows) = by_the_definition(text);
            for limit in [None, Some(2)] {
                let options = ReadOptions::tsv().all_text().limit(limit);
                let kept = limit.map_or(rows.len(), |limit| limit.min(rows.len()));
                for block in [1, 2, 3, 5, 8, 13, 1000] {
                    let read = read_in_blocks(text.as_bytes(), &options, block).unwrap();
                    assert_eq!(read.names(), names, "{text:?} in blocks of {block}");
                    assert_eq!(read.nrows(), kept, "{text:?} in blocks of {block}");
                    for (at, name) in names.iter().enumerate() {
                        let expected: Vec<String> =
                            rows[..kept].iter().map(|row| row[at].clone()).collect();
                        assert_eq!(
                            cells(&read, name),
                            expected,
                            "{text:?} in blocks of {block}, column {name}"
                        );
                    }
                }
            }
        }
        // A fault is the same fault in whatever blocks it is met.
        for block in [1, 4, 7, 1000] {
            let error = read_in_blocks(b"a\tb\n1\t2\n3\n4\t5\n", &ReadOptions::tsv(), block)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("line 3 has 1 cell"),
                "{error} in blocks of {block}"
            );
        }
    }

    /// A table gone through piece by piece has the columns of its first
    /// line in every piece. A row with a cell too many is refused with
    /// its line wherever it stands: in the first block, or in a block
    /// after rows were given out already (a table larger than a block).
    #[test]
    fn every_piece_has_the_columns_of_the_first_line() {
        let mut text = String::from("a\tb\n");
        for n in 0..50 {
            text.push_str(&format!("{n}\tx\n"));
        }
        let options = ReadOptions::tsv();
        for (line, block) in [(3, 1000), (3, 8), (40, 1000), (40, 8)] {
            let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
            lines[line - 1].push_str("\textra");
            let ragged = lines.join("\n") + "\n";
            let mut given = 0usize;
            let error = pieces(
                ragged.as_bytes(),
                &options,
                block,
                Path::new(FILE),
                |names, cells| {
                    assert_eq!(names, ["a", "b"]);
                    assert_eq!(cells.len(), 2);
                    given += cells[0].len();
                    Ok(())
                },
            )
            .unwrap_err()
            .to_string();
            assert!(
                error.starts_with(&format!(
                    "t.tsv: line {line} has 3 cells, but the first line names 2 columns."
                )),
                "{error} (line {line}, blocks of {block})"
            );
            // Never a row of the line that is refused, or after it.
            assert!(given <= line - 2, "{given} rows given before line {line}");
        }
    }

    /// A table of more than one block: the rows before and after the
    /// border of two blocks are rows like any other, and the pieces a
    /// large table is gone through in hold every row once.
    #[test]
    fn the_border_of_two_blocks_is_no_border_of_the_table() {
        let rows = 2000usize;
        let mut text = String::from("n\ttext\n");
        for n in 0..rows {
            text.push_str(&format!("{n}\t\"cell {n}\"\n"));
        }
        let options = ReadOptions::tsv();
        for block in [64, 1000, text.len() - 1, text.len(), text.len() + 1] {
            let frame = read_in_blocks(text.as_bytes(), &options, block).unwrap();
            assert_eq!(frame.nrows(), rows, "{block}");
            assert_eq!(
                frame.column("n").unwrap(),
                &Column::from_ints(0..rows as i64),
                "{block}"
            );
            assert_eq!(
                frame.strs("text").unwrap()[rows - 1].as_deref(),
                Some("\"cell 1999\"")
            );
            // Piece by piece: the same cells in the same order.
            let path = Path::new(FILE);
            let mut pieces = Rows::new(&options, path);
            let mut seen: Vec<String> = Vec::new();
            let mut take = |rows: &mut Rows| -> Result<()> {
                seen.extend(rows.drain().swap_remove(0).into_iter().flatten());
                Ok(())
            };
            scan_blocks(text.as_bytes(), block, &mut pieces, &mut take).unwrap();
            take(&mut pieces).unwrap();
            let expected: Vec<String> = (0..rows).map(|n| n.to_string()).collect();
            assert_eq!(seen, expected, "{block}");
        }
    }
}
