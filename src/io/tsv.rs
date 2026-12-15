//! Delimited text tables, read and written the way CSV.jl 0.10 does it.
//!
//! Reading: gzip is detected from the content, empty unquoted fields are
//! missing, `""` is an empty string, column types are inferred, short rows
//! are padded with missing values, extra fields open new `ColumnN` columns
//! and blank lines are skipped, unless the reader is asked to keep them as
//! rows of empty cells ([`ReadOptions::blank_lines_as_rows`]).
//! Low-cardinality text columns are marked as pooled (see
//! [`crate::frame::Pool`]).
//!
//! Writing: missing values and empty strings are both empty fields, fields
//! containing the delimiter, a quote or a line break are quoted, floats are
//! written by [`crate::frame::format_float`].

use std::io::{Read, Write};
use std::path::Path;

use memchr::{memchr, memchr2};

use super::compress;
use crate::error::{Error, Result};
use crate::frame::{format_float, infer_column, Column, Frame, Pool, Value};

/// CSV.jl's default pooling rule: at most this many distinct values ...
const POOL_MAX_LEVELS: usize = 500;
/// ... making up at most this fraction of the rows.
const POOL_MAX_FRACTION: f64 = 0.2;

/// The column that names the donor. It is text in every table, whatever
/// the names look like: donors are often numbered, and `12.10` read as a
/// number is `12.1`.
pub const DONOR_COLUMN: &str = "case";

/// Options for [`read_table`].
#[derive(Debug, Clone, Default)]
pub struct ReadOptions {
    /// Field separator; `None` picks tab or comma from the header line.
    pub delimiter: Option<u8>,
    /// Columns that must stay text regardless of their content.
    pub text_columns: Vec<String>,
    /// Every column is text: each cell is the text that stands in the
    /// file, for commands that pass cells on and must not rewrite them.
    pub all_text: bool,
    /// Maximum number of data rows to read.
    pub limit: Option<usize>,
    /// Column names for files without a header line.
    pub header: Option<Vec<String>>,
    /// A blank line after the header is a row whose cells are all empty,
    /// not a line to pass over: for tables in which the place of a row
    /// says something.
    pub blank_lines_are_rows: bool,
}

impl ReadOptions {
    /// Tab-separated input.
    pub fn tsv() -> Self {
        ReadOptions {
            delimiter: Some(b'\t'),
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

    /// The file has no header line; use these column names.
    pub fn header<S: AsRef<str>>(mut self, names: &[S]) -> Self {
        self.header = Some(names.iter().map(|n| n.as_ref().to_string()).collect());
        self
    }

    /// Read a blank line after the header as a row of empty cells, so
    /// that every row keeps its place in the table.
    pub fn blank_lines_as_rows(mut self) -> Self {
        self.blank_lines_are_rows = true;
        self
    }
}

/// Read a tab-separated table with inferred column types.
pub fn read_tsv(path: &Path) -> Result<Frame> {
    read_table(path, &ReadOptions::tsv())
}

/// How much of a file is read before its rows are taken out of it.
const BLOCK: usize = 16 << 20;

/// Read a delimited table.
///
/// The file is read block by block and never held as a whole: only the
/// table that comes out of it is. A row can span lines only inside
/// quotes; from the first quote on, the rest of the file is read in one
/// piece, as rows can then no longer be told apart by line ends alone.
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
    let rows = scan_blocks(source, options, block, path, &mut |_| Ok(()))?;
    let repeated = rows.repeated();
    let (mut frame, uneven) = rows
        .finish()
        .map_err(|message| Error::parse(path, message))?;
    warn_if_repeated(path, repeated);
    warn_if_uneven(path, uneven);
    frame.set_origin(&path.display().to_string());
    Ok(frame)
}

fn warn_if_uneven(path: &Path, uneven: Option<(usize, usize)>) {
    if let Some((rows, first)) = uneven {
        crate::warn!(
            "{}: {rows} {} not as many fields as the first line (first: line {first}). Missing fields were left empty; extra fields became new columns. Check that the file is complete and tab-separated",
            path.display(),
            if rows == 1 { "row has" } else { "rows have" }
        );
    }
}

/// Say that lines of the table repeated its first line: `repeated` is
/// their number and the line of the first of them.
fn warn_if_repeated(path: &Path, repeated: Option<(usize, usize)>) {
    if let Some((lines, first)) = repeated {
        crate::warn!(
            "{}: {lines} {} the first line, which names the columns (first: line {first}). {} left out, as no {} of the table: the file seems to be several tables written one after another",
            path.display(),
            if lines == 1 { "line repeats" } else { "lines repeat" },
            if lines == 1 { "It was" } else { "They were" },
            if lines == 1 { "row" } else { "rows" }
        );
    }
}

/// Go through a table piece by piece, for tables too large to hold.
/// `each` is given the names of the columns and the cells read since it
/// was last called, column by column, as text. The pieces are those of
/// [`read_table`]: what one block of the file holds, or, from the first
/// quote on, the rest of the file.
pub fn for_each_piece(
    path: &Path,
    options: &ReadOptions,
    mut each: impl FnMut(&[String], Vec<Vec<Option<String>>>) -> Result<()>,
) -> Result<()> {
    let mut give = |rows: &mut Rows| -> Result<()> {
        if rows.cells.first().is_some_and(|column| !column.is_empty()) {
            let cells = rows.drain();
            each(&rows.names, cells)?;
        }
        Ok(())
    };
    let mut rows = scan_blocks(
        compress::open_maybe_gzip(path)?,
        options,
        BLOCK,
        path,
        &mut give,
    )?;
    give(&mut rows)?;
    warn_if_repeated(path, rows.repeated());
    warn_if_uneven(path, rows.first_ragged.map(|first| (rows.ragged, first)));
    Ok(())
}

/// The names of the columns of a table, read from its first line.
pub fn column_names(path: &Path) -> Result<Vec<String>> {
    let options = ReadOptions::tsv().limit(Some(0));
    let rows = scan_blocks(
        compress::open_maybe_gzip(path)?,
        &options,
        1 << 16,
        path,
        &mut |_| Ok(()),
    )?;
    Ok(rows.names)
}

/// Read a table block by block. After every block that added rows,
/// `after_block` may take them out ([`Rows::drain`]).
fn scan_blocks<'a>(
    mut source: impl Read,
    options: &'a ReadOptions,
    block: usize,
    path: &Path,
    after_block: &mut dyn FnMut(&mut Rows<'a>) -> Result<()>,
) -> Result<Rows<'a>> {
    let parse = |message: String| Error::parse(path, message);
    let mut rows = Rows::new(options);
    // What was read and holds no complete row yet.
    let mut pending: Vec<u8> = Vec::new();
    let mut quoted = false;
    loop {
        let before = pending.len();
        pending.resize(before + block, 0);
        let mut read = 0;
        while read < block {
            match source.read(&mut pending[before + read..]) {
                Ok(0) => break,
                Ok(n) => read += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(Error::io(path, e)),
            }
        }
        pending.truncate(before + read);
        if read == 0 {
            break;
        }
        if !quoted && memchr(b'"', &pending[before..]).is_some() {
            quoted = true;
        }
        if quoted {
            continue;
        }
        if let Some(last) = memchr::memrchr(b'\n', &pending) {
            rows.take(&pending[..=last]).map_err(parse)?;
            pending.drain(..=last);
            after_block(&mut rows)?;
            if rows.full() {
                pending.clear();
                break;
            }
        }
    }
    if !pending.is_empty() || !rows.started {
        rows.take(&pending).map_err(parse)?;
    }
    Ok(rows)
}

#[cfg(test)]
fn parse_table(bytes: &[u8], options: &ReadOptions) -> std::result::Result<Frame, String> {
    let mut rows = Rows::new(options);
    rows.take(bytes)?;
    rows.finish().map(|(frame, _)| frame)
}

/// The rows of a table while it is read: pieces of the file that end
/// with a complete row are given to [`Rows::take`] one after the other.
struct Rows<'a> {
    options: &'a ReadOptions,
    /// Nothing was taken yet: the delimiter is not known, a byte order
    /// mark may come, and the first row may be the header.
    started: bool,
    delimiter: u8,
    names: Vec<String>,
    /// How many fields the first line has. Rows are compared with this,
    /// not with the number of columns, which grows with every row that
    /// has more fields.
    fields: usize,
    cells: Vec<Vec<Option<String>>>,
    nrows: usize,
    ragged: usize,
    first_ragged: Option<usize>,
    /// The first line as it stands in the file, when it named the
    /// columns and has more than one field: a later line that repeats it
    /// is the first line of a second table written behind the first, and
    /// no row. (One name alone can also be a value of its column.)
    first_line: Option<Vec<Option<String>>>,
    repeats: usize,
    first_repeat: Option<usize>,
}

impl<'a> Rows<'a> {
    fn new(options: &'a ReadOptions) -> Self {
        Rows {
            options,
            started: false,
            delimiter: b'\t',
            names: Vec::new(),
            fields: 0,
            cells: Vec::new(),
            nrows: 0,
            ragged: 0,
            first_ragged: None,
            first_line: None,
            repeats: 0,
            first_repeat: None,
        }
    }

    /// How many lines repeated the first line and were left out, with
    /// the line of the first of them.
    fn repeated(&self) -> Option<(usize, usize)> {
        self.first_repeat.map(|first| (self.repeats, first))
    }

    /// As many rows as were asked for have been read.
    fn full(&self) -> bool {
        self.options.limit.is_some_and(|limit| self.nrows >= limit)
    }

    fn take(&mut self, bytes: &[u8]) -> std::result::Result<(), String> {
        let options = self.options;
        let first = !self.started;
        if first {
            self.delimiter = options.delimiter.unwrap_or_else(|| detect_delimiter(bytes));
        }
        let mut parser = RecordParser::new(bytes, self.delimiter, first);
        if first {
            self.started = true;
            self.names = match &options.header {
                Some(names) => names.clone(),
                None => {
                    // Blank lines before the header are never rows.
                    parser.skip_blank_lines();
                    match parser.next_record()? {
                        Some(header) => {
                            if header.len() > 1 {
                                self.first_line = Some(header.clone());
                            }
                            unique_names(header)
                        }
                        None => {
                            // An empty piece is no start of a table.
                            self.started = false;
                            return Ok(());
                        }
                    }
                }
            };
            self.fields = self.names.len();
            self.cells = vec![Vec::new(); self.names.len()];
        }
        while !self.full() {
            if !options.blank_lines_are_rows {
                parser.skip_blank_lines();
            }
            let Some(record) = parser.next_record()? else {
                break;
            };
            // Line of the file, when no field holds a line break.
            let line = self.nrows + self.repeats + 1 + usize::from(options.header.is_none());
            if self.first_line.as_ref() == Some(&record) {
                self.repeats += 1;
                self.first_repeat.get_or_insert(line);
                continue;
            }
            // A blank line that is kept as a row is one empty field.
            let blank = options.blank_lines_are_rows && record == [None];
            if record.len() != self.fields && !blank {
                self.ragged += 1;
                self.first_ragged.get_or_insert(line);
            }
            // Extra fields widen the table, as CSV.jl does.
            while record.len() > self.names.len() {
                self.names.push(format!("Column{}", self.names.len() + 1));
                // As long as the other columns are (rows may have been
                // taken out since the table began).
                let held = self.cells.first().map_or(0, Vec::len);
                self.cells.push(vec![None; held]);
            }
            let mut record = record.into_iter();
            for column in self.cells.iter_mut() {
                column.push(record.next().flatten());
            }
            self.nrows += 1;
        }
        Ok(())
    }

    /// Take out the rows read so far; reading goes on after them.
    fn drain(&mut self) -> Vec<Vec<Option<String>>> {
        let empty = vec![Vec::new(); self.cells.len()];
        std::mem::replace(&mut self.cells, empty)
    }

    /// The table, and the number of rows whose number of fields differs
    /// from the header with the line of the first of them.
    #[allow(clippy::type_complexity)]
    fn finish(self) -> std::result::Result<(Frame, Option<(usize, usize)>), String> {
        let uneven = self.first_ragged.map(|first| (self.ragged, first));
        let mut frame = Frame::new();
        for (name, column) in self.names.into_iter().zip(self.cells) {
            let force_text = self.options.all_text
                || name == DONOR_COLUMN
                || self.options.text_columns.contains(&name);
            let column = infer_column(column, force_text);
            let pool = pool_of(&column);
            frame
                .push_column(name.clone(), column)
                .map_err(|e| e.to_string())?;
            if let Some(pool) = pool {
                frame.set_pool(&name, pool).map_err(|e| e.to_string())?;
            }
        }
        Ok((frame, uneven))
    }
}

/// Levels of a text column if CSV.jl would store it as a pooled array:
/// no more than 500 distinct values (missing counts as one) and
/// `(levels - 1) / rows <= 0.2`.
fn pool_of(column: &Column) -> Option<Pool> {
    let cells = column.as_strs()?;
    let mut seen: std::collections::HashSet<Option<&str>> = std::collections::HashSet::new();
    let mut levels: Vec<Option<String>> = Vec::new();
    for cell in cells {
        if seen.insert(cell.as_deref()) {
            levels.push(cell.clone());
            if levels.len() > POOL_MAX_LEVELS {
                return None;
            }
        }
    }
    let fraction = (levels.len() as f64 - 1.0) / cells.len() as f64;
    (fraction <= POOL_MAX_FRACTION).then(|| std::sync::Arc::new(levels))
}

fn detect_delimiter(bytes: &[u8]) -> u8 {
    let first_line = &bytes[..memchr(b'\n', bytes).unwrap_or(bytes.len())];
    let tabs = first_line.iter().filter(|&&b| b == b'\t').count();
    let commas = first_line.iter().filter(|&&b| b == b',').count();
    if tabs >= commas && tabs > 0 {
        b'\t'
    } else {
        b','
    }
}

/// Header cells to column names: blanks become `ColumnN`, repeats get `_1`, `_2`.
fn unique_names(header: Vec<Option<String>>) -> Vec<String> {
    let mut names: Vec<String> = Vec::with_capacity(header.len());
    for (i, cell) in header.into_iter().enumerate() {
        let base = cell
            .filter(|c| !c.is_empty())
            .unwrap_or_else(|| format!("Column{}", i + 1));
        let mut name = base.clone();
        let mut suffix = 0;
        while names.contains(&name) {
            suffix += 1;
            name = format!("{base}_{suffix}");
        }
        names.push(name);
    }
    names
}

/// Splits a byte buffer into records of optional fields.
struct RecordParser<'a> {
    bytes: &'a [u8],
    pos: usize,
    delimiter: u8,
}

impl<'a> RecordParser<'a> {
    /// `at_start`: these are the first bytes of the file.
    fn new(bytes: &'a [u8], delimiter: u8, at_start: bool) -> Self {
        // Skip a UTF-8 byte order mark.
        let pos = if at_start && bytes.starts_with(&[0xEF, 0xBB, 0xBF]) {
            3
        } else {
            0
        };
        RecordParser {
            bytes,
            pos,
            delimiter,
        }
    }

    fn skip_blank_lines(&mut self) {
        loop {
            match self.bytes.get(self.pos) {
                Some(b'\n') => self.pos += 1,
                Some(b'\r') if self.bytes.get(self.pos + 1) == Some(&b'\n') => self.pos += 2,
                _ => break,
            }
        }
    }

    /// The next line as a record. A blank line is a record of one empty
    /// field; [`RecordParser::skip_blank_lines`] passes over such lines.
    fn next_record(&mut self) -> std::result::Result<Option<Vec<Option<String>>>, String> {
        if self.pos >= self.bytes.len() {
            return Ok(None);
        }
        let mut fields = Vec::new();
        loop {
            let (field, end_of_record) = if self.bytes.get(self.pos) == Some(&b'"') {
                self.quoted_field()?
            } else {
                self.bare_field()?
            };
            fields.push(field);
            if end_of_record {
                return Ok(Some(fields));
            }
        }
    }

    /// Unquoted field: runs to the next delimiter or line break.
    fn bare_field(&mut self) -> std::result::Result<(Option<String>, bool), String> {
        let rest = &self.bytes[self.pos..];
        let stop = memchr2(self.delimiter, b'\n', rest).unwrap_or(rest.len());
        let at_delimiter = rest.get(stop) == Some(&self.delimiter);
        let mut raw = &rest[..stop];
        if !at_delimiter && raw.last() == Some(&b'\r') {
            raw = &raw[..raw.len() - 1];
        }
        self.pos += (stop + 1).min(rest.len());
        let field = if raw.is_empty() {
            None
        } else {
            Some(to_text(raw)?)
        };
        Ok((field, !at_delimiter))
    }

    /// Quoted field: `""` is an escaped quote; may span lines.
    fn quoted_field(&mut self) -> std::result::Result<(Option<String>, bool), String> {
        let mut value = Vec::new();
        let mut i = self.pos + 1;
        loop {
            let Some(offset) = memchr(b'"', &self.bytes[i..]) else {
                return Err("unterminated quoted field".to_string());
            };
            value.extend_from_slice(&self.bytes[i..i + offset]);
            i += offset + 1;
            if self.bytes.get(i) == Some(&b'"') {
                value.push(b'"');
                i += 1;
            } else {
                break;
            }
        }
        // Skip to the field terminator.
        let rest = &self.bytes[i..];
        let stop = memchr2(self.delimiter, b'\n', rest).unwrap_or(rest.len());
        let at_delimiter = rest.get(stop) == Some(&self.delimiter);
        self.pos = i + (stop + 1).min(rest.len());
        Ok((Some(to_text(&value)?), !at_delimiter))
    }
}

fn to_text(raw: &[u8]) -> std::result::Result<String, String> {
    std::str::from_utf8(raw)
        .map(str::to_owned)
        .map_err(|_| "invalid UTF-8 in table".to_string())
}

/// Options for [`write_table`].
#[derive(Debug, Clone, Copy)]
pub struct WriteOptions {
    pub delimiter: u8,
    pub gzip: bool,
}

impl WriteOptions {
    pub fn tsv() -> Self {
        WriteOptions {
            delimiter: b'\t',
            gzip: false,
        }
    }

    pub fn tsv_gz() -> Self {
        WriteOptions {
            delimiter: b'\t',
            gzip: true,
        }
    }
}

/// Write `frame` to `path`, a result of the run.
pub fn write_table(path: &Path, frame: &Frame, options: WriteOptions) -> Result<()> {
    write_whole(compress::create(path, options.gzip)?, path, frame, options)
}

/// Write `frame` to `path`, a file of the work folder of the run
/// ([`compress::create_work_file`]).
pub fn write_work_table(path: &Path, frame: &Frame, options: WriteOptions) -> Result<()> {
    let out = compress::create_work_file(path, options.gzip)?;
    write_whole(out, path, frame, options)
}

fn write_whole(
    mut out: compress::Output,
    path: &Path,
    frame: &Frame,
    options: WriteOptions,
) -> Result<()> {
    write_frame(&mut out, frame, options.delimiter).map_err(|e| Error::io(path, e))?;
    out.finish()
}

/// Plain tab-separated output.
pub fn write_tsv(path: &Path, frame: &Frame) -> Result<()> {
    write_table(path, frame, WriteOptions::tsv())
}

/// Gzip-compressed tab-separated output.
pub fn write_tsv_gz(path: &Path, frame: &Frame) -> Result<()> {
    write_table(path, frame, WriteOptions::tsv_gz())
}

fn write_frame(out: &mut dyn Write, frame: &Frame, delimiter: u8) -> std::io::Result<()> {
    write_header(out, frame, delimiter)?;
    write_rows(out, frame, delimiter)
}

fn write_header(out: &mut dyn Write, frame: &Frame, delimiter: u8) -> std::io::Result<()> {
    let mut line: Vec<u8> = Vec::with_capacity(256);
    for (i, name) in frame.names().iter().enumerate() {
        if i > 0 {
            line.push(delimiter);
        }
        push_text(&mut line, name, delimiter);
    }
    line.push(b'\n');
    out.write_all(&line)
}

fn write_rows(out: &mut dyn Write, frame: &Frame, delimiter: u8) -> std::io::Result<()> {
    let mut line: Vec<u8> = Vec::with_capacity(256);
    let columns: &[Column] = frame.columns();
    for row in 0..frame.nrows() {
        line.clear();
        for (i, column) in columns.iter().enumerate() {
            if i > 0 {
                line.push(delimiter);
            }
            match column.get(row) {
                Value::Missing => {}
                Value::Int(v) => line.extend_from_slice(v.to_string().as_bytes()),
                Value::Float(v) => line.extend_from_slice(format_float(v).as_bytes()),
                Value::Bool(v) => line.extend_from_slice(if v { b"true" } else { b"false" }),
                Value::Str(s) => push_text(&mut line, s, delimiter),
            }
        }
        line.push(b'\n');
        out.write_all(&line)?;
    }
    Ok(())
}

/// A tab-separated table written piece by piece as blocked gzip
/// ([`crate::io::bgzf`]), for tables too large to hold. The pieces must
/// have the same columns; [`BlockedTable::finish`] ends the file and
/// writes its index beside it (the name of the file followed by `.gzi`).
pub struct BlockedTable {
    path: std::path::PathBuf,
    out: crate::io::bgzf::BgzfWriter<compress::Output>,
    started: bool,
}

impl BlockedTable {
    /// Start the table at `path`. An earlier table of this name stays
    /// with its index until this one is finished with its own
    /// ([`compress::Output`]).
    pub fn create(path: &Path) -> Result<Self> {
        let out = compress::create_blocked(path)?;
        Ok(BlockedTable {
            path: path.to_path_buf(),
            out,
            started: false,
        })
    }

    /// Where the index of the table at `path` is written.
    pub fn index_path(path: &Path) -> std::path::PathBuf {
        let mut name = path.as_os_str().to_os_string();
        name.push(".gzi");
        std::path::PathBuf::from(name)
    }

    /// Add rows. The first piece also gives the header.
    pub fn write(&mut self, rows: &Frame) -> Result<()> {
        let result = (|| {
            if !self.started {
                self.started = true;
                write_header(&mut self.out, rows, b'\t')?;
            }
            write_rows(&mut self.out, rows, b'\t')
        })();
        result.map_err(|e| Error::io(&self.path, e))
    }

    /// End the table. Its index is written first: an index without its
    /// table is of no use to anyone, a table with the index of another
    /// would be.
    pub fn finish(self) -> Result<()> {
        let (out, starts) = self.out.finish().map_err(|e| Error::io(&self.path, e))?;
        let index = Self::index_path(&self.path);
        let mut listed = compress::create(&index, false)?;
        listed
            .write_all(&crate::io::bgzf::index_bytes(&starts))
            .map_err(|e| Error::io(&index, e))?;
        listed.finish()?;
        out.finish()
    }
}

/// A table written piece by piece, for tables too large to hold. The
/// pieces must have the same columns; the file is the one
/// [`write_table`] writes of all pieces put together.
pub struct TablePieces {
    path: std::path::PathBuf,
    out: compress::Output,
    delimiter: u8,
    started: bool,
}

impl TablePieces {
    pub fn create(path: &Path, options: WriteOptions) -> Result<Self> {
        Ok(TablePieces {
            path: path.to_path_buf(),
            out: compress::create(path, options.gzip)?,
            delimiter: options.delimiter,
            started: false,
        })
    }

    /// Add rows. The first piece also gives the header, so a table
    /// without rows is written as one piece without rows.
    pub fn write(&mut self, rows: &Frame) -> Result<()> {
        let result = (|| {
            if !self.started {
                self.started = true;
                write_header(&mut self.out, rows, self.delimiter)?;
            }
            write_rows(&mut self.out, rows, self.delimiter)
        })();
        result.map_err(|e| Error::io(&self.path, e))
    }

    pub fn finish(self) -> Result<()> {
        self.out.finish()
    }
}

fn push_text(line: &mut Vec<u8>, text: &str, delimiter: u8) {
    let bytes = text.as_bytes();
    let needs_quotes = bytes
        .iter()
        .any(|&b| b == delimiter || b == b'"' || b == b'\n' || b == b'\r');
    if !needs_quotes {
        line.extend_from_slice(bytes);
        return;
    }
    line.push(b'"');
    for &b in bytes {
        if b == b'"' {
            line.push(b'"');
        }
        line.push(b);
    }
    line.push(b'"');
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str) -> Frame {
        parse_table(text.as_bytes(), &ReadOptions::tsv()).unwrap()
    }

    fn render(frame: &Frame) -> String {
        let mut out = Vec::new();
        write_frame(&mut out, frame, b'\t').unwrap();
        String::from_utf8(out).unwrap()
    }

    // Reference behaviour: CSV.jl 0.10.15 on the same text.
    #[test]
    fn quoting_and_empty_fields_match_csv_jl() {
        let input = "a\tb\tc\td\te\n\"\"\t\t1.0\ttrue\t\"a\"\"b\"\nx\t\"\"\tNaN\tfalse\t\"c\td\"\ny z\tq\t2.5\ttrue\t\"e\nf\"\n";
        let frame = parse(input);
        assert_eq!(frame.strs("a").unwrap()[0].as_deref(), Some(""));
        assert_eq!(frame.strs("b").unwrap()[0], None);
        assert_eq!(frame.strs("e").unwrap()[2].as_deref(), Some("e\nf"));
        // Empty strings and missing values are both written as empty fields.
        let expected = "a\tb\tc\td\te\n\t\t1.0\ttrue\t\"a\"\"b\"\nx\t\tNaN\tfalse\t\"c\td\"\ny z\tq\t2.5\ttrue\t\"e\nf\"\n";
        assert_eq!(render(&frame), expected);
    }

    #[test]
    fn ragged_rows_blank_lines_and_duplicate_headers() {
        let frame = parse("a\ta\tb\n1\t2\n3\t4\t5\t6\n\n7\t8\t9\r\n");
        assert_eq!(frame.names(), ["a", "a_1", "b", "Column4"]);
        assert_eq!(frame.nrows(), 3);
        assert_eq!(
            frame.column("b").unwrap(),
            &Column::Int(vec![None, Some(5), Some(9)])
        );
        assert_eq!(
            frame.column("Column4").unwrap(),
            &Column::Int(vec![None, Some(6), None])
        );
    }

    /// A row is uneven when it has not as many fields as the first
    /// line. A row with more fields adds a column; the rows after it
    /// that are as long as the first line are still even.
    #[test]
    fn rows_are_compared_with_the_first_line_not_with_the_widest_row() {
        let uneven = |text: &str| {
            let options = ReadOptions::tsv();
            let path = Path::new("t.tsv");
            let rows = scan_blocks(text.as_bytes(), &options, 64, path, &mut |_| Ok(())).unwrap();
            rows.finish().unwrap().1
        };
        // (rows, line of the first of them)
        assert_eq!(uneven("a\tb\n1\t2\n3\t4\n"), None);
        assert_eq!(uneven("a\tb\n1\t2\t9\n3\t4\n5\t6\n7\t8\n"), Some((1, 2)));
        assert_eq!(uneven("a\tb\n1\t2\n3\t4\t9\n5\n7\t8\n"), Some((2, 3)));
        // The table is as wide as its widest row all the same.
        let frame = parse("a\tb\n1\t2\t9\n3\t4\n");
        assert_eq!(frame.names(), ["a", "b", "Column3"]);
        assert_eq!(
            frame.column("Column3").unwrap(),
            &Column::Int(vec![Some(9), None])
        );
    }

    /// Where the place of a row says something, a blank line keeps it:
    /// it is a row of empty cells, also at the border of two pieces of
    /// the file. Blank lines before the header are passed over.
    #[test]
    fn blank_lines_are_rows_when_asked() {
        let options = ReadOptions::tsv().blank_lines_as_rows();
        let text = "\n\na\tb\nx\t1\n\n\r\ny\t2\n\n";
        let frame = parse_table(text.as_bytes(), &options).unwrap();
        assert_eq!(frame.names(), ["a", "b"]);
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
        // The same table read in pieces of a few bytes.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.tsv");
        for block in [1, 2, 3, 5, 64] {
            let pieces = read_blocks(text.as_bytes(), &options, block, &path).unwrap();
            assert_eq!(
                pieces.strs("a").unwrap(),
                frame.strs("a").unwrap(),
                "{block}"
            );
            assert_eq!(pieces.nrows(), 5);
        }
        // Without the option the same lines are passed over, as before.
        assert_eq!(parse(text).nrows(), 2);
    }

    /// With `all_text` every cell is the text that stands in the file,
    /// also in a column opened by a row with more fields than the header.
    #[test]
    fn every_cell_is_text_when_asked() {
        let text = "a\tb\n1.50\t1e400\n2\ttrue\t7.0\n";
        let frame = parse_table(text.as_bytes(), &ReadOptions::tsv().all_text()).unwrap();
        let cells = |name: &str| -> Vec<Option<String>> { frame.strs(name).unwrap().to_vec() };
        assert_eq!(
            cells("a"),
            [Some("1.50".to_string()), Some("2".to_string())]
        );
        assert_eq!(
            cells("b"),
            [Some("1e400".to_string()), Some("true".to_string())]
        );
        assert_eq!(cells("Column3"), [None, Some("7.0".to_string())]);
        // Read as numbers, the first column is written as 1.5 and 2.0.
        assert_eq!(
            parse(text).column("a").unwrap(),
            &Column::from_floats([1.5, 2.0])
        );
    }

    #[test]
    fn low_cardinality_text_columns_are_pooled() {
        let mut text = String::from("s\tn\tu\n");
        for i in 1..=30 {
            text.push_str(&format!(
                "{}\t{}\tu{}\n",
                if i % 3 == 0 { "zz" } else { "aa" },
                i % 4,
                i
            ));
        }
        let frame = parse(&text);
        let pool = frame
            .pool_at(0)
            .expect("two levels in thirty rows are pooled");
        assert_eq!(
            pool.as_slice(),
            [Some("aa".to_string()), Some("zz".to_string())]
        );
        assert!(
            frame.pool_at(1).is_none(),
            "numeric columns are never pooled"
        );
        assert!(
            frame.pool_at(2).is_none(),
            "all-distinct text is not pooled"
        );
        // Two levels in six rows: (2 - 1) / 6 <= 0.2, pooled; in two rows not.
        assert!(parse("s\na\nb\na\nb\na\nb\n").pool_at(0).is_some());
        assert!(parse("s\na\nb\n").pool_at(0).is_none());
    }

    #[test]
    fn delimiter_is_detected_and_limit_applies() {
        let frame =
            parse_table(b"x,y\n1,2\n3,4\n", &ReadOptions::default().limit(Some(1))).unwrap();
        assert_eq!(frame.names(), ["x", "y"]);
        assert_eq!(frame.nrows(), 1);
    }

    #[test]
    fn text_columns_are_not_inferred() {
        let options = ReadOptions::tsv().text_column("label");
        let frame = parse_table(b"well\tlabel\n1\t12\n", &options).unwrap();
        assert_eq!(frame.strs("label").unwrap()[0].as_deref(), Some("12"));
        assert_eq!(frame.column("well").unwrap(), &Column::from_ints([1]));
    }

    #[test]
    fn donors_are_names_whatever_they_look_like() {
        // Numbered donors, donors written like decimal numbers, and one
        // called like a truth value: every reader gives the cells back.
        let text = b"well\tcase\tcount\n1\t101\t5\n2\t12.10\t6\n3\t007\t7\n4\ttrue\t8\n";
        for options in [ReadOptions::tsv(), ReadOptions::default()] {
            let frame = parse_table(text, &options).unwrap();
            let donors: Vec<&str> = frame
                .strs(DONOR_COLUMN)
                .unwrap()
                .iter()
                .map(|cell| cell.as_deref().unwrap())
                .collect();
            assert_eq!(donors, ["101", "12.10", "007", "true"]);
            assert_eq!(
                frame.column("count").unwrap(),
                &Column::from_ints([5, 6, 7, 8])
            );
        }
    }

    #[test]
    fn a_line_that_repeats_the_names_of_the_columns_is_no_row() {
        // Two tables written one after another, as `cat` does it: the
        // first line of the second is no read of a donor called "case".
        let text = b"well\tcase\tcount\n1\tD1\t5\nwell\tcase\tcount\n2\tD2\t6\nwell\tcase\tcount\n";
        let options = ReadOptions::tsv();
        let mut rows = Rows::new(&options);
        rows.take(text).unwrap();
        assert_eq!(rows.repeated(), Some((2, 3)));
        let (frame, uneven) = rows.finish().unwrap();
        assert_eq!(uneven, None);
        assert_eq!(frame.nrows(), 2);
        // The wells are still numbers: no cell of the column is a name.
        assert_eq!(frame.column("well").unwrap(), &Column::from_ints([1, 2]));
        assert_eq!(frame.column("count").unwrap(), &Column::from_ints([5, 6]));

        // A row that is uneven is still counted at its line of the file.
        let mut rows = Rows::new(&options);
        rows.take(b"a\tb\n1\t2\na\tb\n3\n").unwrap();
        assert_eq!(rows.repeated(), Some((1, 3)));
        assert_eq!(rows.first_ragged, Some(4));

        // One name alone can be a value of its column, and names that
        // were given with the options stand in no line of the file.
        let frame = parse_table(b"case\ncase\nD1\n", &options).unwrap();
        assert_eq!(frame.nrows(), 2);
        let named = ReadOptions::tsv().header(&["a", "b"]);
        let frame = parse_table(b"a\tb\n1\t2\n", &named).unwrap();
        assert_eq!(frame.nrows(), 2);
    }

    #[test]
    fn a_table_read_in_blocks_is_the_table_read_in_one_piece() {
        let texts = [
            "a\tb\tc\n1\tx\t0.5\n2\ty\t1.5\n3\tz\t\n",
            // No line end after the last row; Windows line ends; blank lines.
            "a\tb\n1\tx\n2\ty",
            "a\tb\r\n1\tx\r\n\r\n2\ty\r\n",
            // A byte order mark, rows with too few and too many fields.
            "\u{feff}a\tb\n1\n2\ty\tz\n3\tw\n",
            // Quotes, with a line break and a tab inside a field.
            "a\tb\n1\t\"two\nlines\"\n2\t\"tab\there\"\n3\tplain\n",
            // Quotes only far into the file.
            "a\tb\n1\tx\n2\ty\n3\tz\n4\t\"q\nr\"\n5\tv\n",
            "a,b\n1,x\n2,y\n",
            "a\tb\n",
            "",
        ];
        for text in texts {
            for limit in [None, Some(2)] {
                let mut options = ReadOptions::tsv();
                options.delimiter = None;
                options.limit = limit;
                let whole = parse_table(text.as_bytes(), &options).unwrap();
                for block in [1, 2, 3, 5, 8, 13, 1000] {
                    let read =
                        read_blocks(text.as_bytes(), &options, block, Path::new("t.tsv")).unwrap();
                    assert_eq!(read.names(), whole.names(), "{text:?} in blocks of {block}");
                    assert_eq!(read.nrows(), whole.nrows(), "{text:?} in blocks of {block}");
                    for name in whole.names() {
                        assert_eq!(
                            read.column(name).unwrap(),
                            whole.column(name).unwrap(),
                            "{text:?} in blocks of {block}, column {name}"
                        );
                    }
                }
            }
        }
    }
}
