//! Writing a table. What a table is, is said in [`super`].

use std::io::Write;
use std::path::{Path, PathBuf};

use memchr::memchr3;

use super::TAB;
use crate::error::{Error, Result};
use crate::frame::{format_float, Column, Frame, Value};
use crate::io::{bgzf, compress, path::named_gz};

/// How the file of a table is written.
#[derive(Debug, Clone, Copy)]
pub struct WriteOptions {
    packed: Packed,
}

#[derive(Debug, Clone, Copy)]
enum Packed {
    /// Compressed when the name of the file ends in `.gz`, plain text
    /// under any other name: the rule for every file the program writes
    /// under a name the user chose.
    AsNamed,
    /// Compressed: for a result to whose name the command has added
    /// `.gz` ([`crate::io::path::always_gz`]).
    Gzip,
}

impl WriteOptions {
    /// A table under the name it was given: compressed when the name
    /// ends in `.gz`.
    pub fn tsv() -> Self {
        WriteOptions {
            packed: Packed::AsNamed,
        }
    }

    /// A compressed table.
    pub fn tsv_gz() -> Self {
        WriteOptions {
            packed: Packed::Gzip,
        }
    }

    fn gzip(self, path: &Path) -> bool {
        match self.packed {
            Packed::AsNamed => named_gz(path),
            Packed::Gzip => true,
        }
    }
}

/// Write `frame` to `path`, a result of the run.
pub fn write_table(path: &Path, frame: &Frame, options: WriteOptions) -> Result<()> {
    let mut table = TablePieces::create(path, options)?;
    table.write(frame)?;
    table.finish()
}

/// Write `frame` to `path`, a file of the work folder of the run
/// ([`compress::create_work_file`]).
pub fn write_work_table(path: &Path, frame: &Frame, options: WriteOptions) -> Result<()> {
    let mut table = TablePieces {
        lines: Lines::new(path),
        out: compress::create_work_file(path, options.gzip(path))?,
    };
    table.write(frame)?;
    table.finish()
}

/// Write a table under the name it was given: compressed when the name
/// ends in `.gz`, plain text otherwise.
pub fn write_tsv(path: &Path, frame: &Frame) -> Result<()> {
    write_table(path, frame, WriteOptions::tsv())
}

/// Write a compressed table.
pub fn write_tsv_gz(path: &Path, frame: &Frame) -> Result<()> {
    write_table(path, frame, WriteOptions::tsv_gz())
}

/// The lines of a table as they are written, piece by piece: the names
/// of the columns once, then the rows of every piece. Every piece must
/// have the columns of the first, and nothing may be written that would
/// be read back as another table: no name and no cell holds a tab or a
/// line end, and no row of several cells repeats the first line (such a
/// line is read as the first line of a second table, [`super`]).
struct Lines {
    path: PathBuf,
    /// The names of the columns, once the first piece was written.
    names: Option<Vec<String>>,
    /// The first line as it was written, without its end, when the
    /// table has several columns.
    first_line: Option<Vec<u8>>,
    /// How many rows were written.
    rows: usize,
    line: Vec<u8>,
}

impl Lines {
    fn new(path: &Path) -> Self {
        Lines {
            path: path.to_path_buf(),
            names: None,
            first_line: None,
            rows: 0,
            line: Vec::with_capacity(256),
        }
    }

    fn refused(&self, what: String) -> Error {
        Error::invalid(format!("{} cannot be written: {what}", self.path.display()))
    }

    fn write(&mut self, out: &mut dyn Write, piece: &Frame) -> Result<()> {
        match &self.names {
            Some(names) if names == piece.names() => {}
            Some(names) => {
                return Err(self.refused(format!(
                    "its rows do not all have the same columns. The table began with the columns {}, and rows follow with the columns {}",
                    names.join(", "),
                    piece.names().join(", ")
                )));
            }
            None => self.write_names(out, piece.names())?,
        }
        let columns: &[Column] = piece.columns();
        for row in 0..piece.nrows() {
            self.line.clear();
            for (at, column) in columns.iter().enumerate() {
                if at > 0 {
                    self.line.push(TAB);
                }
                match column.get(row) {
                    Value::Missing => {}
                    Value::Int(v) => self.line.extend_from_slice(v.to_string().as_bytes()),
                    Value::Float(v) => self.line.extend_from_slice(format_float(v).as_bytes()),
                    Value::Bool(v) => {
                        self.line
                            .extend_from_slice(if v { b"true" } else { b"false" });
                    }
                    Value::Str(text) => {
                        if let Some(found) = not_for_a_cell(text) {
                            return Err(self.refused(format!(
                                "row {} holds {found} in the column '{}', and a cell of a table cannot hold one. The cell is \"{}\"",
                                self.rows + row + 1,
                                piece.names()[at],
                                shown(text)
                            )));
                        }
                        self.line.extend_from_slice(text.as_bytes());
                    }
                }
            }
            if self.first_line.as_ref() == Some(&self.line) {
                return Err(self.refused(format!(
                    "row {} holds in every column the name of the column, and a line that repeats the first line of a table is read as the first line of a second table written behind it, not as a row",
                    self.rows + row + 1
                )));
            }
            self.line.push(b'\n');
            out.write_all(&self.line)
                .map_err(|e| Error::io(&self.path, e))?;
        }
        self.rows += piece.nrows();
        Ok(())
    }

    fn write_names(&mut self, out: &mut dyn Write, names: &[String]) -> Result<()> {
        if names.is_empty() {
            return Err(self.refused(
                "the table has no columns, and the first line of a table names them".to_string(),
            ));
        }
        self.line.clear();
        for (at, name) in names.iter().enumerate() {
            if name.is_empty() {
                return Err(self.refused(format!("column {} of the table has no name", at + 1)));
            }
            if let Some(found) = not_for_a_cell(name) {
                return Err(self.refused(format!(
                    "the name of column {} holds {found}: \"{}\"",
                    at + 1,
                    shown(name)
                )));
            }
            if at > 0 {
                self.line.push(TAB);
            }
            self.line.extend_from_slice(name.as_bytes());
        }
        if names.len() > 1 {
            self.first_line = Some(self.line.clone());
        }
        self.line.push(b'\n');
        out.write_all(&self.line)
            .map_err(|e| Error::io(&self.path, e))?;
        self.names = Some(names.to_vec());
        Ok(())
    }
}

/// What `text` holds that a cell of a table cannot hold, if anything.
fn not_for_a_cell(text: &str) -> Option<&'static str> {
    let bytes = text.as_bytes();
    memchr3(TAB, b'\n', b'\r', bytes).map(|at| match bytes[at] {
        TAB => "a tab",
        _ => "a line end",
    })
}

/// A cell for a message: tabs and line ends made visible, a long cell
/// cut short.
fn shown(text: &str) -> String {
    const SHOWN: usize = 60;
    let mut shown: String = text
        .chars()
        .take(SHOWN)
        .flat_map(|c| match c {
            '\t' => "<TAB>".chars().collect::<Vec<_>>(),
            '\n' => "<LF>".chars().collect(),
            '\r' => "<CR>".chars().collect(),
            other => vec![other],
        })
        .collect();
    if text.chars().count() > SHOWN {
        shown.push_str("...");
    }
    shown
}

/// A table written piece by piece, for tables too large to hold. The
/// pieces must have the same columns; the file is the one
/// [`write_table`] writes of all pieces put together.
pub struct TablePieces {
    lines: Lines,
    out: compress::Output,
}

impl TablePieces {
    pub fn create(path: &Path, options: WriteOptions) -> Result<Self> {
        Ok(TablePieces {
            lines: Lines::new(path),
            out: compress::create(path, options.gzip(path))?,
        })
    }

    /// Add rows. The first piece also gives the names of the columns, so
    /// a table without rows is written as one piece without rows.
    pub fn write(&mut self, rows: &Frame) -> Result<()> {
        self.lines.write(&mut self.out, rows)
    }

    pub fn finish(self) -> Result<()> {
        self.out.finish()
    }
}

/// A table written piece by piece as blocked gzip
/// ([`crate::io::bgzf`]), for tables too large to hold. The pieces must
/// have the same columns; [`BlockedTable::finish`] ends the file and
/// writes its index beside it (the name of the file followed by `.gzi`).
pub struct BlockedTable {
    lines: Lines,
    out: bgzf::BgzfWriter<compress::Output>,
}

impl BlockedTable {
    /// Start the table at `path`. An earlier table of this name stays
    /// with its index until this one is finished with its own
    /// ([`compress::Output`]).
    pub fn create(path: &Path) -> Result<Self> {
        let out = compress::create_blocked(path)?;
        Ok(BlockedTable {
            lines: Lines::new(path),
            out,
        })
    }

    /// Where the index of the table at `path` is written.
    pub fn index_path(path: &Path) -> PathBuf {
        let mut name = path.as_os_str().to_os_string();
        name.push(".gzi");
        PathBuf::from(name)
    }

    /// Add rows. The first piece also gives the names of the columns.
    pub fn write(&mut self, rows: &Frame) -> Result<()> {
        self.lines.write(&mut self.out, rows)
    }

    /// End the table. Its index is written first: an index without its
    /// table is of no use to anyone, a table with the index of another
    /// would be.
    pub fn finish(self) -> Result<()> {
        let path = self.lines.path;
        let (out, starts) = self.out.finish().map_err(|e| Error::io(&path, e))?;
        let index = Self::index_path(&path);
        let mut listed = compress::create(&index, false)?;
        listed
            .write_all(&bgzf::index_bytes(&starts))
            .map_err(|e| Error::io(&index, e))?;
        listed.finish()?;
        out.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::tsv::{read_table, ReadOptions};

    fn written(frames: &[&Frame]) -> Result<String> {
        let mut lines = Lines::new(Path::new("out.tsv"));
        let mut out: Vec<u8> = Vec::new();
        for frame in frames {
            lines.write(&mut out, frame)?;
        }
        Ok(String::from_utf8(out).unwrap_or_default())
    }

    fn text_column(cells: &[Option<&str>]) -> Column {
        Column::Str(cells.iter().map(|cell| cell.map(str::to_string)).collect())
    }

    #[test]
    fn a_table_is_written_as_its_definition_says() {
        let frame = Frame::from_columns([
            ("name", text_column(&[Some("\"dq\""), None, Some("a b")])),
            ("count", Column::Int(vec![Some(7), Some(-3), None])),
            ("share", Column::Float(vec![Some(0.5), None, Some(1.0)])),
            ("kept", Column::Bool(vec![Some(true), Some(false), None])),
        ])
        .unwrap();
        assert_eq!(
            written(&[&frame]).unwrap(),
            "name\tcount\tshare\tkept\n\"dq\"\t7\t0.5\ttrue\n\t-3\t\tfalse\na b\t\t1.0\t\n"
        );
        // A table without rows is its first line.
        assert_eq!(
            written(&[&frame.take(&[])]).unwrap(),
            "name\tcount\tshare\tkept\n"
        );
    }

    #[test]
    fn what_is_written_is_read_back_as_the_same_table() {
        let dir = tempfile::tempdir().unwrap();
        // One column with empty cells at the start, in the middle and
        // at the end; cells with quotes, blanks and commas.
        let one = Frame::from_columns([(
            "note",
            text_column(&[None, Some("\"q\""), None, Some(" a,b "), Some("\""), None]),
        )])
        .unwrap();
        let two = Frame::from_columns([
            ("id", text_column(&[Some("007"), Some("1.50"), None])),
            ("note", text_column(&[None, Some("'x'"), None])),
        ])
        .unwrap();
        for (name, frame) in [("one.tsv", &one), ("two.tsv.gz", &two), ("three.tsv", &two)] {
            let path = dir.path().join(name);
            write_tsv(&path, frame).unwrap();
            let read = read_table(&path, &ReadOptions::tsv().all_text()).unwrap();
            assert_eq!(&read, frame, "{name}");
        }
    }

    #[test]
    fn a_name_that_ends_in_gz_is_written_compressed_and_no_other() {
        let dir = tempfile::tempdir().unwrap();
        let frame = Frame::from_columns([("a", Column::from_ints([1]))]).unwrap();
        let starts_as_gzip = |name: &str, options: Option<WriteOptions>| {
            let path = dir.path().join(name);
            match options {
                Some(options) => write_table(&path, &frame, options).unwrap(),
                None => write_tsv(&path, &frame).unwrap(),
            }
            std::fs::read(&path).unwrap().starts_with(&[0x1f, 0x8b])
        };
        assert!(!starts_as_gzip("plain.tsv", None));
        assert!(starts_as_gzip("packed.tsv.gz", None));
        assert!(starts_as_gzip(
            "packed2.tsv.gz",
            Some(WriteOptions::tsv_gz())
        ));
        assert!(!starts_as_gzip("plain2.tsv", Some(WriteOptions::tsv())));
    }

    #[test]
    fn what_would_be_read_as_another_table_is_not_written() {
        let with = |cell: &str| {
            Frame::from_columns([("a", text_column(&[Some("fine"), Some(cell)]))]).unwrap()
        };
        let tab = written(&[&with("x\ty")]).unwrap_err().to_string();
        assert_eq!(
            tab,
            "out.tsv cannot be written: row 2 holds a tab in the column 'a', and a cell of a table cannot hold one. The cell is \"x<TAB>y\""
        );
        let line_end = written(&[&with("x\ny")]).unwrap_err().to_string();
        assert!(
            line_end.contains("row 2 holds a line end in the column 'a'"),
            "{line_end}"
        );
        assert!(written(&[&with("x\ry")]).is_err());
        // The row is counted over all pieces.
        let second = written(&[&with("fine"), &with("x\ty")])
            .unwrap_err()
            .to_string();
        assert!(second.contains("row 4 holds a tab"), "{second}");
        // Names are held to the same.
        let named = |name: &str| Frame::from_columns([(name, text_column(&[Some("x")]))]).unwrap();
        let error = written(&[&named("a\tb")]).unwrap_err().to_string();
        assert!(
            error.contains("the name of column 1 holds a tab"),
            "{error}"
        );
        let error = written(&[&named("")]).unwrap_err().to_string();
        assert!(
            error.contains("column 1 of the table has no name"),
            "{error}"
        );
        let error = written(&[&Frame::new()]).unwrap_err().to_string();
        assert!(error.contains("the table has no columns"), "{error}");
        // A row of several cells that repeats the first line would be
        // read as the first line of a second table; in a table of one
        // column such a row is a row.
        let pair = |a: &str, b: &str| {
            Frame::from_columns([
                ("a", text_column(&[Some(a)])),
                ("b", text_column(&[Some(b)])),
            ])
            .unwrap()
        };
        let error = written(&[&pair("x", "y"), &pair("a", "b")])
            .unwrap_err()
            .to_string();
        assert!(
            error.starts_with(
                "out.tsv cannot be written: row 2 holds in every column the name of the column"
            ),
            "{error}"
        );
        assert_eq!(
            written(&[&pair("a", "x"), &pair("x", "b")]).unwrap(),
            "a\tb\na\tx\nx\tb\n"
        );
        assert_eq!(written(&[&named("a")]).unwrap(), "a\nx\n");
        assert_eq!(written(&[&with("a")]).unwrap(), "a\nfine\na\n");
    }

    #[test]
    fn every_piece_must_have_the_columns_of_the_first() {
        let piece = |names: &[&str]| {
            Frame::from_columns(names.iter().map(|name| (*name, text_column(&[Some("x")]))))
                .unwrap()
        };
        let same = written(&[&piece(&["a", "b"]), &piece(&["a", "b"])]).unwrap();
        assert_eq!(same, "a\tb\nx\tx\nx\tx\n");
        let wider = written(&[&piece(&["a", "b"]), &piece(&["a", "b", "c"])])
            .unwrap_err()
            .to_string();
        assert!(
            wider.contains(
                "The table began with the columns a, b, and rows follow with the columns a, b, c"
            ),
            "{wider}"
        );
        assert!(written(&[&piece(&["a", "b"]), &piece(&["b", "a"])]).is_err());
    }
}
