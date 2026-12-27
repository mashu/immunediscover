//! Checking the files named on the command line before any work starts.
//!
//! A command lists the files it is about to read as [`Input`]s and calls
//! [`check`]. Only the first lines of every file are looked at, so the
//! check costs nothing next to the work that follows. Every problem is
//! reported with the file, what the file is for and what to do about it;
//! when two files look like each other's kind, the error says that they
//! may have been given in the wrong order.
//!
//! Then the command names what it writes, by the names the files will
//! have: its results with [`check_output`] or [`check_output_gz`], and
//! what it writes beside them with [`check_written`]. All of this comes
//! before the command opens a file to work on it: the record of the run
//! ([`super::record`]) hears of every file here, refuses the command
//! line that would make one file two things (read and written, a result
//! and the log), and tells the command when its result is already there.

use std::io::Read;
use std::path::{Path, PathBuf};

use super::compress::{lacks_end, open_maybe_gzip, open_reads};
use super::path::{always_gz, without_gz};
use super::tsv;
use crate::error::{describe_io, Error, Result};
use crate::logging::some_of;

/// How much of a file is looked at.
const LOOKED_AT: u64 = 1 << 20;
/// How many lines of that are kept.
const LINES: usize = 4;
/// Longest piece of a file quoted in a message.
const QUOTED: usize = 60;

/// The kind of file a command expects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Fasta,
    Fastq,
    /// Reads with or without qualities: FASTQ or FASTA.
    Reads,
    Table,
}

impl Kind {
    /// Whether a file seen to be of kind `seen` is of this kind.
    fn takes(self, seen: Kind) -> bool {
        self == seen || (self == Kind::Reads && matches!(seen, Kind::Fasta | Kind::Fastq))
    }

    /// Whether such a file comes from a sequencing run, and not from this
    /// program or from the person who runs it.
    fn is_of_a_run(self) -> bool {
        matches!(self, Kind::Fastq | Kind::Reads)
    }

    fn expected(self) -> &'static str {
        match self {
            Kind::Fasta => {
                "a FASTA file is expected here (every sequence under a line like \">IGHV1-69*01\")"
            }
            Kind::Fastq => "a FASTQ file is expected here (reads with their qualities)",
            Kind::Reads => "a file of reads is expected here (FASTQ or FASTA)",
            Kind::Table => {
                "a table is expected here (tab-separated, column names in the first line)"
            }
        }
    }
}

/// One file a command is about to read.
#[derive(Debug, Clone)]
pub struct Input<'a> {
    path: &'a Path,
    role: &'a str,
    kind: Kind,
    columns: Vec<&'a str>,
    written_by: Option<&'a str>,
    may_be_empty: bool,
    or_comma_separated: bool,
}

impl<'a> Input<'a> {
    fn new(path: &'a Path, role: &'a str, kind: Kind) -> Self {
        Input {
            path,
            role,
            kind,
            columns: Vec::new(),
            written_by: None,
            may_be_empty: false,
            or_comma_separated: false,
        }
    }

    /// A FASTA file; `role` says what it is for ("known alleles").
    pub fn fasta(path: &'a Path, role: &'a str) -> Self {
        Self::new(path, role, Kind::Fasta)
    }

    /// Reads of a sequencing run, as FASTQ or FASTA.
    pub fn reads(path: &'a Path, role: &'a str) -> Self {
        Self::new(path, role, Kind::Reads)
    }

    /// A FASTQ file.
    pub fn fastq(path: &'a Path, role: &'a str) -> Self {
        Self::new(path, role, Kind::Fastq)
    }

    /// A table of the program: tab-separated, the names of its columns
    /// in the first line ([`super::tsv`]).
    pub fn table(path: &'a Path, role: &'a str) -> Self {
        Self::new(path, role, Kind::Table)
    }

    /// The table may also be comma-separated, as a spreadsheet program
    /// saves a sheet: for the files that are read that way
    /// ([`super::tsv::ReadOptions::default`]).
    pub fn or_comma_separated(mut self) -> Self {
        self.or_comma_separated = true;
        self
    }

    /// Columns the table must have.
    pub fn columns(mut self, columns: &[&'a str]) -> Self {
        self.columns.extend_from_slice(columns);
        self
    }

    /// The command that writes such a file, named in the messages.
    pub fn written_by(mut self, command: &'a str) -> Self {
        self.written_by = Some(command);
        self
    }

    /// Accept a table without rows, or a FASTA file without sequences.
    /// A FASTA file without sequences is a file that holds nothing, or
    /// names without sequences; a table without rows still has its first
    /// line, so a table that holds nothing at all is never accepted.
    pub fn may_be_empty(mut self) -> Self {
        self.may_be_empty = true;
        self
    }

    fn origin(&self) -> String {
        match self.written_by {
            Some(command) => {
                let program = crate::logging::program::name();
                format!(" It should be the file written by `{program} {command}`.")
            }
            None => String::new(),
        }
    }
}

/// What the first lines of a file show it to be.
#[derive(Debug, PartialEq)]
enum Seen {
    Fasta {
        sequence: bool,
    },
    Fastq,
    /// The first line of the file as it stands, and whether a line
    /// follows it. What its columns are called depends on what separates
    /// them, which the file alone does not always say.
    Table {
        first_line: String,
        rows: bool,
    },
    /// Text that looks like none of the above: several words without a
    /// tab or a comma, or a line of bases.
    Text {
        first_line: String,
        rows: bool,
    },
    Empty,
    NotText,
}

impl Seen {
    fn kind(&self) -> Option<Kind> {
        match self {
            Seen::Fasta { .. } => Some(Kind::Fasta),
            Seen::Fastq => Some(Kind::Fastq),
            Seen::Table { .. } => Some(Kind::Table),
            _ => None,
        }
    }

    fn described(&self) -> String {
        match self {
            Seen::Fasta { .. } => "this is a FASTA file".to_string(),
            Seen::Fastq => "this is a FASTQ file".to_string(),
            Seen::Table { first_line, .. } if first_line.trim().is_empty() => {
                "its first line is empty".to_string()
            }
            Seen::Table { first_line, .. } => {
                // Named as they are most likely meant, for a message.
                let separator = tsv::separator_of(first_line.as_bytes());
                let columns: Vec<&str> = first_line.split(char::from(separator)).collect();
                format!("this is a table (columns: {})", listed(&columns))
            }
            Seen::Text { first_line, .. } => {
                format!("its first line is \"{}\"", shortened(first_line))
            }
            Seen::Empty => "the file is empty".to_string(),
            Seen::NotText => "this is not a text file".to_string(),
        }
    }
}

/// The first few names of a list, for a message ([`some_of`]).
fn listed<S: AsRef<str>>(names: &[S]) -> String {
    const SHOWN: usize = 12;
    some_of(names, SHOWN)
}

fn shortened(line: &str) -> String {
    let mut text: String = line.chars().take(QUOTED).collect();
    if line.chars().count() > QUOTED {
        text.push_str("...");
    }
    text.replace('\t', "<TAB>")
}

/// Look at the start of a file that is asked for as a file of `kind`.
/// `Err` holds the reason it cannot be read.
fn look(path: &Path, kind: Kind) -> std::result::Result<Seen, String> {
    let metadata = std::fs::metadata(path).map_err(|e| match e.kind() {
        std::io::ErrorKind::NotFound => {
            let folder = std::env::current_dir()
                .map(|d| format!(" (looked for from the folder {})", d.display()))
                .unwrap_or_default();
            format!("there is no such file{folder}")
        }
        _ => describe_io(&e),
    })?;
    if metadata.is_dir() {
        return Err("this is a folder, not a file".to_string());
    }
    if !metadata.is_file() {
        return Err(
            "this is a pipe or a device, which can be read only once, and the program reads its files more than once; write what comes out of it to a file, and give that"
                .to_string(),
        );
    }
    if metadata.len() == 0 {
        return Ok(Seen::Empty);
    }
    let opened = if kind.is_of_a_run() {
        open_reads(path)
    } else {
        open_maybe_gzip(path)
    };
    let reader = opened.map_err(|e| match e {
        Error::Io { source, .. } => describe_io(&source),
        other => other.to_string(),
    })?;
    let mut bytes = Vec::new();
    reader
        .take(LOOKED_AT)
        .read_to_end(&mut bytes)
        .map_err(|e| format!("the file cannot be unpacked; it seems to be damaged ({e})"))?;
    let complete = (bytes.len() as u64) < LOOKED_AT;
    if bytes.starts_with(&[0xFF, 0xFE]) || bytes.starts_with(&[0xFE, 0xFF]) {
        return Err(
            "the file is saved as UTF-16 (\"Unicode text\" in Excel); save it again as tab-separated text in UTF-8"
                .to_string(),
        );
    }
    // Spreadsheet programs put a byte-order mark before the first name.
    if bytes.starts_with(&[0xEF, 0xBB, 0xBF]) {
        bytes.drain(..3);
    }
    if bytes.contains(&0) {
        return Ok(Seen::NotText);
    }
    let line_of = |at: usize| 1 + bytes[..at].iter().filter(|&&byte| byte == b'\n').count();
    // A carriage return ends a line only together with a line feed. The
    // last byte that was read may be the first half of such a line end.
    let alone = memchr::memchr_iter(b'\r', &bytes).find(|&at| match bytes.get(at + 1) {
        Some(&next) => next != b'\n',
        None => complete,
    });
    if let Some(at) = alone {
        return Err(format!("{}.", tsv::carriage_return(line_of(at))));
    }
    let text = match std::str::from_utf8(&bytes) {
        Ok(text) => text,
        Err(e) => {
            // A character may be cut at the end of what was read.
            let cut = !complete && e.error_len().is_none();
            match std::str::from_utf8(&bytes[..e.valid_up_to()]) {
                Ok(text) if cut => text,
                _ => return Err(format!("{}.", tsv::not_utf8(line_of(e.valid_up_to())))),
            }
        }
    };
    let all: Vec<&str> = text.lines().collect();
    let mut lines: Vec<&str> = all
        .iter()
        .copied()
        .filter(|line| !line.trim().is_empty())
        .take(LINES)
        .collect();
    // The last line may be cut off in the middle; it is only counted.
    if !complete && lines.len() > 1 && lines.len() < LINES {
        lines.pop();
    }
    let Some(&first) = lines.first() else {
        return Ok(Seen::Empty);
    };
    if first.starts_with('>') {
        return Ok(Seen::Fasta {
            sequence: lines.get(1).is_some_and(|line| !line.starts_with('>')),
        });
    }
    // A FASTQ record: name, bases, '+', qualities. A read without bases
    // (left by a trimming program) has empty lines for bases and
    // qualities, which were skipped above, so that '+' follows the name.
    let plus_at = |i: usize| lines.get(i).is_some_and(|line| line.starts_with('+'));
    if first.starts_with('@') && (plus_at(2) || plus_at(1)) {
        return Ok(Seen::Fastq);
    }
    // A table, or other text. The first line of a table is the first
    // line of the file, and every line after it is a row.
    let first_line = all.first().copied().unwrap_or_default().to_string();
    let rows = all.len() > 1;
    let separated = first.contains('\t') || first.contains(',');
    let nucleotides = first.len() > 20 && first.bytes().all(|b| b"ACGTNacgtn".contains(&b));
    // One word in the first line is a table with one column.
    if separated || (!nucleotides && !first.contains(' ')) {
        Ok(Seen::Table { first_line, rows })
    } else {
        Ok(Seen::Text { first_line, rows })
    }
}

/// Whether the file starts like a FASTA file. `false` also when it cannot
/// be read; the check that follows says why.
pub fn is_fasta(path: &Path) -> bool {
    matches!(look(path, Kind::Reads), Ok(Seen::Fasta { .. }))
}

/// What is wrong with one input, if anything, and what it was seen to be.
fn judge(input: &Input) -> (Option<String>, Option<Kind>) {
    let seen = match look(input.path, input.kind) {
        Ok(seen) => seen,
        Err(reason) => return (Some(reason), None),
    };
    // A first line of several words is the first line of a table with
    // one column, when a table is what is asked for.
    let seen = match (seen, input.kind) {
        (Seen::Text { first_line, rows }, Kind::Table) => Seen::Table { first_line, rows },
        (seen, _) => seen,
    };
    let kind = seen.kind();
    let problem = match (&seen, input.kind) {
        // A FASTA file without sequences holds nothing at all.
        (Seen::Empty, Kind::Fasta | Kind::Reads) if input.may_be_empty => None,
        (Seen::Empty, _) => Some(format!("the file is empty.{}", input.origin())),
        (Seen::Fasta { sequence }, Kind::Fasta | Kind::Reads) => (!sequence && !input.may_be_empty)
            .then(|| "the first name is followed by no sequence".to_string()),
        (Seen::Fastq, Kind::Fastq | Kind::Reads) => None,
        (Seen::Table { first_line, rows }, Kind::Table) => judge_table(input, first_line, *rows)
            .map(|problem| format!("{problem}{}", input.origin())),
        (seen, expected) => Some(format!(
            "{}, but {}.{}",
            seen.described(),
            expected.expected(),
            input.origin()
        )),
    };
    (problem, kind)
}

/// What is wrong with a table whose first line is `first_line`, if
/// anything. The line is read as the reader of the table will read it.
fn judge_table(input: &Input, first_line: &str, rows: bool) -> Option<String> {
    let separator = if input.or_comma_separated {
        tsv::separator_of(first_line.as_bytes())
    } else {
        tsv::TAB
    };
    let columns = match tsv::names_of_first_line(first_line.as_bytes(), separator) {
        Ok(columns) => columns,
        Err(reason) => return Some(format!("{reason}.")),
    };
    let missing: Vec<&str> = input
        .columns
        .iter()
        .copied()
        .filter(|wanted| !columns.iter().any(|c| c == wanted))
        .collect();
    if !missing.is_empty() {
        let (noun, verb) = if missing.len() == 1 {
            ("column", "is")
        } else {
            ("columns", "are")
        };
        // Commas where tabs are expected: the names stand in the first
        // line, but as one name.
        let commas = if separator == tsv::TAB
            && !first_line.contains('\t')
            && first_line.contains(',')
        {
            " The first line holds commas and no tab: the file seems to be comma-separated, and the tables of this program are tab-separated. Save it as tab-separated text."
        } else {
            ""
        };
        // Columns of an earlier version under their old names.
        let renamed: String = missing
            .iter()
            .filter_map(|wanted| crate::renamed::column_note(wanted, &columns))
            .map(|note| format!(" {note}."))
            .collect();
        return Some(format!(
            "the {noun} {} {verb} missing. The table has: {}.{renamed}{commas}",
            listed(&missing),
            listed(&columns),
        ));
    }
    (!rows && !input.may_be_empty).then(|| "the table has column names but no rows.".to_string())
}

/// Check every input; all problems are reported together. The inputs
/// are noted for the record of the run.
pub fn check(inputs: &[Input]) -> Result<()> {
    for input in inputs {
        super::record::reads(input.path)?;
    }
    let judged: Vec<(Option<String>, Option<Kind>)> = inputs.iter().map(judge).collect();
    let mut problems = Vec::new();
    let mut misplaced = false;
    for (i, (input, (problem, seen))) in inputs.iter().zip(&judged).enumerate() {
        let Some(problem) = problem else { continue };
        problems.push(format!(
            "{} ({}): {problem}",
            input.path.display(),
            input.role
        ));
        // The file is of the kind another argument asks for.
        misplaced |= seen.is_some_and(|seen| {
            !input.kind.takes(seen)
                && inputs
                    .iter()
                    .enumerate()
                    .any(|(j, other)| j != i && other.kind.takes(seen))
        });
    }
    if problems.is_empty() {
        for input in inputs {
            if input.kind.is_of_a_run() && lacks_end(input.path) {
                crate::warn!(
                    "{} ({}) lacks the block that programs put at the end of such a file (blocked gzip). Some programs of sequencing instruments leave it out, and the file is then complete; but a file that was cut off while it was copied can look the same. Compare its size or checksum with the original if you are not sure",
                    input.path.display(),
                    input.role
                );
            }
        }
        Ok(())
    } else {
        Err(Error::Inputs {
            problems,
            misplaced,
        })
    }
}

fn output_problem(path: &Path, text: String) -> Error {
    Error::Inputs {
        problems: vec![format!("{} (output): {text}", path.display())],
        misplaced: false,
    }
}

/// Check that a file of the name `path` can be written: it is no folder
/// and the folder it lies in is there.
fn writable(path: &Path) -> Result<()> {
    if path.is_dir() {
        return Err(output_problem(
            path,
            "this is a folder; give the name of the file to write".to_string(),
        ));
    }
    let folder = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    };
    if !folder.is_dir() {
        return Err(output_problem(
            path,
            format!(
                "the folder {} does not exist; create it first",
                folder.display()
            ),
        ));
    }
    Ok(())
}

/// Check the result a command names `output` and writes to a file of
/// that very name: its folder exists, and it is none of the files
/// `inputs` that are read. (A command may list its other results there
/// as well: no two results are written to one file.)
///
/// The result is noted for the record of the run, which is kept beside
/// the first result a command names; when that record says that this
/// very run was made before, the command stops with
/// [`Error::AlreadyDone`] ([`super::record`]).
pub fn check_output(output: &Path, inputs: &[&Path]) -> Result<()> {
    check_named(output, output, output, inputs)
}

/// [`check_output`] for a result that is written gzip-compressed, with
/// `.gz` added to its name where the name does not end in it: the file
/// that is written is checked, and so is the name that was given. The
/// result is named without `.gz` ([`without_gz`]): `exact.tsv` and
/// `exact.tsv.gz` are one result, with one record.
pub fn check_output_gz(output: &Path, inputs: &[&Path]) -> Result<()> {
    let written = always_gz(output);
    check_named(output, &written, &without_gz(&written), inputs)
}

/// Check the result given as `output`, written to `written` and named
/// `result`.
fn check_named(output: &Path, written: &Path, result: &Path, inputs: &[&Path]) -> Result<()> {
    let names: &[&Path] = if written == output {
        &[output]
    } else {
        &[output, written]
    };
    for name in names {
        writable(name)?;
    }
    // What a command lists to keep its results apart is known to the
    // record as a result; the rest are the files that are read.
    let (results, read): (Vec<&Path>, Vec<&Path>) = inputs
        .iter()
        .copied()
        .partition(|path| super::record::is_result(path));
    let same = super::record::same_file;
    for name in names {
        if read.iter().any(|input| same(input, name)) {
            return Err(output_problem(
                name,
                "this is also an input file and would be overwritten; choose another name"
                    .to_string(),
            ));
        }
        if results.iter().any(|result| same(result, name)) {
            return Err(super::record::another_result(name));
        }
    }
    super::record::names_result(output, written, result, &read)
}

/// Check the file `written` that takes a result of a command that keeps
/// no record of its run: it can be written ([`writable`]), it is none of
/// the files `inputs` that are read, and the run hears of it and takes
/// its lock ([`super::record::names_result_file`]). The file that is
/// written counts, not the name that was given: `t.tsv` names the result
/// `t.tsv.gz`, which may be the table that is read.
pub fn check_result_file(written: &Path, inputs: &[&Path]) -> Result<()> {
    writable(written)?;
    if inputs
        .iter()
        .any(|input| super::record::same_file(input, written))
    {
        return Err(output_problem(
            written,
            "this is also an input file and would be overwritten; choose another name".to_string(),
        ));
    }
    super::record::names_result_file(written)
}

/// Check a file the command writes beside its results, by the name the
/// file will have: it is no folder, none of the files the run reads,
/// and not the log of the run. A command names every such file before
/// it starts to work, so that the command line that cannot be run is
/// refused before anything is computed.
pub fn check_written(written: &Path) -> Result<()> {
    if written.is_dir() {
        return Err(output_problem(
            written,
            "this is a folder, and the command writes a file of this name; choose another name for the result".to_string(),
        ));
    }
    super::record::will_write(written)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn file(dir: &tempfile::TempDir, name: &str, content: &[u8]) -> PathBuf {
        let path = dir.path().join(name);
        std::fs::File::create(&path)
            .unwrap()
            .write_all(content)
            .unwrap();
        path
    }

    fn problems(result: Result<()>) -> (Vec<String>, bool) {
        match result {
            Err(Error::Inputs {
                problems,
                misplaced,
            }) => (problems, misplaced),
            other => panic!("expected input problems, got {other:?}"),
        }
    }

    #[test]
    fn the_kind_of_a_file_is_seen_from_its_first_lines() {
        let dir = tempfile::tempdir().unwrap();
        let look_at =
            |name: &str, content: &[u8]| look(&file(&dir, name, content), Kind::Table).unwrap();
        assert_eq!(
            look_at("a.fa", b">a\nACGT\n"),
            Seen::Fasta { sequence: true }
        );
        assert_eq!(
            look_at("b.fa", b"\n>a\n>b\n"),
            Seen::Fasta { sequence: false }
        );
        assert_eq!(look_at("c.fq", b"@r\nACGT\n+\nIIII\n"), Seen::Fastq);
        // The first read has no bases left, as after trimming.
        assert_eq!(
            look_at("c0.fq", b"@r\n\n+\n\n@s\nACGT\n+\nIIII\n"),
            Seen::Fastq
        );
        assert_eq!(look_at("c1.fq", b"@r\n\n+\n\n"), Seen::Fastq);
        assert_eq!(
            look_at("d.tsv", b"well\tdonor\r\nA1\tD1\r\n"),
            Seen::Table {
                first_line: "well\tdonor".into(),
                rows: true
            }
        );
        assert_eq!(
            look_at("e.csv", b"\"a\",b\n"),
            Seen::Table {
                first_line: "\"a\",b".into(),
                rows: false
            }
        );
        // As saved by a spreadsheet program: byte-order mark, CR LF.
        assert_eq!(
            look_at("j.tsv", b"\xef\xbb\xbfforward_index\tdonor\r\nACGT\tD1\r\n"),
            Seen::Table {
                first_line: "forward_index\tdonor".into(),
                rows: true
            }
        );
        // One word is a table of one column, and an empty line under it
        // is its row: the row whose cell is empty.
        assert_eq!(
            look_at("l.tsv", b"donor\n\n"),
            Seen::Table {
                first_line: "donor".into(),
                rows: true
            }
        );
        let utf16 = file(&dir, "k.txt", b"\xff\xfea\x00\t\x00b\x00\n\x00");
        assert!(look(&utf16, Kind::Table).unwrap_err().contains("UTF-16"));
        assert_eq!(look_at("f.txt", b""), Seen::Empty);
        assert_eq!(look_at("g.txt", b"\n\n  \n"), Seen::Empty);
        assert_eq!(look_at("h.bin", b"\x00\x01\x02abc"), Seen::NotText);
        assert_eq!(
            look_at("i.txt", b"ACGTACGTACGTACGTACGTACGTACGT\n"),
            Seen::Text {
                first_line: "ACGTACGTACGTACGTACGTACGTACGT".into(),
                rows: false
            }
        );
    }

    #[test]
    fn gzipped_files_are_looked_into() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.fa.gz");
        let mut out = crate::io::compress::create(&path, true).unwrap();
        out.write_all(b">a\nACGT\n").unwrap();
        out.finish().unwrap();
        assert_eq!(
            look(&path, Kind::Fasta).unwrap(),
            Seen::Fasta { sequence: true }
        );

        let damaged = file(&dir, "b.gz", &[0x1f, 0x8b, 8, 0, 1, 2, 3, 4, 5, 6, 7, 8]);
        assert!(look(&damaged, Kind::Fasta).unwrap_err().contains("damaged"));
    }

    #[test]
    fn a_good_set_of_files_passes() {
        let dir = tempfile::tempdir().unwrap();
        let reads = file(&dir, "reads.tsv", b"well\tdonor\tname\nA1\tD1\tr1\n");
        let alleles = file(&dir, "alleles.fa", b">IGHV1-1*01\nACGT\n");
        check(&[
            Input::table(&reads, "reads").columns(&["well", "donor"]),
            Input::fasta(&alleles, "known alleles"),
        ])
        .unwrap();
    }

    #[test]
    fn files_in_the_wrong_order_are_recognised() {
        let dir = tempfile::tempdir().unwrap();
        let reads = file(&dir, "reads.tsv", b"well\tdonor\nA1\tD1\n");
        let alleles = file(&dir, "alleles.fa", b">IGHV1-1*01\nACGT\n");
        let (problems, misplaced) = problems(check(&[
            Input::table(&alleles, "reads").written_by("preprocess demultiplex"),
            Input::fasta(&reads, "known alleles"),
        ]));
        assert!(misplaced);
        assert_eq!(problems.len(), 2);
        assert!(problems[0].contains("alleles.fa (reads): this is a FASTA file, but a table"));
        assert!(problems[0].contains("immunediscover preprocess demultiplex"));
        assert!(problems[1].contains("reads.tsv (known alleles): this is a table"));
        assert!(problems[1].contains("a FASTA file is expected"));
    }

    #[test]
    fn every_problem_names_the_file_and_the_remedy() {
        let dir = tempfile::tempdir().unwrap();
        let empty = file(&dir, "empty.tsv", b"");
        let header_only = file(&dir, "header.tsv", b"well\tdonor\n");
        let other = file(&dir, "other.tsv", b"a\tb\n1\t2\n");
        let folder = dir.path().to_path_buf();
        let missing = dir.path().join("missing.tsv");
        let (problems, misplaced) = problems(check(&[
            Input::table(&empty, "reads"),
            Input::table(&header_only, "reads"),
            Input::table(&other, "reads").columns(&["well", "donor", "b"]),
            Input::table(&folder, "reads"),
            Input::table(&missing, "reads"),
        ]));
        assert!(!misplaced);
        assert!(problems[0].ends_with("empty.tsv (reads): the file is empty."));
        assert!(problems[1].contains("column names but no rows"));
        assert!(problems[2].contains("the columns well, donor are missing. The table has: a, b."));
        assert!(problems[3].contains("this is a folder, not a file"));
        assert!(problems[4].contains("there is no such file"));

        // A table utility may be given a table without rows.
        check(&[Input::table(&header_only, "table").may_be_empty()]).unwrap();
    }

    #[test]
    fn the_output_must_be_writable_and_no_input() {
        let dir = tempfile::tempdir().unwrap();
        let input = file(&dir, "in.tsv", b"a\n1\n");
        check_output(&dir.path().join("out.tsv"), &[&input]).unwrap();
        let text = |result: Result<()>| problems(result).0.remove(0);
        assert!(text(check_output(&dir.path().join("no/out.tsv"), &[])).contains("does not exist"));
        assert!(text(check_output(dir.path(), &[])).contains("this is a folder"));
        assert!(text(check_output(&input, &[&input])).contains("also an input file"));
    }

    /// The file that is written counts, not only the name that was
    /// given: `reads.tsv` names the result `reads.tsv.gz`, which may be
    /// the very table that is read.
    #[test]
    fn a_result_that_gets_gz_added_is_checked_under_the_name_it_is_written_to() {
        let dir = tempfile::tempdir().unwrap();
        let reads = file(&dir, "reads.tsv.gz", b"a\n1\n");
        let text = |result: Result<()>| problems(result).0.remove(0);
        let said = text(check_output_gz(&dir.path().join("reads.tsv"), &[&reads]));
        assert!(
            said.ends_with(
                "reads.tsv.gz (output): this is also an input file and would be overwritten; choose another name"
            ),
            "{said}"
        );
        // The name as it was given, too.
        let plain = file(&dir, "plain.tsv", b"a\n1\n");
        let said = text(check_output_gz(&plain, &[&plain]));
        assert!(said.contains("plain.tsv (output): this is also an input file"));
        // A folder of the name that is written.
        std::fs::create_dir(dir.path().join("folder.tsv.gz")).unwrap();
        let said = text(check_output_gz(&dir.path().join("folder.tsv"), &[]));
        assert!(said.contains("folder.tsv.gz (output): this is a folder"));
        let said = text(check_written(&dir.path().join("folder.tsv.gz")));
        assert!(said.contains("folder.tsv.gz (output): this is a folder"));
        // Any other name is fine, with or without the ending.
        check_output_gz(&dir.path().join("out.tsv"), &[&reads]).unwrap();
        check_output_gz(&dir.path().join("out.tsv.gz"), &[&reads]).unwrap();
        check_written(&dir.path().join("out.tsv.log")).unwrap();
    }
}
