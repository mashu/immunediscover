//! FASTA reading and writing.
//!
//! A FASTA file is a list of records: a name line, which begins with `>`,
//! and the lines of the sequence under it. The *description* of a record
//! is its whole name line after the `>`, kept as it stands in the file, so
//! that a command that writes the records out again changes nothing in
//! them; the *identifier* is the first word of the description.
//!
//! [`read_fasta`] reads a file strictly. Every line is a name line, a
//! line of a sequence or empty, and a line that is none of these is
//! refused with its number: nothing is taken for something else.

use std::io::{BufRead, Write};
use std::path::Path;

use super::compress;
use super::path::named_gz;
use crate::error::{Error, Result};

/// Number of letters in a line of a sequence that is written.
pub const DEFAULT_LINE_WIDTH: usize = 70;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaRecord {
    /// Full header line without the leading `>`.
    pub description: String,
    pub sequence: String,
    /// The line of the file the header stands in, counted from 1; 0 for
    /// a record that was not read from a file.
    pub line: usize,
}

impl FastaRecord {
    /// A record that was not read from a file.
    pub fn new(description: impl Into<String>, sequence: impl Into<String>) -> Self {
        FastaRecord {
            description: description.into(),
            sequence: sequence.into(),
            line: 0,
        }
    }

    /// Header up to the first whitespace character.
    pub fn identifier(&self) -> &str {
        identifier_of(&self.description)
    }

    /// Header text after the identifier and one separating character.
    pub fn comment(&self) -> &str {
        let id_len = self.identifier().len();
        self.description.get(id_len + 1..).unwrap_or("")
    }

    /// The name of the allele this record of a database holds
    /// ([`allele_name_of`]).
    pub fn allele_name(&self) -> &str {
        allele_name_of(&self.description)
    }

    /// What the header says beside the name of the allele: what follows
    /// the first word, or the whole header when the name is one field
    /// of that word, so that nothing of the header is lost.
    pub fn allele_comment(&self) -> &str {
        if self.named_by_a_field() {
            &self.description
        } else {
            self.comment()
        }
    }

    /// Whether the allele is named by one field of the first word of the
    /// header and not by the whole word ([`allele_name_of`]).
    pub fn named_by_a_field(&self) -> bool {
        self.allele_name().len() != self.identifier().len()
    }
}

/// First whitespace-delimited token of a header.
pub fn identifier_of(description: &str) -> &str {
    description
        .split(|c: char| c.is_ascii_whitespace())
        .next()
        .unwrap_or("")
}

/// The name of the allele in the header of a record of a database: the
/// first word, or, when that word is made of fields separated by `|`,
/// the first of its fields that has the form `GENE*ALLELE`.
///
/// The headers of IMGT/GENE-DB are of the second kind:
/// `M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|...`. Their first word,
/// `M99641|IGHV1-18*01|Homo`, begins with the accession number of the
/// sequence, which every allele has for itself. Taken for the name, it
/// makes a gene of every allele (`M99641|IGHV1-18`), and what is worked
/// out per gene (shares, ratios, the genotype) is worked out per allele.
/// A word with `|` in which no field has the form `GENE*ALLELE` is the
/// name as it stands.
pub fn allele_name_of(description: &str) -> &str {
    let word = identifier_of(description);
    if !word.contains('|') {
        return word;
    }
    word.split('|')
        .find(|field| {
            field
                .split_once('*')
                .is_some_and(|(gene, allele)| !gene.is_empty() && !allele.is_empty())
        })
        .unwrap_or(word)
}

/// What to say when records of `path` were named by a field of their
/// header ([`allele_name_of`]): `named` of `records`, the first of them
/// `header` with the name `name`. `None` when there were none.
pub fn named_by_field_message(
    path: &Path,
    named: usize,
    records: usize,
    first: Option<(&str, &str)>,
) -> Option<String> {
    let (word, name) = first?;
    Some(format!(
        "{}: {named} of {records} names are made of fields separated by | (as the names of IMGT/GENE-DB are, for example {word}). The allele is named by the field of the form GENE*ALLELE: {name}",
        path.display()
    ))
}

/// Say once how the records of `path` were named, if some were named by
/// a field of their header.
pub fn note_names_by_field(path: &Path, records: &[FastaRecord]) {
    let mut named = records.iter().filter(|record| record.named_by_a_field());
    let first = named
        .next()
        .map(|record| (record.identifier(), record.allele_name()));
    let count = first.iter().count() + named.count();
    if let Some(message) = named_by_field_message(path, count, records.len(), first) {
        crate::info!("{message}");
    }
}

/// The bytes a file begins with when a program has marked it as UTF-8
/// (a byte order mark). They are no part of the first line.
const BYTE_ORDER_MARK: &[u8] = &[0xEF, 0xBB, 0xBF];

/// What a line of a FASTA text is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Line<'a> {
    /// A name line: what follows the `>` at its start, as it stands.
    Name(&'a [u8]),
    /// Letters of a sequence, without the blanks around them.
    Letters(&'a [u8]),
    /// Nothing but blanks.
    Empty,
}

/// The lines of a FASTA text, one after the other, and what each of
/// them is. Every reader of FASTA text goes by this one rule:
///
/// * a line that begins with `>` is a name line, whatever follows;
/// * any other line that holds a `>` is refused, because it is neither a
///   name line nor letters of a sequence: a name line that begins with a
///   blank would be read as letters of the record above it, and both
///   records would be lost;
/// * a carriage return inside a line is refused: the lines of such a file
///   end with carriage returns alone, and the whole file would be one
///   name line;
/// * letters before the first name line are refused: the text is no FASTA
///   text;
/// * blanks around the letters of a line are no part of the sequence, and
///   a mark of the encoding before the first line (a byte order mark) is
///   no part of that line.
#[derive(Debug, Default)]
struct Lines {
    /// Lines gone through so far.
    number: usize,
    /// Whether a name line was among them.
    named: bool,
}

impl Lines {
    /// What the next line is, as `read_until` gives it, or what is wrong
    /// with it, with its number.
    fn next<'a>(&mut self, raw: &'a [u8]) -> std::result::Result<Line<'a>, String> {
        self.number += 1;
        let fault = |message: &str| format!("line {}: {message}", self.number);
        let mut line = raw.strip_suffix(b"\n").unwrap_or(raw);
        line = line.strip_suffix(b"\r").unwrap_or(line);
        if self.number == 1 {
            line = line.strip_prefix(BYTE_ORDER_MARK).unwrap_or(line);
        }
        if line.contains(&b'\r') {
            return Err(fault("a carriage return stands inside this line, as in a file whose lines end with carriage returns alone (an old Mac format). Save the file with Unix or Windows line ends"));
        }
        if let Some(name) = line.strip_prefix(b">") {
            self.named = true;
            return Ok(Line::Name(name));
        }
        let letters = line.trim_ascii();
        if letters.is_empty() {
            return Ok(Line::Empty);
        }
        if letters.starts_with(b">") {
            return Err(fault("a blank stands before the '>'. A name line begins with '>': remove what stands before it, or the line is read as bases of the sequence above it"));
        }
        if !self.named {
            return Err(fault("this is not a FASTA file; the first line must be a name starting with '>', followed by the sequence"));
        }
        if letters.contains(&b'>') {
            return Err(fault("a '>' stands inside a line of a sequence. A name begins with '>' at the start of a line of its own: put the name on a new line"));
        }
        Ok(Line::Letters(letters))
    }
}

/// Read every record of a (possibly gzip-compressed) FASTA file. The
/// sequences are given in upper case, without the blanks that stand
/// before or after them in a line.
///
/// The file is refused, with the number of the line, where a line is
/// none of a name line, letters of a sequence and an empty line
/// ([`Lines`]), and where a line is no text.
///
/// What a record must hold to be an allele of a database (a name, a
/// sequence, letters that are bases) is asked by those who read one.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    records_of(compress::open_maybe_gzip(path)?, path)
}

/// Read a FASTA file of the work folder of the run, as [`read_fasta`]
/// reads one the run is given: it is no input of the run
/// ([`compress::open_work_file`]).
pub fn read_work_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    records_of(compress::open_work_file(path)?, path)
}

fn records_of(mut reader: impl BufRead, path: &Path) -> Result<Vec<FastaRecord>> {
    let mut records: Vec<FastaRecord> = Vec::new();
    let mut bytes: Vec<u8> = Vec::new();
    let mut lines = Lines::default();
    loop {
        bytes.clear();
        let read = reader
            .read_until(b'\n', &mut bytes)
            .map_err(|e| Error::io(path, e))?;
        if read == 0 {
            break;
        }
        let line = lines
            .next(&bytes)
            .map_err(|fault| Error::parse(path, fault))?;
        let text = |part: &[u8]| {
            std::str::from_utf8(part).map(str::to_string).map_err(|_| {
                Error::parse(
                    path,
                    format!(
                        "line {}: this line is no text (it holds bytes that are no letters). A FASTA file is plain text: check that the file is complete and was not saved in another format",
                        lines.number
                    ),
                )
            })
        };
        match line {
            Line::Empty => {}
            Line::Name(name) => records.push(FastaRecord {
                description: text(name)?,
                sequence: String::new(),
                line: lines.number,
            }),
            Line::Letters(letters) => {
                let letters = text(letters)?;
                // A name line came first ([`Lines`]).
                if let Some(record) = records.last_mut() {
                    // Bases are upper case inside the program, whatever
                    // the file: a lower-case allele would never be found
                    // in a read.
                    record.sequence.push_str(&letters.to_ascii_uppercase());
                }
            }
        }
    }
    Ok(records)
}

/// Reads the records of a FASTA text one at a time, for inputs too large
/// to hold as a whole (a genome), from a file or from a stream. Its lines
/// are read by the rule of [`read_fasta`] ([`Lines`]).
pub struct FastaStream<R: BufRead> {
    reader: R,
    /// Where the text comes from, for error messages.
    origin: String,
    /// Header of the record that follows, read with the record before.
    next_header: Option<String>,
    line: Vec<u8>,
    lines: Lines,
}

impl<R: BufRead> FastaStream<R> {
    pub fn new(reader: R, origin: impl Into<String>) -> Self {
        FastaStream {
            reader,
            origin: origin.into(),
            next_header: None,
            line: Vec::new(),
            lines: Lines::default(),
        }
    }

    /// Read the next record: its header (without `>` and the blanks at
    /// its end) is returned and its sequence replaces the content of
    /// `sequence`, in upper case and without line breaks. `None` at the
    /// end of the text.
    pub fn next_record(&mut self, sequence: &mut Vec<u8>) -> Result<Option<String>> {
        sequence.clear();
        let mut header = self.next_header.take();
        loop {
            self.line.clear();
            let read = self
                .reader
                .read_until(b'\n', &mut self.line)
                .map_err(|e| Error::io(&self.origin, e))?;
            if read == 0 {
                return Ok(header);
            }
            let line = self
                .lines
                .next(&self.line)
                .map_err(|fault| Error::parse(&self.origin, fault))?;
            match line {
                Line::Empty => {}
                Line::Name(name) => {
                    let text = String::from_utf8_lossy(name.trim_ascii_end()).into_owned();
                    if header.is_some() {
                        self.next_header = Some(text);
                        return Ok(header);
                    }
                    header = Some(text);
                }
                Line::Letters(letters) => {
                    let from = sequence.len();
                    sequence.extend_from_slice(letters);
                    if let Some(added) = sequence.get_mut(from..) {
                        added.make_ascii_uppercase();
                    }
                }
            }
        }
    }
}

/// Streaming FASTA writer.
pub struct FastaWriter<W: Write> {
    out: W,
    line_width: Option<usize>,
}

impl<W: Write> FastaWriter<W> {
    /// `line_width = None` writes each sequence on a single line.
    pub fn new(out: W, line_width: Option<usize>) -> Self {
        FastaWriter { out, line_width }
    }

    pub fn write(&mut self, description: &str, sequence: &str) -> std::io::Result<()> {
        writeln!(self.out, ">{description}")?;
        match self.line_width {
            Some(width) if width > 0 => {
                for chunk in sequence.as_bytes().chunks(width) {
                    self.out.write_all(chunk)?;
                    self.out.write_all(b"\n")?;
                }
            }
            _ => writeln!(self.out, "{sequence}")?,
        }
        Ok(())
    }

    /// What was written to, with everything passed on to it.
    pub fn finish(mut self) -> std::io::Result<W> {
        self.out.flush()?;
        Ok(self.out)
    }
}

/// Write records to `path`, wrapping sequence lines at `line_width`. The
/// file is compressed with gzip when its name ends in `.gz`.
pub fn write_fasta<'a, I>(path: &Path, records: I, line_width: Option<usize>) -> Result<()>
where
    I: IntoIterator<Item = (&'a str, &'a str)>,
{
    let mut writer = FastaWriter::new(compress::create(path, named_gz(path))?, line_width);
    for (description, sequence) in records {
        writer
            .write(description, sequence)
            .map_err(|e| Error::io(path, e))?;
    }
    writer.finish().map_err(|e| Error::io(path, e))?.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_stream_gives_one_record_at_a_time_in_upper_donor() {
        let text = b">chr1 first\nacgtNN\nACgt\r\n\n>chr2\n>chr3\nTT\n";
        let mut stream = FastaStream::new(&text[..], "test");
        let mut sequence = Vec::new();
        let mut records = Vec::new();
        while let Some(header) = stream.next_record(&mut sequence).unwrap() {
            records.push((header, String::from_utf8(sequence.clone()).unwrap()));
        }
        let expected = [("chr1 first", "ACGTNNACGT"), ("chr2", ""), ("chr3", "TT")];
        let found: Vec<(&str, &str)> = records
            .iter()
            .map(|(header, sequence)| (header.as_str(), sequence.as_str()))
            .collect();
        assert_eq!(found, expected);
        // The end stays the end.
        assert!(stream.next_record(&mut sequence).unwrap().is_none());

        let mut empty = FastaStream::new(&b""[..], "test");
        assert!(empty.next_record(&mut sequence).unwrap().is_none());
        let mut other = FastaStream::new(&b"<html>not found</html>\n"[..], "test");
        let error = other.next_record(&mut sequence).unwrap_err().to_string();
        assert!(error.contains("not a FASTA file"), "{error}");
    }

    fn written(content: &[u8]) -> (tempfile::TempDir, std::path::PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("f.fa");
        std::fs::write(&path, content).unwrap();
        (dir, path)
    }

    fn refused(content: &[u8]) -> String {
        let (_dir, path) = written(content);
        read_fasta(&path).unwrap_err().to_string()
    }

    /// A name line is kept as it stands, so that a record that is written
    /// out again has the line it had; the name is its first word.
    #[test]
    fn a_name_line_is_kept_as_it_stands() {
        let (_dir, path) = written(b">A*01 desc here  \nACGT\nAC\n>B*01\t\nGG\r\n>C*01 \nTT\n");
        let records = read_fasta(&path).unwrap();
        assert_eq!(records[0].description, "A*01 desc here  ");
        assert_eq!(records[0].identifier(), "A*01");
        assert_eq!(records[0].sequence, "ACGTAC");
        assert_eq!(records[1].description, "B*01\t");
        assert_eq!(records[1].sequence, "GG");
        assert_eq!(records[2].description, "C*01 ");
        // Every record knows the line of its name.
        let lines: Vec<usize> = records.iter().map(|record| record.line).collect();
        assert_eq!(lines, [1, 4, 6]);
    }

    /// Whatever follows the `>` at the start of a line, the line is a name
    /// line and starts a record; what the name is, is another question.
    #[test]
    fn a_line_that_begins_with_the_mark_is_a_name_line() {
        let (_dir, path) = written(b">\nAC\n> spaced\nGG\n>>twice\nTT\n>last");
        let records = read_fasta(&path).unwrap();
        let found: Vec<(&str, &str, usize)> = records
            .iter()
            .map(|r| (r.description.as_str(), r.sequence.as_str(), r.line))
            .collect();
        assert_eq!(
            found,
            [
                ("", "AC", 1),
                (" spaced", "GG", 3),
                (">twice", "TT", 5),
                ("last", "", 7)
            ]
        );
        assert_eq!(records[1].identifier(), "");
    }

    /// The fault of the file is named where it is: a name line that
    /// begins with a blank was read as bases of the record before it, and
    /// two records were lost with a word about letters.
    #[test]
    fn a_mark_that_does_not_begin_its_line_is_refused_with_the_line() {
        let said = refused(b">A*01\nACGT\n >B*01\nGGCC\n>C*01\nTTAA\n");
        assert!(
            said.contains("f.fa: line 3: a blank stands before the '>'"),
            "{said}"
        );
        let said = refused(b">A*01\nACGT\n\t>B*01\nGGCC\n");
        assert!(
            said.contains("line 3: a blank stands before the '>'"),
            "{said}"
        );
        let said = refused(b">A*01\nACGT>B*01\nGGCC\n");
        assert!(
            said.contains("line 2: a '>' stands inside a line of a sequence"),
            "{said}"
        );
    }

    #[test]
    fn a_sequence_before_the_first_name_is_refused_with_the_line() {
        let said = refused(b"\n\nACGT\n>A*01\nACGT\n");
        assert!(
            said.contains("f.fa: line 3: this is not a FASTA file; the first line must be a name"),
            "{said}"
        );
        // An empty file has no records, and that is for the caller to judge.
        let (_dir, path) = written(b"");
        assert!(read_fasta(&path).unwrap().is_empty());
    }

    /// Blanks are no bases, wherever they stand in a line; the lines of a
    /// file may end as on Windows; a mark of the encoding before the first
    /// `>` is no part of the name line.
    #[test]
    fn what_is_no_part_of_a_sequence_is_not_read_into_it() {
        let (_dir, path) =
            written(b"\xEF\xBB\xBF>A*01\r\n  acgt \r\n\r\n\tAC\t\r\n   \r\n>B*01\r\nGG");
        let records = read_fasta(&path).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(
            (
                records[0].description.as_str(),
                records[0].sequence.as_str()
            ),
            ("A*01", "ACGTAC")
        );
        assert_eq!(records[1].sequence, "GG");
        assert_eq!(records[1].line, 6);
    }

    /// Lines that end with a carriage return alone are one line to every
    /// reader of lines: the whole file would be the name of one entry.
    #[test]
    fn carriage_returns_alone_end_no_line() {
        let said = refused(b">A*01\rACGT\r>B*01\rGGCC\r");
        assert!(
            said.contains("f.fa: line 1: a carriage return stands inside this line"),
            "{said}"
        );
    }

    /// Bytes that are no letters are no fault of reading (the disk is
    /// fine): the line is named.
    /// A text read record by record (a genome, reads) goes by the rule of
    /// a file read as a whole: a name line that begins with a blank was
    /// read as letters of the record above it.
    #[test]
    fn a_stream_reads_its_lines_by_the_same_rule() {
        let refused = |text: &[u8]| {
            let mut stream = FastaStream::new(text, "genome.fa");
            let mut sequence = Vec::new();
            loop {
                match stream.next_record(&mut sequence) {
                    Ok(Some(_)) => continue,
                    Ok(None) => panic!("the text was read to its end"),
                    Err(error) => return error.to_string(),
                }
            }
        };
        let said = refused(b">chr1\nACGT\n >chr2\nGGCC\n");
        assert!(
            said.contains("genome.fa: line 3: a blank stands before the '>'"),
            "{said}"
        );
        let said = refused(b">chr1\nAC>chr2\n");
        assert!(
            said.contains("line 2: a '>' stands inside a line"),
            "{said}"
        );
        let said = refused(b">chr1\rACGT\r");
        assert!(
            said.contains("line 1: a carriage return stands inside this line"),
            "{said}"
        );
        let said = refused(b"\nACGT\n>chr1\nAC\n");
        assert!(said.contains("line 2: this is not a FASTA file"), "{said}");
        // A page of a server in place of the genome is no FASTA text.
        let said = refused(b"<html>not found</html>\n");
        assert!(said.contains("line 1: this is not a FASTA file"), "{said}");
        // Blanks around the letters are no bases, as in a file read whole.
        let mut stream = FastaStream::new(&b"\xEF\xBB\xBF>chr1 \n  ac gt \n"[..], "genome.fa");
        let mut sequence = Vec::new();
        assert_eq!(
            stream.next_record(&mut sequence).unwrap().as_deref(),
            Some("chr1")
        );
        assert_eq!(sequence, b"AC GT");
    }

    #[test]
    fn a_line_that_is_no_text_is_refused_with_the_line() {
        let said = refused(b">A*01\nAC\xFFGT\n");
        assert!(
            said.contains("f.fa: line 2: this line is no text"),
            "{said}"
        );
        let said = refused(b">A\xC3*01\nACGT\n");
        assert!(said.contains("line 1: this line is no text"), "{said}");
        // Letters of other alphabets are text; whether they are bases is
        // asked by those who read a database.
        let (_dir, path) = written(">A*01\nACéGT\n".as_bytes());
        assert_eq!(read_fasta(&path).unwrap()[0].sequence, "ACéGT");
    }

    /// The headers of IMGT/GENE-DB. (The first word was the name, so
    /// every allele was a gene of its own: `M99641|IGHV1-18`.)
    #[test]
    fn an_allele_is_named_by_the_field_that_is_its_name() {
        for (header, name, comment) in [
            ("IGHV1-18*01", "IGHV1-18*01", ""),
            ("IGHV1-18*01 a note", "IGHV1-18*01", "a note"),
            (
                "M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|188..483|296 nt|1| | | | |296+0=296| | |",
                "IGHV1-18*01",
                "M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|188..483|296 nt|1| | | | |296+0=296| | |",
            ),
            (
                "IGHV1-18*01|Homo sapiens|F",
                "IGHV1-18*01",
                "IGHV1-18*01|Homo sapiens|F",
            ),
            ("X1|IGHD3-3*01_S1234|x rest", "IGHD3-3*01_S1234", "X1|IGHD3-3*01_S1234|x rest"),
            // No field is a name of an allele: the word as it stands.
            ("gi|12345|gb|M99641.1| a note", "gi|12345|gb|M99641.1|", "a note"),
            ("A|*01|B", "A|*01|B", ""),
            ("A|IGHV1*|B", "A|IGHV1*|B", ""),
            ("", "", ""),
        ] {
            let record = FastaRecord::new(header, "ACGT");
            assert_eq!(record.allele_name(), name, "{header}");
            assert_eq!(record.allele_comment(), comment, "{header}");
            assert_eq!(record.named_by_a_field(), record.identifier() != name);
        }
        let path = Path::new("db.fasta");
        assert_eq!(named_by_field_message(path, 0, 3, None), None);
        let said =
            named_by_field_message(path, 2, 3, Some(("M99641|IGHV1-18*01|Homo", "IGHV1-18*01")))
                .unwrap();
        assert!(
            said.starts_with("db.fasta: 2 of 3 names are made of fields separated by |"),
            "{said}"
        );
        assert!(said.ends_with("GENE*ALLELE: IGHV1-18*01"), "{said}");
    }

    #[test]
    fn writer_wraps_at_width() {
        let mut buffer = Vec::new();
        let mut writer = FastaWriter::new(&mut buffer, Some(DEFAULT_LINE_WIDTH));
        writer.write("name here", &"A".repeat(150)).unwrap();
        writer.write("n2", "").unwrap();
        let text = String::from_utf8(buffer).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], ">name here");
        assert_eq!(
            (lines[1].len(), lines[2].len(), lines[3].len()),
            (70, 70, 10)
        );
        assert_eq!(lines[4], ">n2");
        assert_eq!(lines.len(), 5);
    }
}
