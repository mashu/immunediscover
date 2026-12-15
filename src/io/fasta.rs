//! FASTA reading and writing.
//!
//! Header handling follows FASTX.jl: the *description* is the whole header
//! line (trailing blanks included), the *identifier* is its first
//! whitespace-delimited token.

use std::io::{BufRead, Write};
use std::path::Path;

use super::compress;
use super::path::named_gz;
use crate::error::{Error, Result};

/// Line width used by FASTX.jl's `FASTA.Writer`.
pub const DEFAULT_LINE_WIDTH: usize = 70;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaRecord {
    /// Full header line without the leading `>`.
    pub description: String,
    pub sequence: String,
}

impl FastaRecord {
    pub fn new(description: impl Into<String>, sequence: impl Into<String>) -> Self {
        FastaRecord {
            description: description.into(),
            sequence: sequence.into(),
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

/// Read every record of a (possibly gzip-compressed) FASTA file. The
/// sequences are given in upper case.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    records_of(compress::open_maybe_gzip(path)?, path)
}

/// Read a FASTA file of the work folder of the run, as [`read_fasta`]
/// reads one the run is given: it is no input of the run
/// ([`compress::open_work_file`]).
pub fn read_work_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    records_of(compress::open_work_file(path)?, path)
}

fn records_of(reader: impl BufRead, path: &Path) -> Result<Vec<FastaRecord>> {
    let mut records: Vec<FastaRecord> = Vec::new();
    for (number, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| Error::io(path, e))?;
        let line = line.strip_suffix('\r').unwrap_or(&line);
        // A byte-order mark before the first line is no part of it.
        let line = match line.strip_prefix('\u{feff}') {
            Some(after) if number == 0 => after,
            _ => line,
        };
        if let Some(header) = line.strip_prefix('>') {
            records.push(FastaRecord::new(header, String::new()));
        } else if line.is_empty() {
            continue;
        } else {
            let record = records.last_mut().ok_or_else(|| {
                Error::parse(
                    path,
                    format!(
                        "line {}: this is not a FASTA file; the first line must be a name starting with '>', followed by the sequence",
                        number + 1
                    ),
                )
            })?;
            // Bases are upper case inside the program, whatever the file:
            // a lower-case allele would never be found in a read. Blanks
            // at the end of a line are not bases.
            let from = record.sequence.len();
            record.sequence.push_str(line.trim_end());
            record.sequence[from..].make_ascii_uppercase();
        }
    }
    Ok(records)
}

/// Reads the records of a FASTA text one at a time, for inputs too large
/// to hold as a whole (a genome), from a file or from a stream.
pub struct FastaStream<R: BufRead> {
    reader: R,
    /// Where the text comes from, for error messages.
    origin: String,
    /// Header of the record that follows, read with the record before.
    next_header: Option<String>,
    line: Vec<u8>,
    started: bool,
}

impl<R: BufRead> FastaStream<R> {
    pub fn new(reader: R, origin: impl Into<String>) -> Self {
        FastaStream {
            reader,
            origin: origin.into(),
            next_header: None,
            line: Vec::new(),
            started: false,
        }
    }

    /// Read the next record: its header (without `>`) is returned and its
    /// sequence replaces the content of `sequence`, in upper case and
    /// without line breaks. `None` at the end of the text.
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
                self.started = true;
                return Ok(header);
            }
            let line = self.line.trim_ascii_end();
            // A byte-order mark before the first line is no part of it.
            let line = match line.strip_prefix(&[0xEF, 0xBB, 0xBF]) {
                Some(after) if !self.started && header.is_none() && sequence.is_empty() => after,
                _ => line,
            };
            if let Some(text) = line.strip_prefix(b">") {
                let text = String::from_utf8_lossy(text).into_owned();
                if header.is_some() {
                    self.next_header = Some(text);
                    return Ok(header);
                }
                header = Some(text);
                self.started = true;
            } else if !line.is_empty() {
                if header.is_none() {
                    let what = if self.started {
                        "sequence data before a '>' header"
                    } else {
                        "this is not a FASTA file: it does not start with a name line ('>')"
                    };
                    return Err(Error::parse(&self.origin, what));
                }
                let from = sequence.len();
                sequence.extend_from_slice(line);
                sequence[from..].make_ascii_uppercase();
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
    fn a_stream_gives_one_record_at_a_time_in_upper_case() {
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

    #[test]
    fn headers_keep_trailing_blanks_like_fastx() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("f.fa");
        std::fs::write(
            &path,
            b">A*01 desc here  \nACGT\nAC\n>B*01\t\nGG\r\n>C*01 \nTT\n",
        )
        .unwrap();
        let records = read_fasta(&path).unwrap();
        assert_eq!(records[0].description, "A*01 desc here  ");
        assert_eq!(records[0].identifier(), "A*01");
        assert_eq!(records[0].sequence, "ACGTAC");
        assert_eq!(records[1].description, "B*01\t");
        assert_eq!(records[1].sequence, "GG");
        assert_eq!(records[2].description, "C*01 ");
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
