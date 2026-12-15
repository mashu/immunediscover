//! The records of a FASTA file, as the commands take them that compare,
//! merge and name sequences: `fasta merge`, `fasta diff`, `fasta
//! add-hash`, `table to-fasta` and `table exclude`.
//!
//! A record is a name and a sequence, and it is checked when it is read
//! ([`read`]): it has a name, it has a sequence, and the sequence is
//! written in the bases A, C, G and T, or N for a base that is not
//! known. Capital and small letters are the same base; the sequences
//! are given in capitals, so two sequences are the same when their text
//! is the same. A blank, a dot, a dash, a digit or any other letter is
//! no base, and a file that holds one in a sequence is refused with the
//! record and the character: such a sequence is found in no read and is
//! equal to no other, so passing it on would only hide the fault.
//!
//! A file that holds no record is a FASTA file without sequences. It is
//! what `table to-fasta` writes for a plate on which nothing new was
//! found, and the commands take it as that: nothing to merge, nothing
//! to compare, nothing to exclude.
//!
//! The name of a record is the name of its allele
//! ([`crate::io::fasta::allele_name_of`]), read the same way by every
//! command ([`name_and_rest`]). A FASTA file is written in one way
//! ([`write`]): every sequence on one line, and compressed when the
//! name of the file ends in `.gz`.

use std::path::Path;

use crate::error::{Error, Result};
use crate::info;
use crate::io::fasta::{
    allele_name_of, identifier_of, note_names_by_field, read_fasta, write_fasta, FastaRecord,
    FastaWriter,
};
use crate::logging::counted;
use crate::seq::Allele;

/// What is wrong with a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fault {
    /// The record has no name.
    MissingName,
    /// The record has a name and no sequence.
    MissingSequence,
    /// A character of the sequence that is no base, and its place in
    /// the sequence, counted from 1.
    NotABase(char, usize),
}

impl Fault {
    /// The fault of `record`, if it has one.
    fn of(record: &FastaRecord) -> Option<Fault> {
        if record.allele_name().is_empty() {
            return Some(Fault::MissingName);
        }
        if record.sequence.is_empty() {
            return Some(Fault::MissingSequence);
        }
        record
            .sequence
            .chars()
            .zip(1..)
            .find(|(letter, _)| !matches!(letter, 'A' | 'C' | 'G' | 'T' | 'N'))
            .map(|(letter, place)| Fault::NotABase(letter, place))
    }

    /// Whether `other` is a fault of the same kind.
    fn is_like(self, other: Fault) -> bool {
        std::mem::discriminant(&self) == std::mem::discriminant(&other)
    }
}

/// A character in a message.
fn in_words(letter: char) -> String {
    match letter {
        ' ' => "a blank".to_string(),
        '\t' => "a tab".to_string(),
        letter if letter.is_control() => format!("the character U+{:04X}", u32::from(letter)),
        letter => format!("'{letter}'"),
    }
}

/// The message that refuses the file `path` for its record number
/// `number` (from 1), the first of `alike` records with such a fault
/// among the `records` of the file.
fn refusal(
    path: &Path,
    number: usize,
    record: &FastaRecord,
    fault: Fault,
    alike: usize,
    records: usize,
) -> Error {
    let name = record.allele_name();
    let said = match fault {
        Fault::MissingName => format!(
            "record {number} has no name. Every sequence needs one, written after '>' (for example >IGHV1-69*01)"
        ),
        Fault::MissingSequence => format!(
            "record {number} ({name}) has a name but no sequence. Remove the record, or give it its sequence"
        ),
        Fault::NotABase(letter, place) => format!(
            "record {number} ({name}) holds {} at place {place} of its sequence, which is no base. A sequence is written in the letters A, C, G and T, with N for a base that is not known. {}",
            in_words(letter),
            match letter {
                '.' | '-' => "Dots and dashes are the gaps of aligned sequences (the gapped sets of IMGT, for example): use the file without gaps",
                ' ' | '\t' => "Remove the blanks from the sequences",
                _ => "Write the sequence in these letters, or remove the record",
            }
        ),
    };
    let others = if alike > 1 {
        format!(
            ". {alike} of the {} of the file have this fault",
            counted(records, "record", "records")
        )
    } else {
        String::new()
    };
    Error::parse(path, format!("{said}{others}"))
}

/// Read the records of a FASTA file, plain or compressed with gzip, and
/// check every one ([`self`]). The sequences are in capitals. A file
/// that holds no record gives none, and that is said.
pub fn read(path: &Path) -> Result<Vec<FastaRecord>> {
    let records = read_fasta(path)?;
    let faults: Vec<(usize, Fault)> = records
        .iter()
        .enumerate()
        .filter_map(|(at, record)| Fault::of(record).map(|fault| (at, fault)))
        .collect();
    if let Some(&(at, fault)) = faults.first() {
        let alike = faults
            .iter()
            .filter(|(_, other)| fault.is_like(*other))
            .count();
        let record = records
            .get(at)
            .ok_or_else(|| Error::parse(path, "a record cannot be read"))?;
        return Err(refusal(path, at + 1, record, fault, alike, records.len()));
    }
    if records.is_empty() {
        info!("{} is a FASTA file without sequences", path.display());
    }
    let mut unknown = records
        .iter()
        .filter(|record| record.sequence.contains('N'));
    if let Some(first) = unknown.next() {
        info!(
            "{}: {} of {} hold N, the letter for a base that is not known (the first is {}). A sequence with N is the same as another only when that one has N at the same places",
            path.display(),
            1 + unknown.count(),
            counted(records.len(), "record", "records"),
            first.allele_name()
        );
    }
    Ok(records)
}

/// The records of a FASTA file as alleles: each under the name of its
/// allele, with its sequence in capitals ([`read`]). One sequence may
/// stand under several names and one name for several sequences: the
/// commands that read a file this way compare its sequences, and need
/// no more of its names than to show them.
pub fn alleles(path: &Path) -> Result<Vec<Allele>> {
    let records = read(path)?;
    note_names_by_field(path, &records);
    Ok(records
        .into_iter()
        .map(|record| {
            let name = record.allele_name().to_string();
            Allele::new(name, record.sequence)
        })
        .collect())
}

/// The name of a record and what follows it in its header line. The
/// name is that of the allele ([`allele_name_of`]): the first word, or,
/// of a first word made of fields separated by `|` (the headers of
/// IMGT/GENE-DB), the field of the form `GENE*ALLELE`. Such a header is
/// kept whole after the name, so that nothing of it is lost.
pub fn name_and_rest(header: &str) -> (&str, &str) {
    let header = header.trim();
    let name = allele_name_of(header);
    if name.len() != identifier_of(header).len() {
        return (name, header);
    }
    match header.split_once(char::is_whitespace) {
        Some((name, rest)) => (name, rest.trim_start()),
        None => (header, ""),
    }
}

/// The header line of a record: its name, followed by what the line
/// says beside it when there is something.
pub fn header(name: &str, rest: &str) -> String {
    if rest.is_empty() {
        name.to_string()
    } else {
        format!("{name} {rest}")
    }
}

/// Write the records `(header, sequence)` as the FASTA file `path`:
/// every sequence on one line. The file is compressed when its name ends
/// in `.gz`, as every file the program writes. Without a record the
/// file holds nothing: a FASTA file without sequences.
pub fn write<'a>(path: &Path, records: impl IntoIterator<Item = (&'a str, &'a str)>) -> Result<()> {
    write_fasta(path, records, None)
}

/// Print the result of a command. When the program that reads it stops
/// reading (`| head`), nothing more is wanted, and the command ends
/// without a word.
pub fn print(text: &str) -> Result<()> {
    use std::io::Write;
    let mut out = std::io::stdout().lock();
    match out.write_all(text.as_bytes()).and_then(|()| out.flush()) {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
        Err(e) => Err(Error::io("the standard output", e)),
        Ok(()) => Ok(()),
    }
}

/// The records `(header, sequence)` as the text of a FASTA file, written
/// as [`write`] writes them: for a command that prints its result.
pub fn text<'a>(records: impl IntoIterator<Item = (&'a str, &'a str)>) -> Result<String> {
    let mut lines = FastaWriter::new(Vec::new(), None);
    for (header, sequence) in records {
        lines.write(header, sequence)?;
    }
    Ok(String::from_utf8_lossy(&lines.finish()?).into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn file(dir: &tempfile::TempDir, name: &str, content: &[u8]) -> std::path::PathBuf {
        let path = dir.path().join(name);
        std::fs::write(&path, content).unwrap();
        path
    }

    fn refused(dir: &tempfile::TempDir, content: &str) -> String {
        let path = file(dir, "x.fasta", content.as_bytes());
        read(&path)
            .unwrap_err()
            .to_string()
            .replace(&format!("{}/", dir.path().display()), "")
    }

    #[test]
    fn a_record_is_a_name_and_a_sequence_in_capitals() {
        let dir = tempfile::tempdir().unwrap();
        let path = file(
            &dir,
            "a.fasta",
            b">A*01 first\nacgt\nACgt\n>B*01\r\nGGNN\r\n\n>M99641|IGHV1-18*01|Homo sapiens|F|\nTTTT\n",
        );
        let found = alleles(&path).unwrap();
        assert_eq!(
            found,
            [
                Allele::new("A*01", "ACGTACGT"),
                Allele::new("B*01", "GGNN"),
                Allele::new("IGHV1-18*01", "TTTT"),
            ]
        );
        // The header lines are kept as they stand.
        let records = read(&path).unwrap();
        assert_eq!(records[0].description, "A*01 first");
        assert_eq!(records[2].description, "M99641|IGHV1-18*01|Homo sapiens|F|");
    }

    /// A file that holds nothing, or blank lines alone, is a FASTA file
    /// without sequences, plain or compressed.
    #[test]
    fn a_file_without_a_record_gives_no_record() {
        let dir = tempfile::tempdir().unwrap();
        assert!(read(&file(&dir, "none.fasta", b"")).unwrap().is_empty());
        assert!(read(&file(&dir, "blank.fasta", b"\n\n"))
            .unwrap()
            .is_empty());
        let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        packed.write_all(b"").unwrap();
        let packed = packed.finish().unwrap();
        assert!(read(&file(&dir, "none.fasta.gz", &packed))
            .unwrap()
            .is_empty());
    }

    #[test]
    fn a_record_without_a_name_or_a_sequence_is_refused_with_its_number() {
        let dir = tempfile::tempdir().unwrap();
        assert_eq!(
            refused(&dir, ">A*01\nACGT\n>\nACGT\n"),
            "x.fasta: record 2 has no name. Every sequence needs one, written after '>' (for example >IGHV1-69*01)"
        );
        assert_eq!(
            refused(&dir, ">A*01\nACGT\n>B*01\n>C*01\nGG\n>D*01\n"),
            "x.fasta: record 2 (B*01) has a name but no sequence. Remove the record, or give it its sequence. 2 of the 4 records of the file have this fault"
        );
    }

    /// The reviewer's cases: a blank inside a sequence line, and the
    /// dots and dashes of an aligned file. The place is counted in the
    /// sequence, from 1.
    #[test]
    fn a_sequence_that_holds_what_is_no_base_is_refused_with_the_character() {
        let dir = tempfile::tempdir().unwrap();
        let said = refused(&dir, ">A*01\nAC GT\n");
        assert!(
            said.starts_with("x.fasta: record 1 (A*01) holds a blank at place 3 of its sequence, which is no base."),
            "{said}"
        );
        assert!(
            said.ends_with("Remove the blanks from the sequences"),
            "{said}"
        );
        let said = refused(&dir, ">A*01\nACGT\n>B*01\nACGT\nAC.GT-NN\n>C*01\nA-C\n");
        assert!(
            said.starts_with(
                "x.fasta: record 2 (B*01) holds '.' at place 7 of its sequence, which is no base."
            ),
            "{said}"
        );
        assert!(said.contains("use the file without gaps"), "{said}");
        assert!(
            said.ends_with("2 of the 3 records of the file have this fault"),
            "{said}"
        );
        // A letter that stands for one of several bases, a digit, a
        // letter of another alphabet.
        for (sequence, letter, place) in
            [("ACRT", "'R'", 3), ("ACGT1", "'1'", 5), ("ÄCGT", "'Ä'", 1)]
        {
            let said = refused(&dir, &format!(">A*01\n{sequence}\n"));
            assert!(
                said.contains(&format!("holds {letter} at place {place} of its sequence")),
                "{said}"
            );
        }
    }

    #[test]
    fn the_name_of_a_record_is_the_name_of_its_allele() {
        assert_eq!(
            name_and_rest("A*01 functional, 2019"),
            ("A*01", "functional, 2019")
        );
        assert_eq!(name_and_rest("A*01\tx"), ("A*01", "x"));
        assert_eq!(name_and_rest("  A*01  "), ("A*01", ""));
        assert_eq!(name_and_rest(""), ("", ""));
        // A line of IMGT/GENE-DB is kept whole after the name.
        let line = "M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|";
        assert_eq!(name_and_rest(line), ("IGHV1-18*01", line));
        assert_eq!(header("A*01", ""), "A*01");
        assert_eq!(header("A*01", "functional"), "A*01 functional");
    }

    /// One line for the name and one for the sequence, however long it
    /// is; a name that ends in `.gz` is a compressed file, and any other
    /// name a plain one.
    #[test]
    fn a_fasta_file_is_written_one_sequence_to_a_line() {
        let dir = tempfile::tempdir().unwrap();
        let long = "ACGT".repeat(40);
        let records = [("A*01 a note", long.as_str()), ("B*01", "GG")];
        let expected = format!(">A*01 a note\n{long}\n>B*01\nGG\n");
        let plain = dir.path().join("out.fasta");
        write(&plain, records).unwrap();
        assert_eq!(std::fs::read_to_string(&plain).unwrap(), expected);
        let packed = dir.path().join("out.fasta.gz");
        write(&packed, records).unwrap();
        let bytes = std::fs::read(&packed).unwrap();
        assert_eq!(
            bytes[..2],
            [0x1f, 0x8b],
            "a gzip file starts with these bytes"
        );
        let mut unpacked = String::new();
        std::io::Read::read_to_string(
            &mut flate2::read::MultiGzDecoder::new(&bytes[..]),
            &mut unpacked,
        )
        .unwrap();
        assert_eq!(unpacked, expected);
        // What was written is read back as the same records.
        let back = read(&packed).unwrap();
        assert_eq!(back.len(), 2);
        assert_eq!(
            (back[0].description.as_str(), back[0].sequence.as_str()),
            records[0]
        );
        // No record: a file that holds nothing.
        let none = dir.path().join("none.fasta");
        write(&none, []).unwrap();
        assert_eq!(std::fs::read(&none).unwrap(), b"");
        // A result that is printed is the same text.
        assert_eq!(text(records).unwrap(), expected);
        assert_eq!(text([]).unwrap(), "");
    }
}
