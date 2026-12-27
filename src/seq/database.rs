//! The allele database: the alleles a command looks for, read from a
//! FASTA file.

use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::io::fasta::{note_names_by_field, read_fasta, FastaRecord};
use crate::seq::dna::{other_letter, UNREAD};
use crate::seq::gene_of;

/// One database entry. `name` is the name of the allele in the FASTA
/// header line ([`crate::io::fasta::allele_name_of`]: the first word,
/// or its field `GENE*ALLELE`), `sequence` is in upper case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Allele {
    pub name: String,
    pub sequence: String,
}

impl Allele {
    pub fn new(name: impl Into<String>, sequence: impl Into<String>) -> Self {
        Allele {
            name: name.into(),
            sequence: sequence.into(),
        }
    }
}

/// The records of a FASTA file as alleles, as they stand in the file:
/// the name is the name of the allele in the header, the sequence is in
/// upper case. For the commands that work on such files (`fasta diff`,
/// `fasta add-hash`), which have to read files that are not yet fit to
/// be a database.
pub fn load_alleles(path: &Path) -> Result<Vec<Allele>> {
    let records = read_fasta(path)?;
    note_names_by_field(path, &records);
    Ok(records
        .into_iter()
        .map(|record| {
            let name = record.allele_name().to_string();
            Allele::new(name, record.sequence)
        })
        .collect())
}

/// What is wrong with one entry taken by itself, or `None`.
fn fault_of(record: &FastaRecord) -> Option<String> {
    let name = record.allele_name();
    if name.is_empty() {
        return Some(
            "this entry has no name. Every allele needs one, written directly after the '>' (for example >IGHV1-69*01)"
                .to_string(),
        );
    }
    if gene_of(name).is_empty() {
        return Some(format!(
            "the name '{name}' names no gene: nothing stands before its '*'. An allele is named GENE*ALLELE (for example IGHV1-69*01)"
        ));
    }
    if record.sequence.is_empty() {
        return Some(format!(
            "the allele '{name}' has no sequence. Remove the entry or give it its sequence"
        ));
    }
    let (place, letter) = other_letter(&record.sequence)?;
    let remedy = if matches!(letter, '.' | '-') {
        "The sequences of a database are written without gaps: take the file without the gaps of an alignment"
    } else {
        "Write N for a base that is not known, or remove the entry"
    };
    Some(format!(
        "the sequence of the allele '{name}' holds '{letter}' (its letter {}), which is no base. A sequence is written with A, C, G, T and N. {remedy}",
        place + 1
    ))
}

/// Load the alleles a command looks for.
///
/// A database is read strictly, because results are reported by name
/// and could not be told apart afterwards. Every entry has a name with a
/// gene in it and a sequence of A, C, G, T and N, and every name stands
/// once. A file that breaks this is refused with the line of the entry;
/// no entry is left out or mended with a warning.
///
/// An N in an allele says nothing about the base at its place. The
/// alleles that hold one are pointed out; what a command does with them,
/// it says itself.
pub fn load_database(path: &Path) -> Result<Vec<Allele>> {
    let records = read_fasta(path)?;
    note_names_by_field(path, &records);
    let refuse = |record: &FastaRecord, fault: String| {
        Error::parse(path, format!("line {}: {fault}", record.line))
    };
    let mut first: HashMap<&str, &FastaRecord> = HashMap::new();
    for record in &records {
        if let Some(fault) = fault_of(record) {
            return Err(refuse(record, fault));
        }
        let name = record.allele_name();
        if let Some(earlier) = first.insert(name, record) {
            let fault = if earlier.sequence == record.sequence {
                format!(
                    "the allele '{name}' stands a second time, with the sequence it has in line {}. A database names every allele once: remove one of the two entries",
                    earlier.line
                )
            } else {
                format!(
                    "the name '{name}' stands a second time, for another sequence than in line {}. Give every sequence a name of its own: results are reported by name",
                    earlier.line
                )
            };
            return Err(refuse(record, fault));
        }
    }
    let alleles: Vec<Allele> = records
        .iter()
        .map(|record| Allele::new(record.allele_name(), record.sequence.as_str()))
        .collect();

    let named_whole: Vec<&str> = alleles
        .iter()
        .map(|allele| allele.name.as_str())
        .filter(|name| !name.contains('*'))
        .collect();
    if let Some(first) = named_whole.first() {
        crate::info!(
            "{}: {} of {} names hold no '*' (the first is {first}). Such a name is taken for a gene with this one allele: what is worked out by gene (the share of an allele among the reads of its gene, the genotype) is worked out for it alone",
            path.display(),
            named_whole.len(),
            alleles.len()
        );
    }
    let unread: Vec<&str> = alleles
        .iter()
        .filter(|allele| allele.sequence.as_bytes().contains(&UNREAD))
        .map(|allele| allele.name.as_str())
        .collect();
    if let Some(first) = unread.first() {
        crate::warn!(
            "{}: {} of {} alleles hold an N (the first is {first}). An N stands for a base that is not known: it says nothing about the allele at its place",
            path.display(),
            unread.len(),
            alleles.len()
        );
    }
    Ok(alleles)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn file(text: &str) -> tempfile::NamedTempFile {
        let mut file = tempfile::Builder::new()
            .suffix(".fasta")
            .tempfile()
            .unwrap();
        file.write_all(text.as_bytes()).unwrap();
        file
    }

    /// What `load_database` says of a file it refuses, without the path.
    fn refused(text: &str) -> String {
        let db = file(text);
        let said = load_database(db.path()).unwrap_err().to_string();
        let path = format!("{}: ", db.path().display());
        said.strip_prefix(&path)
            .unwrap_or_else(|| panic!("the message does not begin with the file: {said}"))
            .to_string()
    }

    #[test]
    fn the_name_is_the_first_word_and_the_bases_are_upper_donor() {
        let db = file(">IGHV1-2*02 a remark\nacgt\nAcGt\n>IGHV1-2*04\tmore\nACGA\n");
        assert_eq!(
            load_database(db.path()).unwrap(),
            vec![
                Allele::new("IGHV1-2*02", "ACGTACGT"),
                Allele::new("IGHV1-2*04", "ACGA"),
            ]
        );
    }

    /// A name stands once. The second entry is named with its line and
    /// the line of the first, whether it repeats the sequence or not: a
    /// database is not mended while it is read.
    #[test]
    fn a_name_that_stands_twice_is_refused_with_both_lines() {
        let said = refused(">A*01\nACGT\n>B*01\nACGA\n>A*01\nacgt\n");
        assert!(
            said.starts_with(
                "line 5: the allele 'A*01' stands a second time, with the sequence it has in line 1."
            ),
            "{said}"
        );
        let said = refused(">A*01\nACGT\n\n>A*01 the other\nACGA\n");
        assert!(
            said.starts_with(
                "line 4: the name 'A*01' stands a second time, for another sequence than in line 1."
            ),
            "{said}"
        );
        // The commands that mend such files see every record.
        let db = file(">A*01\nACGT\n>B*01\nACGA\n>A*01\nacgt\n");
        assert_eq!(load_alleles(db.path()).unwrap().len(), 3);
    }

    #[test]
    fn an_entry_without_name_gene_or_sequence_is_refused_with_its_line() {
        let said = refused(">A*01\nACGT\n>\nACGT\n");
        assert!(
            said.starts_with("line 3: this entry has no name."),
            "{said}"
        );
        // A blank after the mark: the first word of the line is empty.
        let said = refused("> A*01\nACGT\n");
        assert!(
            said.starts_with("line 1: this entry has no name."),
            "{said}"
        );
        let said = refused(">A*01\n>B*01\nACGT\n");
        assert!(
            said.starts_with("line 1: the allele 'A*01' has no sequence."),
            "{said}"
        );
        let said = refused(">A*01\nACGT\n>*02\nACGT\n");
        assert!(
            said.starts_with("line 3: the name '*02' names no gene"),
            "{said}"
        );
    }

    /// A name line that begins with a blank was read as bases of the
    /// entry above it: two alleles were lost, and the warning spoke of
    /// letters. The line is named.
    #[test]
    fn a_name_line_that_begins_with_a_blank_is_refused_where_it_stands() {
        let said = refused(">A*01\nACGT\n >B*01\nGGCC\n>C*01\nTTAA\n");
        assert!(
            said.starts_with("line 3: a blank stands before the '>'."),
            "{said}"
        );
    }

    /// An N is a base that is not known, and stays. Every other letter
    /// that is no base makes the entry no sequence: it is refused with
    /// its name, the letter and where the letter stands.
    #[test]
    fn a_letter_that_is_no_base_is_refused_with_the_name_of_the_allele() {
        let db = file(">A*01\nACNT\n>B*01\nacgn\n");
        assert_eq!(
            load_database(db.path()).unwrap(),
            vec![Allele::new("A*01", "ACNT"), Allele::new("B*01", "ACGN")]
        );
        let said = refused(">A*01\nACGT\n>B*01\nACGT\nACRT\n");
        assert!(
            said.starts_with(
                "line 3: the sequence of the allele 'B*01' holds 'R' (its letter 7), which is no base."
            ),
            "{said}"
        );
        assert!(
            said.contains("Write N for a base that is not known"),
            "{said}"
        );
        // The gaps of an aligned file.
        let said = refused(">A*01\nAC..GT\n");
        assert!(
            said.starts_with("line 1: the sequence of the allele 'A*01' holds '.' (its letter 3)"),
            "{said}"
        );
        assert!(said.contains("written without gaps"), "{said}");
        // A letter of another alphabet is counted as one letter.
        let said = refused(">A*01\nACéGT\n");
        assert!(
            said.starts_with("line 1: the sequence of the allele 'A*01' holds 'é' (its letter 3)"),
            "{said}"
        );
    }
}
