//! Allele databases loaded from FASTA.

use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::io::fasta::{note_names_by_field, read_fasta};
use crate::seq::dna::only_bases;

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

/// Load the alleles a command searches for.
///
/// Every allele has a name and a sequence, and a name stands for one
/// sequence: a file that breaks this is refused, because the results
/// could not be told apart afterwards. An allele that is listed twice,
/// name and sequence, is kept once. Letters other than A, C, G and T are
/// pointed out; such an allele is searched for as it is written.
pub fn load_database(path: &Path) -> Result<Vec<Allele>> {
    let mut alleles: Vec<Allele> = Vec::new();
    let mut by_name: HashMap<String, usize> = HashMap::new();
    let mut repeated = 0usize;
    let mut other_letters: Vec<&str> = Vec::new();
    let records = load_alleles(path)?;
    for (number, allele) in records.iter().enumerate() {
        if allele.name.is_empty() {
            return Err(Error::parse(
                path,
                format!(
                    "record {} has no name. Every allele needs one, written after '>' (for example >IGHV1-69*01)",
                    number + 1
                ),
            ));
        }
        if allele.sequence.is_empty() {
            return Err(Error::parse(
                path,
                format!(
                    "the allele '{}' has no sequence. Remove the record or give it its sequence",
                    allele.name
                ),
            ));
        }
        match by_name.get(&allele.name) {
            Some(&first) if alleles[first].sequence == allele.sequence => repeated += 1,
            Some(_) => {
                return Err(Error::parse(
                    path,
                    format!(
                        "the name '{}' stands for two different sequences. Give every sequence a name of its own: results are reported by name",
                        allele.name
                    ),
                ));
            }
            None => {
                if !only_bases(&allele.sequence) {
                    other_letters.push(&allele.name);
                }
                by_name.insert(allele.name.clone(), alleles.len());
                alleles.push(allele.clone());
            }
        }
    }
    if repeated > 0 {
        crate::warn!(
            "{}: {repeated} {} listed more than once, with the same name and sequence; each is used once",
            path.display(),
            if repeated == 1 {
                "allele is"
            } else {
                "alleles are"
            }
        );
    }
    if let Some(first) = other_letters.first() {
        crate::warn!(
            "{}: {} of {} alleles hold letters other than A, C, G and T (the first is {first}). Such a letter stands for no base of a read: an N in an allele is a difference from every read",
            path.display(),
            other_letters.len(),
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

    #[test]
    fn the_name_is_the_first_word_and_the_bases_are_upper_case() {
        let db = file(">IGHV1-2*02 a remark\nacgt\nAcGt\n>IGHV1-2*04\tmore\nACGA\n");
        assert_eq!(
            load_database(db.path()).unwrap(),
            vec![
                Allele::new("IGHV1-2*02", "ACGTACGT"),
                Allele::new("IGHV1-2*04", "ACGA"),
            ]
        );
    }

    #[test]
    fn an_allele_listed_twice_is_used_once() {
        let db = file(">A*01\nACGT\n>B*01\nACGA\n>A*01\nacgt\n");
        assert_eq!(
            load_database(db.path()).unwrap(),
            vec![Allele::new("A*01", "ACGT"), Allele::new("B*01", "ACGA")]
        );
        // The commands that mend such files see every record.
        assert_eq!(load_alleles(db.path()).unwrap().len(), 3);
    }

    #[test]
    fn one_name_for_two_sequences_is_refused() {
        let db = file(">A*01\nACGT\n>A*01\nACGA\n");
        let message = load_database(db.path()).unwrap_err().to_string();
        assert!(
            message.contains("'A*01' stands for two different sequences"),
            "{message}"
        );
        assert_eq!(load_alleles(db.path()).unwrap().len(), 2);
    }

    #[test]
    fn an_allele_without_name_or_sequence_is_refused() {
        let nameless = file(">\nACGT\n");
        let message = load_database(nameless.path()).unwrap_err().to_string();
        assert!(message.contains("record 1 has no name"), "{message}");
        let empty = file(">A*01\n>B*01\nACGT\n");
        let message = load_database(empty.path()).unwrap_err().to_string();
        assert!(message.contains("'A*01' has no sequence"), "{message}");
    }

    #[test]
    fn other_letters_are_kept_as_written() {
        let db = file(">A*01\nACNT\n");
        assert_eq!(
            load_database(db.path()).unwrap(),
            vec![Allele::new("A*01", "ACNT")]
        );
    }
}
