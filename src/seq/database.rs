//! Allele databases loaded from FASTA.

use std::collections::HashSet;
use std::path::Path;
use std::sync::OnceLock;

use fancy_regex::Regex;

use crate::error::{Error, Result};
use crate::io::fasta::read_fasta;

/// One database entry. `name` is the complete FASTA header line.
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

/// Load a database without consistency checks.
pub fn load_database(path: &Path) -> Result<Vec<Allele>> {
    Ok(read_fasta(path)?
        .into_iter()
        .map(|r| Allele::new(r.description, r.sequence))
        .collect())
}

/// Load a database and require well-formed, unique names and sequences.
pub fn load_validated_database(path: &Path) -> Result<Vec<Allele>> {
    let alleles = load_database(path)?;
    let mut names = HashSet::new();
    let mut sequences = HashSet::new();
    for (index, allele) in alleles.iter().enumerate() {
        let problem = if allele.sequence.is_empty() {
            Some(format!("'{}' has no sequence", allele.name))
        } else if !is_valid_identifier(&allele.name) {
            Some(format!(
                "'{}' is not an allele name; names look like IGHV1-69*01",
                allele.name
            ))
        } else if !names.insert(allele.name.as_str()) {
            Some(format!("the name '{}' occurs more than once", allele.name))
        } else if !sequences.insert(allele.sequence.as_str()) {
            let first = alleles[..index]
                .iter()
                .find(|other| other.sequence == allele.sequence)
                .map_or("another allele", |other| other.name.as_str());
            Some(format!(
                "'{}' and '{first}' have the same sequence; keep one of them",
                allele.name
            ))
        } else {
            None
        };
        if let Some(problem) = problem {
            return Err(Error::parse(path, problem));
        }
    }
    Ok(alleles)
}

/// Allele naming rule: `GENE*ALLELE`, optionally with one `_S<hash>` suffix.
pub fn is_valid_identifier(id: &str) -> bool {
    static PATTERN: OnceLock<Regex> = OnceLock::new();
    let pattern = PATTERN.get_or_init(|| {
        Regex::new(r"[A-Z].*\d.*\*(.*S.*\d.*|.*\d+$)").expect("identifier pattern is valid")
    });
    let underscores = id.matches('_').count();
    let stars = id.matches('*').count();
    pattern.is_match(id).unwrap_or(false) && underscores <= 1 && stars <= 1
}

/// Whether a sequence contains only unambiguous bases.
pub fn is_unambiguous_dna(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identifier_rule() {
        assert!(is_valid_identifier("IGHV1-2*02"));
        assert!(is_valid_identifier("IGHV1-2*02_S1234"));
        assert!(!is_valid_identifier("IGHV1-2"));
        assert!(!is_valid_identifier("IGHV1-2*02_S1_S2"));
        assert!(!is_valid_identifier("ighv1-2*02x"));
    }
}
