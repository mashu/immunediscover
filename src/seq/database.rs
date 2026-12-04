//! Allele databases loaded from FASTA.

use std::path::Path;

use crate::error::Result;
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
