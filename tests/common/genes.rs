//! Made-up genes with their alleles and the bases beside them, the reads
//! of a plate built from them, and their database.

use std::fmt::Write as _;
use std::path::Path;

use super::plate::{substitute, Generator, HEPTAMER};

/// The reads of a plate as `preprocess demultiplex` writes them.
pub struct Reads {
    pub rows: String,
    pub number: usize,
}

impl Reads {
    pub fn new() -> Reads {
        Reads {
            rows: String::from("well\tdonor\tname\tgenomic_sequence\n"),
            number: 0,
        }
    }

    pub fn add(&mut self, well: usize, donor: &str, read: &str, count: usize) {
        for _ in 0..count {
            self.number += 1;
            let _ = writeln!(self.rows, "{well}\t{donor}\tread{}\t{read}", self.number);
        }
    }

    pub fn write(&self, dir: &Path) {
        std::fs::write(dir.join("reads.tsv"), &self.rows).unwrap();
    }
}

/// A made-up gene: what stands before and after it in every read, and
/// its alleles.
pub struct Locus {
    pub name: String,
    pub before: String,
    pub after: String,
    pub alleles: Vec<String>,
}

impl Locus {
    /// A gene of 300 bases with `alleles` alleles. The second and later
    /// alleles differ from the first at three bases each, and from one
    /// another at six.
    pub fn made(rng: &mut Generator, name: &str, alleles: usize) -> Locus {
        let first = rng.sequence(300);
        let alleles = (0..alleles)
            .map(|number| {
                (0..3)
                    .map(|place| 40 + 70 * place + 11 * number)
                    .filter(|_| number > 0)
                    .fold(first.clone(), |allele, place| substitute(&allele, place))
            })
            .collect();
        Locus {
            name: name.to_string(),
            before: rng.sequence(30),
            after: rng.sequence(33),
            alleles,
        }
    }

    /// A read that holds `allele` of the gene.
    pub fn read(&self, allele: &str) -> String {
        format!("{}{allele}{HEPTAMER}{}", self.before, self.after)
    }
}

/// Write the alleles of the genes as the database.
pub fn write_database(dir: &Path, genes: &[Locus]) {
    let mut database = String::new();
    for gene in genes {
        for (number, allele) in gene.alleles.iter().enumerate() {
            let _ = writeln!(database, ">{}*0{}\n{allele}", gene.name, number + 1);
        }
    }
    std::fs::write(dir.join("db.fasta"), database).unwrap();
}
