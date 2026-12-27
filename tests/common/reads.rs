//! Made-up reads and databases, written as the program reads them: FASTQ
//! files and index sheets for `preprocess demultiplex`, tables of reads
//! and FASTA databases for the searches.

use std::fmt::Write as _;
use std::path::Path;

use super::plate::{Generator, HEPTAMER};

/// The header of an index sheet.
pub const SHEET: &str = "forward_index\treverse_index\tdonor\n";

/// The bases between the indices of the reads of [`two_reads`].
pub const SHORT_INSERT: &str = "GATTACAGATTACAGATTACAGATTACA";

/// A FASTQ of the reads `(name, bases)`, every base of quality 40.
pub fn fastq(reads: &[(impl AsRef<str>, String)]) -> String {
    reads
        .iter()
        .map(|(name, bases)| {
            let name = name.as_ref();
            format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len()))
        })
        .collect()
}

/// Two reads, of the wells with the indices AACCGGTT/TTGGCCAA and
/// CCCCAAAA/GGGGTTTT, as `tiny.fastq`.
pub fn two_reads(dir: &Path) {
    std::fs::write(
        dir.join("tiny.fastq"),
        fastq(&[
            ("r1", format!("AACCGGTT{SHORT_INSERT}TTGGCCAA")),
            ("r3", format!("CCCCAAAA{SHORT_INSERT}GGGGTTTT")),
        ]),
    )
    .unwrap();
}

/// The reverse complement of bases; a letter that is no base stays as it
/// is.
pub fn reverse_complement(bases: &str) -> String {
    bases
        .chars()
        .rev()
        .map(|base| match base {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

/// A table of reads as `preprocess demultiplex` writes it, from
/// (well, donor, read); the reads are named in their order.
pub fn write_reads(path: &Path, reads: &[(usize, String, String)]) {
    let mut text = String::from("well\tdonor\tname\tgenomic_sequence\texpected_errors\n");
    for (number, (well, donor, read)) in reads.iter().enumerate() {
        let _ = writeln!(text, "{well}\t{donor}\tread{number}\t{read}\t0.25");
    }
    std::fs::write(path, text).unwrap();
}

/// `count` reads of `read` for a donor in a well, for [`write_reads`].
pub fn copies(well: usize, donor: &str, read: &str, count: usize) -> Vec<(usize, String, String)> {
    (0..count)
        .map(|_| (well, donor.to_string(), read.to_string()))
        .collect()
}

/// A FASTA file of the records `(name, bases)`.
pub fn write_fasta(path: &Path, records: &[(&str, &str)]) {
    let text: String = records
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(path, text).unwrap();
}

/// Bases before an allele and behind it (the heptamer first) in the
/// reads of a test.
pub fn around(rng: &mut Generator) -> (String, String) {
    (rng.sequence(30), format!("{HEPTAMER}{}", rng.sequence(40)))
}

/// The heptamers of the heavy chain that are built in.
pub const LISTED: [&str; 5] = ["CACAGTG", "CACAATG", "CACAGAG", "CACGGTG", "CACAGCG"];

/// Bases that hold nothing a listed heptamer could be taken for.
pub fn without_heptamer(rng: &mut Generator, length: usize) -> String {
    loop {
        let bases = rng.sequence(length);
        let near = bases.as_bytes().windows(7).any(|window| {
            LISTED.iter().any(|listed| {
                let differing = window
                    .iter()
                    .zip(listed.bytes())
                    .filter(|(a, b)| **a != *b)
                    .count();
                differing <= 1
            })
        });
        if !near {
            return bases;
        }
    }
}
