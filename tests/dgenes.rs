//! `discover dgenes` from the command line: a table that does not depend
//! on the order of the reads.
//!
//! The reads and databases are made up here, from fixed seeds.

mod common;

use std::fmt::Write as _;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

/// A table of reads as `preprocess demultiplex` writes it, from
/// (well, donor, read); the reads are named in their order.
fn write_reads(path: &Path, reads: &[(usize, String, String)]) {
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\texpected_errors\n");
    for (number, (well, donor, read)) in reads.iter().enumerate() {
        let _ = writeln!(text, "{well}\t{donor}\tread{number}\t{read}\t0.25");
    }
    std::fs::write(path, text).unwrap();
}

fn write_fasta(path: &Path, records: &[(&str, &str)]) {
    let text: String = records
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(path, text).unwrap();
}

/// `count` reads of `read` for a donor.
fn copies(well: usize, donor: &str, read: &str, count: usize) -> Vec<(usize, String, String)> {
    (0..count)
        .map(|_| (well, donor.to_string(), read.to_string()))
        .collect()
}

/// The named columns of every row.
fn rows(frame: &Frame, names: &[&str]) -> Vec<Vec<String>> {
    let columns: Vec<Vec<String>> = names.iter().map(|name| column(frame, name)).collect();
    (0..frame.nrows())
        .map(|row| columns.iter().map(|column| column[row].clone()).collect())
        .collect()
}

#[test]
fn the_table_of_d_genes_does_not_depend_on_the_order_of_the_reads() {
    let before = "GGTTTTTGTACTGATCGATCACACTGTG";
    let after = "CACAGTGTTGACCGATGACACAAAAACC";
    // One base of the heptamer before the gene changed.
    let other_before = "GGTTTTTGTACTGATCGATCACATTGTG";
    let known = [
        ("IGHD1-1*01", "GGTATAGTGGGAGCTAC"),
        ("IGHD2-2*01", "AGGATATTGTAGTGGTGGTAGC"),
        ("IGHD3-3*01", "GTATTACTATGGTTCGGGGAGTTATTATAAC"),
    ];
    let mut reads: Vec<(usize, String, String)> = Vec::new();
    let read = |before: &str, gene: &str| {
        format!("TTTTTTCCCCCCGGGGGG{before}{gene}{after}AAACCCGGGTTTAAA")
    };
    for donor in 1..=12 {
        let name = format!("D{donor:02}");
        for (allele, gene) in known {
            if (donor, allele) == (1, "IGHD1-1*01") {
                // As many reads with one heptamer before it as with the
                // other.
                reads.extend(copies(donor, &name, &read(other_before, gene), 15));
                reads.extend(copies(donor, &name, &read(before, gene), 15));
            } else {
                reads.extend(copies(donor, &name, &read(before, gene), 30));
            }
        }
    }
    // Five reads in which a base of the gene was not read.
    reads.extend(copies(2, "D02", &read(before, "GGTATAGTNGGAGCTAC"), 5));

    let mut tables = Vec::new();
    for turned in [false, true] {
        let dir = tempfile::tempdir().unwrap();
        let database: Vec<(&str, &str)> = known.to_vec();
        write_fasta(&dir.path().join("d.fasta"), &database);
        let mut ordered = reads.clone();
        if turned {
            ordered.reverse();
        }
        write_reads(&dir.path().join("reads.tsv"), &ordered);
        let output = run(
            dir.path(),
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "d.fasta",
                "d.tsv",
                "--no-plot",
            ],
        );
        let said = printed(&output);
        assert!(
            said.contains(
                "In 5 reads that hold a letter other than A, C, G and T no D gene was found"
            ),
            "{said}"
        );
        let found = table(dir.path().join("d.tsv.gz"));
        assert_eq!(found.nrows(), 36);
        assert!(column(&found, "sequence")
            .iter()
            .all(|sequence| sequence.bytes().all(|base| b"ACGT".contains(&base))));
        // The rows as they stand in the file: their order is part of it.
        let names: Vec<&str> = found.names().iter().map(String::as_str).collect();
        tables.push(rows(&found, &names));
    }
    assert_eq!(tables[0], tables[1]);
}
