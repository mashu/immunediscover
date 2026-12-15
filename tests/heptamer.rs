//! `search heptamer` from the command line: what it reports as a new
//! sequence and where it ends one, sequences with a letter that is no
//! base, and the list of heptamers it is given.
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

fn texts(expected: &[&[&str]]) -> Vec<Vec<String>> {
    expected
        .iter()
        .map(|row| row.iter().map(|cell| cell.to_string()).collect())
        .collect()
}

/// The heptamers of the heavy chain that are built in.
const LISTED: [&str; 5] = ["CACAGTG", "CACAATG", "CACAGAG", "CACGGTG", "CACAGCG"];

/// Bases that hold nothing a listed heptamer could be taken for.
fn without_heptamer(rng: &mut Generator, length: usize) -> String {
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

fn heptamer(dir: &Path, more: &[&str]) -> (Frame, String) {
    let mut arguments = vec![
        "search",
        "heptamer",
        "reads.tsv",
        "db.fasta",
        "hits.tsv",
        "summary.tsv",
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    let output = run(dir, &arguments);
    (table(dir.join("summary.tsv")), printed(&output))
}

#[test]
fn a_database_allele_is_not_reported_a_second_time_as_a_new_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0003_4E97_0003);
    let first = without_heptamer(&mut rng, 100);
    // The second allele differs in one of the last eight bases, which
    // are not looked for: both are found in a read of either.
    let second = substitute(&first, 95);
    let before = without_heptamer(&mut rng, 30);
    let after = without_heptamer(&mut rng, 30);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV1-1*02", &second)],
    );
    let mut reads = copies(1, "D01", &format!("{before}{second}{HEPTAMER}{after}"), 20);
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{first}{HEPTAMER}{after}"),
        20,
    ));
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{second}{HEPTAMER}{after}"),
        20,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, _) = heptamer(dir.path(), &[]);
    let names = [
        "case",
        "allele_name",
        "nearest_allele",
        "db_distance",
        "count",
        "gene_count",
    ];
    assert_eq!(
        rows(&found, &names),
        texts(&[
            &["D01", "IGHV1-1*02", "IGHV1-1*02", "0", "20", "20"],
            &["D02", "IGHV1-1*01", "IGHV1-1*01", "0", "20", "40"],
            &["D02", "IGHV1-1*02", "IGHV1-1*02", "0", "20", "40"],
        ])
    );
    assert_eq!(
        column(&found, "sequence"),
        [second.clone(), first.clone(), second.clone()]
    );
    // The table of reads holds every read once.
    assert_eq!(table(dir.path().join("hits.tsv.gz")).nrows(), 60);
}

#[test]
fn an_allele_is_never_reported_cut_short_for_want_of_a_heptamer() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0021_0021_0021);
    let first = without_heptamer(&mut rng, 80);
    let second = without_heptamer(&mut rng, 80);
    let before = without_heptamer(&mut rng, 30);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV2-2*01", &second)],
    );
    let mut far = |length: usize| without_heptamer(&mut rng, length);
    let mut reads = Vec::new();
    // The allele before a listed heptamer.
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{first}CACAGTG{}", far(30)),
        20,
    ));
    // The read ends with the allele.
    reads.extend(copies(1, "D01", &format!("{before}{second}"), 20));
    // A heptamer that differs in two bases from every one listed.
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{first}CTCAGTC{}", far(30)),
        20,
    ));
    // A heptamer that differs in one base, and a listed one further on.
    let between = far(25);
    let read = format!("{before}{first}CACTGTG{between}CACAGTG{}", far(10));
    reads.extend(copies(3, "D03", &read, 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let names = [
        "case",
        "allele_name",
        "db_distance",
        "count",
        "heptamer",
        "sequence",
    ];
    let expected = texts(&[
        &["D01", "IGHV1-1*01", "0", "20", "CACAGTG", &first],
        &["D01", "IGHV2-2*01", "0", "20", "", &second],
        &["D02", "IGHV1-1*01", "0", "20", "", &first],
        &["D03", "IGHV1-1*01", "0", "20", "CACTGTG", &first],
    ]);
    let (found, _) = heptamer(dir.path(), &[]);
    assert_eq!(rows(&found, &names), expected);
    // With the first bases ignored the whole allele is reported all the
    // same, and they are not counted as differences.
    let (found, _) = heptamer(dir.path(), &["--ignore-start", "3"]);
    assert_eq!(rows(&found, &names), expected);
}

#[test]
fn a_sequence_with_a_letter_other_than_a_base_is_not_reported_by_the_heptamer_search() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_4E97_0005);
    let allele = without_heptamer(&mut rng, 80);
    let before = without_heptamer(&mut rng, 30);
    let after = without_heptamer(&mut rng, 30);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    // In five reads a base of the end, which is taken from the read, was
    // not read.
    let mut unread = allele.clone().into_bytes();
    unread[76] = b'N';
    let unread = String::from_utf8(unread).unwrap();
    let mut reads = copies(1, "D01", &format!("{before}{allele}{HEPTAMER}{after}"), 20);
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{unread}{HEPTAMER}{after}"),
        5,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = heptamer(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["allele_name", "count", "sequence"]),
        texts(&[&["IGHV1-1*01", "20", &allele]])
    );
    assert!(
        said.contains("5 reads are not counted for a sequence, because its bases up to the heptamer hold a letter other than A, C, G and T"),
        "{said}"
    );
}

#[test]
fn a_heptamer_of_the_list_that_is_not_seven_bases_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0007_0007_0007);
    let allele = without_heptamer(&mut rng, 80);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(1, "D01", &format!("{allele}{HEPTAMER}"), 3),
    );
    std::fs::write(
        dir.path().join("list.json"),
        r#"{"IGHV": ["CACAGTG", "CACAG"]}"#,
    )
    .unwrap();
    let refused = failed(
        dir.path(),
        &[
            "search",
            "heptamer",
            "reads.tsv",
            "db.fasta",
            "hits.tsv",
            "summary.tsv",
            "--no-plot",
            "-j",
            "list.json",
        ],
    );
    assert!(refused.contains("list.json"), "{refused}");
    assert!(
        refused.contains("the heptamer 'CACAG' of IGHV is not 7 bases long"),
        "{refused}"
    );
}
