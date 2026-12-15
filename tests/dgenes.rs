//! `discover dgenes` from the command line: how a run ends that cannot
//! learn, or that finds nothing, and what it says of reads with unread
//! bases.

mod common;

use std::fmt::Write as _;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

/// Four known D alleles, each with its two signals: gene, nonamer,
/// spacer and heptamer before it, heptamer, spacer and nonamer after it.
const KNOWN: [(&str, [&str; 7]); 4] = [
    (
        "IGHD1-1*01",
        [
            "GGTACAACTGGAACGAC",
            "GGTTTTTGT",
            "CGCGCCACACGC",
            "CACTGTG",
            "CACAGTG",
            "AATACAGATACA",
            "TCAAAATCC",
        ],
    ),
    (
        "IGHD3-3*01",
        [
            "GTATTACGATTTTTGGAGTGGTTATTATACC",
            "TTTTTTTGG",
            "AGTAGGGCGAAT",
            "CATGGTG",
            "CACAGTG",
            "GTGTATGTTGCC",
            "ACAAAAACC",
        ],
    ),
    (
        "IGHD4-23*01",
        [
            "TGACTACGGTGGTAACTCC",
            "GGTTTTTGT",
            "TCCAGCGCTAGT",
            "CACTGTG",
            "CACAGTG",
            "TATCGTCGTAAT",
            "ACAAAAACC",
        ],
    ),
    (
        "IGHD6-13*01",
        [
            "GGGTATAGCAGCAGCTGGTAC",
            "GGTTTTTGT",
            "ACAGGTAGTCGA",
            "CACTGTG",
            "CACAGTG",
            "GTCGCACACGAG",
            "ACAAATACC",
        ],
    ),
];

/// A new D gene, read between the signals of IGHD6-13.
const NEW: &str = "GGGTATAGCTGCAGCAGGTAC";

/// A read of known allele `at` of [`KNOWN`], with `gene` between its
/// signals, and 40 random bases on either side.
fn read_of(at: usize, gene: Option<&str>) -> String {
    let mut rng = Generator(0x5EED + at as u64);
    let (left, right) = (rng.sequence(40), rng.sequence(40));
    let [known, n1, s1, h1, h2, s2, n2] = KNOWN[at].1;
    format!(
        "{left}{n1}{s1}{h1}{}{h2}{s2}{n2}{right}",
        gene.unwrap_or(known)
    )
}

/// Six donors with `copies` reads of each known allele; the last also
/// with 30 copies of `extra`.
fn write_plate(dir: &Path, copies: usize, extra: Option<&str>) {
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\n");
    let mut number = 0;
    let mut add = |donor: usize, read: &str| {
        number += 1;
        let _ = writeln!(text, "{donor}\tD{donor}\tread{number}\t{read}");
    };
    for donor in 1..=6 {
        for at in 0..KNOWN.len() {
            for _ in 0..copies {
                add(donor, &read_of(at, None));
            }
        }
    }
    if let Some(extra) = extra {
        for _ in 0..30 {
            add(6, extra);
        }
    }
    std::fs::write(dir.join("reads.tsv"), text).unwrap();
    let fasta: String = KNOWN
        .iter()
        .map(|(name, parts)| format!(">{name}\n{}\n", parts[0]))
        .collect();
    std::fs::write(dir.join("IGHD.fasta"), fasta).unwrap();
}

#[test]
fn known_alleles_with_too_few_reads_to_learn_from_end_the_run_with_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_plate(at, 5, None);
    // Before: "No exact D matches" as a warning, exit 0, no table, and a
    // record of the run that made the next run say its results were
    // there.
    for _ in 0..2 {
        let said = failed(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                "d.tsv",
                "--no-plot",
            ],
        );
        assert!(
            said.contains(
                "The model learns the signals of D genes from the known D alleles of IGHD.fasta that lie in a well in at least --train-min-count (10) reads with the same signals, and the most is 5"
            ),
            "{said}"
        );
        assert!(
            said.contains("lower --train-min-count to 5 or less, or give more reads"),
            "{said}"
        );
        assert!(!said.contains("No exact D matches"), "{said}");
        for name in ["d.tsv.gz", "d.tsv.model.tsv", "d.tsv.run.tsv"] {
            assert!(!at.join(name).exists(), "{name}");
        }
    }
    // With a count the alleles reach, it learns and reports them.
    let said = printed(&run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "d.tsv",
            "--no-plot",
            "--train-min-count",
            "5",
            "--min-count",
            "5",
        ],
    ));
    assert!(
        said.contains("to learn from those with at least --train-min-count (5) reads"),
        "{said}"
    );
    assert_eq!(table(at.join("d.tsv.gz")).nrows(), 24);
}

#[test]
fn a_run_that_finds_no_d_gene_writes_the_header_of_its_table_and_says_so() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_plate(at, 30, None);
    run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "all.tsv",
            "--no-plot",
        ],
    );
    let all = table(at.join("all.tsv.gz"));
    assert_eq!(all.nrows(), 24);
    // No read reaches the signals asked for, or no sequence the reads
    // asked for. Before, a run in which no read was kept warned "No D
    // segments detected" and wrote no table.
    for (option, value, out) in [
        ("--min-signal-log-odds", "1000", "none.tsv"),
        ("--min-count", "1000", "few.tsv"),
    ] {
        let said = printed(&run(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                out,
                "--no-plot",
                option,
                value,
            ],
        ));
        assert!(
            said.contains(
                "No D gene was found in the reads that passes the thresholds: the table has its header and no rows"
            ),
            "{said}"
        );
        let empty = table(at.join(format!("{out}.gz")));
        assert_eq!(empty.nrows(), 0, "{option}");
        assert_eq!(empty.names(), all.names(), "{option}");
    }
}

#[test]
fn reads_with_an_unread_base_in_a_signal_in_which_no_gene_was_found_are_counted() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // 30 reads of a new D gene with one base not read in the spacer
    // before it, or in the one after it. They show no D gene, as the
    // guide says, and the command says in how many reads none was found.
    // Before, it said nothing of them: they were left out by a threshold
    // after a place had been found for a gene. And with the N after the
    // gene, the signal there still counted, and the reads could be taken
    // for a gene that is not there.
    let whole = read_of(3, Some(NEW));
    let before = 40 + 9 + 5;
    let after = 40 + 28 + NEW.len() + 7 + 5;
    for place in [before, after] {
        let unread = format!("{}N{}", &whole[..place], &whole[place + 1..]);
        write_plate(at, 30, Some(&unread));
        let said = printed(&run(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                "d.tsv",
                "--no-plot",
                "--again",
            ],
        ));
        assert!(
            said.contains(
                "In 30 reads that hold a letter other than A, C, G and T no D gene was found"
            ),
            "N at {place}: {said}"
        );
        // What is found is the four known alleles in every donor.
        let found = table(at.join("d.tsv.gz"));
        assert_eq!(found.nrows(), 24, "N at {place}");
        assert!(
            column(&found, "db_distance")
                .iter()
                .all(|distance| distance == "0"),
            "N at {place}"
        );
    }
    // With the signals whole the gene is found in them.
    write_plate(at, 30, Some(&whole));
    let said = printed(&run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "whole.tsv",
            "--no-plot",
        ],
    ));
    assert!(!said.contains("letter other than"), "{said}");
    let found = table(at.join("whole.tsv.gz"));
    let sequences = column(&found, "sequence");
    let counts = column(&found, "count");
    let new: Vec<&String> = (0..found.nrows())
        .filter(|&row| sequences[row] == NEW)
        .map(|row| &counts[row])
        .collect();
    assert_eq!(new, ["30"]);
}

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
