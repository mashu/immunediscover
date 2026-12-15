//! Faults of the searches that were found by an audit and are mended.
//! One test for each: it fails on the program as it was, and passes now.
//!
//! The reads, databases and genomes are made up here, from fixed seeds.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::Path;

use immunediscover::frame::Frame;

mod common;
use common::*;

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

/// Every row of a table as text, in a fixed order.
fn sorted_rows(frame: &Frame) -> Vec<Vec<String>> {
    let names: Vec<&str> = frame.names().iter().map(String::as_str).collect();
    let mut found = rows(frame, &names);
    found.sort();
    found
}

fn texts(expected: &[&[&str]]) -> Vec<Vec<String>> {
    expected
        .iter()
        .map(|row| row.iter().map(|cell| cell.to_string()).collect())
        .collect()
}

fn exact(dir: &Path, more: &[&str]) -> (Frame, String) {
    let mut arguments = vec![
        "search",
        "exact",
        "reads.tsv",
        "db.fasta",
        "exact.tsv",
        "-g",
        "V",
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    let output = run(dir, &arguments);
    (table(dir.join("exact.tsv.gz")), printed(&output))
}

/// Bases before an allele and behind it in the reads of these tests.
fn around(rng: &mut Generator) -> (String, String) {
    (rng.sequence(30), format!("{HEPTAMER}{}", rng.sequence(40)))
}

// ---------------------------------------------------------------------
// The reads table
// ---------------------------------------------------------------------

#[test]
fn a_read_whose_name_stands_twice_in_the_table_is_counted_once() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00D0_0B1E_0001);
    let allele = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    // Twelve reads, and the same twelve once more.
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\texpected_errors\n");
    for _ in 0..2 {
        for number in 0..12 {
            let _ = writeln!(text, "1\tD01\tread{number}\t{before}{allele}{after}\t0.25");
        }
    }
    std::fs::write(dir.path().join("reads.tsv"), text).unwrap();
    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["allele_name", "count"]),
        texts(&[&["IGHV1-1*01", "12"]])
    );
    assert!(
        said.contains("12 of 24 lines repeat an earlier line of the table"),
        "{said}"
    );
}

/// Two donors whose reads were named alike: `read0`, `read1`, ... in
/// both. (Of the rows that share a name only the first was a read: the
/// second donor lost every read and was not in the table, with a
/// warning that spoke of reads given twice.)
#[test]
fn reads_of_two_donors_under_the_same_names_are_refused_and_no_donor_is_lost() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00D0_0B1E_0002);
    let allele = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\texpected_errors\n");
    for (well, donor) in [(1, "D01"), (2, "D02")] {
        for number in 0..12 {
            let _ = writeln!(
                text,
                "{well}\t{donor}\tread{number}\t{before}{allele}{after}\t0.25"
            );
        }
    }
    std::fs::write(dir.path().join("reads.tsv"), &text).unwrap();
    for command in [
        vec![
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "out.tsv",
            "-g",
            "V",
        ],
        vec![
            "search",
            "heptamer",
            "reads.tsv",
            "db.fasta",
            "out.tsv",
            "sum.tsv",
        ],
        vec!["search", "nearest", "reads.tsv", "db.fasta", "out.tsv"],
        vec![
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "out.tsv",
            "-g",
            "V",
        ],
    ] {
        let mut arguments = command.clone();
        arguments.extend(["--no-log", "--no-plot"]);
        let said = failed(dir.path(), &arguments);
        assert!(
            said.contains("reads.tsv: line 14 gives the name read0 to a second read"),
            "{command:?}: {said}"
        );
        assert!(
            said.contains("give every read a name of its own"),
            "{command:?}: {said}"
        );
    }
    // With names of their own both donors are counted.
    let named: String = text
        .lines()
        .enumerate()
        .map(|(line, row)| match line {
            0 => format!("{row}\n"),
            _ => format!("{}\n", row.replacen("read", &format!("run{line}_read"), 1)),
        })
        .collect();
    std::fs::write(dir.path().join("reads.tsv"), named).unwrap();
    let (found, _) = exact(dir.path(), &["--min-count", "1", "--min-ratio", "0"]);
    assert_eq!(
        rows(&found, &["case", "allele_name", "count"]),
        texts(&[&["D01", "IGHV1-1*01", "12"], &["D02", "IGHV1-1*01", "12"]])
    );
}

// ---------------------------------------------------------------------
// search exact
// ---------------------------------------------------------------------

#[test]
fn a_read_counts_for_the_longest_allele_at_a_place_and_not_for_those_inside_it() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0006_0006_0006);
    let long = rng.sequence(60);
    let other = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            ("IGHV1-1*01", &long),
            // The start, the end and the middle of the first allele.
            ("IGHV1-1*02", &long[..50]),
            ("IGHV1-1*03", &long[10..]),
            ("IGHV1-1*04", &long[5..55]),
            ("IGHV2-2*01", &other),
            // The same bases under a second name.
            ("IGHV2-2*02", &other),
        ],
    );
    // The second allele alone: the read goes on otherwise behind it.
    let only_start = format!("{}{}", &long[..50], substitute(&long[50..], 0));
    let mut reads = Vec::new();
    reads.extend(copies(1, "A", &format!("{before}{long}{after}"), 20));
    reads.extend(copies(1, "A", &format!("{before}{other}{after}"), 10));
    reads.extend(copies(2, "B", &format!("{before}{only_start}{after}"), 20));
    reads.extend(copies(2, "B", &format!("{before}{other}{after}"), 10));
    // Two alleles at two places of one read count both.
    let both = format!("{before}{long}{after}{before}{other}{after}");
    reads.extend(copies(3, "C", &both, 15));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &[]);
    let names = ["case", "allele_name", "count", "gene_count"];
    assert_eq!(
        rows(&found, &names),
        texts(&[
            &["A", "IGHV1-1*01", "20", "20"],
            &["A", "IGHV2-2*01", "10", "10"],
            &["B", "IGHV1-1*02", "20", "20"],
            &["B", "IGHV2-2*01", "10", "10"],
            &["C", "IGHV1-1*01", "15", "15"],
            &["C", "IGHV2-2*01", "15", "15"],
        ])
    );
    for share in column(&found, "allele_share_of_gene") {
        assert_eq!(share.parse::<f64>().unwrap(), 1.0);
    }
    // The allele that is in the database twice is reported under its
    // first name, and the log says so.
    assert!(said.contains("IGHV2-2*02 (as IGHV2-2*01)"), "{said}");
}

/// Two entries of a database that are parts of one sequence, cut at
/// different ends, both lie in a read that holds that sequence. The read
/// is one molecule of one gene and counts once. (It counted for both: a
/// donor with one allele had twice the reads of the gene and two alleles
/// with half of them each.)
#[test]
fn a_read_counts_once_where_two_alleles_overlap() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0006_0006_0007);
    let whole = rng.sequence(66);
    let other = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            // Without the last six bases, and without the first six.
            ("IGHV1-1*02", &whole[..60]),
            ("IGHV1-1*03", &whole[6..]),
            ("IGHV2-2*01", &other),
        ],
    );
    let mut reads = Vec::new();
    // The whole sequence: both entries lie in the read.
    reads.extend(copies(1, "A", &format!("{before}{whole}{after}"), 20));
    reads.extend(copies(1, "A", &format!("{before}{other}{after}"), 10));
    // Only the second entry: the read differs before it.
    let second = format!("{}{}", substitute(&whole[..6], 5), &whole[6..]);
    reads.extend(copies(2, "B", &format!("{before}{second}{after}"), 20));
    reads.extend(copies(2, "B", &format!("{before}{other}{after}"), 10));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["case", "allele_name", "count", "gene_count"]),
        texts(&[
            &["A", "IGHV1-1*02", "20", "20"],
            &["A", "IGHV2-2*01", "10", "10"],
            &["B", "IGHV1-1*03", "20", "20"],
            &["B", "IGHV2-2*01", "10", "10"],
        ])
    );
    for share in column(&found, "allele_share_of_gene") {
        assert_eq!(share.parse::<f64>().unwrap(), 1.0);
    }
    assert!(
        said.contains(
            "20 reads hold two database sequences that overlap at one place of the read, \
             neither inside the other"
        ),
        "{said}"
    );
    assert!(
        said.contains("Counted: IGHV1-1*02 and not IGHV1-1*03 (20 reads)"),
        "{said}"
    );
}

#[test]
fn an_allele_with_a_letter_other_than_a_base_is_never_found() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_4E4E_0005);
    let allele = rng.sequence(60);
    let mut unknown = rng.sequence(60).into_bytes();
    unknown[30] = b'N';
    let unknown = String::from_utf8(unknown).unwrap();
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &allele), ("IGHV3-3*01", &unknown)],
    );
    let mut reads = copies(1, "D01", &format!("{before}{allele}{after}"), 20);
    // Reads that hold the letters of the second allele, the N too.
    reads.extend(copies(1, "D01", &format!("{before}{unknown}{after}"), 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["allele_name", "count"]),
        texts(&[&["IGHV1-1*01", "20"]])
    );
    assert!(
        said.contains(
            "1 of 2 alleles are not looked for, because they hold letters other than A, C, G and T"
        ),
        "{said}"
    );
    assert!(said.contains("IGHV3-3*01"), "{said}");
}

/// A database as IMGT/GENE-DB hands it out. (An allele was named by the
/// first word of its header, `M99641|IGHV1-1*01|Homo`, and its gene was
/// `M99641|IGHV1-1`: every allele a gene of its own, and the share of an
/// allele in its gene 1 whatever the donor held.)
#[test]
fn a_database_with_the_headers_of_imgt_is_the_database_with_plain_names() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x1347_0D0B_0001);
    let first = rng.sequence(60);
    let second = substitute(&first, 30);
    let other = rng.sequence(60);
    let (before, after) = around(&mut rng);
    let mut reads = copies(1, "D01", &format!("{before}{first}{after}"), 30);
    reads.extend(copies(1, "D01", &format!("{before}{second}{after}"), 10));
    reads.extend(copies(1, "D01", &format!("{before}{other}{after}"), 20));
    reads.extend(copies(2, "D02", &format!("{before}{second}{after}"), 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let plain = [
        ("IGHV1-1*01", first.as_str()),
        ("IGHV1-1*02", second.as_str()),
        ("IGHV3-3*01", other.as_str()),
    ];
    write_fasta(&dir.path().join("db.fasta"), &plain);
    let (expected, _) = exact(dir.path(), &[]);
    assert_eq!(
        rows(
            &expected,
            &["case", "gene", "allele_name", "count", "ratio"]
        ),
        texts(&[
            &["D01", "IGHV1-1", "IGHV1-1*01", "30", "1.0"],
            &["D01", "IGHV1-1", "IGHV1-1*02", "10", "0.3333333333333333"],
            &["D01", "IGHV3-3", "IGHV3-3*01", "20", "1.0"],
            &["D02", "IGHV1-1", "IGHV1-1*02", "20", "1.0"],
        ])
    );
    let imgt = [
        (
            "M99641|IGHV1-1*01|Homo sapiens|F|V-REGION|1..60|60 nt|1| | | | |60+0=60| | |",
            first.as_str(),
        ),
        (
            "X62106|IGHV1-1*02|Homo sapiens|F|V-REGION|1..60|60 nt|1| | | | |60+0=60| | |",
            second.as_str(),
        ),
        (
            "L06612|IGHV3-3*01|Homo sapiens|F|V-REGION|1..60|60 nt|1| | | | |60+0=60| | |",
            other.as_str(),
        ),
    ];
    write_fasta(&dir.path().join("db.fasta"), &imgt);
    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(sorted_rows(&found), sorted_rows(&expected));
    assert!(
        said.contains("db.fasta: 3 of 3 names are made of fields separated by |"),
        "{said}"
    );
    assert!(
        said.contains("The allele is named by the field of the form GENE*ALLELE: IGHV1-1*01"),
        "{said}"
    );
    // The other commands that read the file name its alleles alike.
    let merged = run(
        dir.path(),
        &["fasta", "merge", "db.fasta", "merged.fasta", "--no-log"],
    );
    assert!(merged.status.success(), "{}", printed(&merged));
    let text = std::fs::read_to_string(dir.path().join("merged.fasta")).unwrap();
    let headers: Vec<&str> = text.lines().filter(|line| line.starts_with('>')).collect();
    assert_eq!(
        headers,
        imgt.map(|(header, _)| format!(">{} {header}", header.split('|').nth(1).unwrap()))
    );
    let hashed = run(dir.path(), &["fasta", "add-hash", "db.fasta", "--no-log"]);
    let names: Vec<String> = String::from_utf8_lossy(&hashed.stdout)
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(|line| line.split_whitespace().next().unwrap_or("").to_string())
        .collect();
    assert_eq!(names.len(), 3, "{}", printed(&hashed));
    for (name, (allele, _)) in names.iter().zip(plain) {
        assert!(
            name.starts_with(&format!("{allele}_S")),
            "{name} is named after {allele}"
        );
    }
    // And two files with the same alleles have nothing that differs.
    write_fasta(&dir.path().join("plain.fasta"), &plain);
    let nearest = run(
        dir.path(),
        &[
            "search",
            "nearest",
            "db.fasta",
            "plain.fasta",
            "nearest.tsv",
            "--no-log",
        ],
    );
    assert!(nearest.status.success(), "{}", printed(&nearest));
    let nearest = table(dir.path().join("nearest.tsv"));
    let names: BTreeSet<String> = plain.iter().map(|(name, _)| name.to_string()).collect();
    for named in ["read", "allele"] {
        let found: BTreeSet<String> = column(&nearest, named).into_iter().collect();
        assert_eq!(found, names, "{named}");
    }
}

#[test]
fn a_database_of_other_genes_gives_its_rows_without_gene_prefix() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0019_0019_0019);
    let (first, second) = (rng.sequence(60), rng.sequence(60));
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("TRBV1-1*01", &first), ("TRBV2-2*01", &second)],
    );
    let mut reads = Vec::new();
    for donor in 1..=3 {
        for allele in [&first, &second] {
            let read = format!("{before}{allele}{after}");
            reads.extend(copies(donor, &format!("D{donor:02}"), &read, 40));
        }
    }
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(found.nrows(), 6);
    assert_eq!(column(&found, "gene_count"), vec!["40"; 6]);
    assert_eq!(column(&found, "case_count"), vec!["80"; 6]);
    // Nothing is said about options that were not given.
    for option in ["--gene-prefix", "--allele-thresholds", "--gene-thresholds"] {
        assert!(!said.contains(option), "{option}: {said}");
    }

    // A prefix that fits no name of the database is refused, and the
    // message names the option.
    let refused = failed(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "none.tsv",
            "-g",
            "V",
            "--no-plot",
            "--gene-prefix",
            "IG",
        ],
    );
    assert!(refused.contains("--gene-prefix IG"), "{refused}");
    assert!(refused.contains("none of the 2 allele names"), "{refused}");
    assert!(refused.contains("TRBV1-1*01"), "{refused}");
    assert!(!dir.path().join("none.tsv.gz").exists());
}

#[test]
fn control_genes_keep_their_rows_and_no_cell_is_infinite_or_not_a_number() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0019_C7A1_0019);
    let (first, second, control) = (rng.sequence(60), rng.sequence(60), rng.sequence(60));
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            ("IGHV1-1*01", &first),
            ("IGHV2-2*01", &second),
            ("CTRL9*01", &control),
        ],
    );
    let mut reads = Vec::new();
    for donor in 1..=12 {
        let name = format!("D{donor:02}");
        for (allele, count) in [(&first, 100), (&second, 100), (&control, 50)] {
            reads.extend(copies(
                donor,
                &name,
                &format!("{before}{allele}{after}"),
                count,
            ));
        }
    }
    // A donor of which only the control gene was read.
    reads.extend(copies(13, "D13", &format!("{before}{control}{after}"), 50));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &["--gene-prefix", "IG"]);
    assert_eq!(found.nrows(), 12 * 3 + 1);
    let donors: BTreeSet<String> = column(&found, "case").into_iter().collect();
    assert!(donors.contains("D13"));
    assert!(
        said.contains("--gene-prefix IG: 1 of 3 alleles have names that start otherwise and are taken for control genes (CTRL9*01)"),
        "{said}"
    );
    let names = ["case", "allele_name", "count", "gene_count", "case_count"];
    let of_donor = |donor: &str| -> Vec<Vec<String>> {
        rows(&found, &names)
            .into_iter()
            .filter(|row| row[0] == donor)
            .collect()
    };
    // The control gene has its own reads; the reads of a donor are those
    // of the other genes.
    assert_eq!(
        of_donor("D01"),
        texts(&[
            &["D01", "CTRL9*01", "50", "50", "200"],
            &["D01", "IGHV1-1*01", "100", "100", "200"],
            &["D01", "IGHV2-2*01", "100", "100", "200"],
        ])
    );
    assert_eq!(
        of_donor("D13"),
        texts(&[&["D13", "CTRL9*01", "50", "50", "0"]])
    );
    for name in found.names() {
        for cell in column(&found, name) {
            assert!(
                !["NaN", "Inf", "-Inf", "inf", "-inf", "nan"].contains(&cell.as_str()),
                "{name}: {cell}"
            );
        }
    }
}

#[test]
fn the_plate_columns_are_those_of_the_rows_that_are_reported() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0003_0003_0003);
    let first = rng.sequence(60);
    let variant = substitute(&first, 30);
    let second = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            ("IGHV1-1*01", &first),
            ("IGHV1-1*02", &variant),
            ("IGHV2-2*01", &second),
        ],
    );
    let mut reads = Vec::new();
    for donor in 1..=12 {
        let name = format!("D{donor:02}");
        let read = |allele: &str| format!("{before}{allele}{after}");
        reads.extend(copies(donor, &name, &read(&first), 100));
        reads.extend(copies(donor, &name, &read(&second), 100));
        match donor {
            1..=6 => reads.extend(copies(donor, &name, &read(&variant), 100)),
            // A trace of the second allele: 12 reads where it usually
            // has 100.
            7 => reads.extend(copies(donor, &name, &read(&variant), 12)),
            _ => {}
        }
    }
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &["--min-allele-median-ratio", "0.2"]);
    assert!(
        said.contains("--min-allele-median-ratio: 30 of 31 rows kept"),
        "{said}"
    );
    let names = ["case", "allele_name", "count", "gene_count", "case_count"];
    let of_donor: Vec<Vec<String>> = rows(&found, &names)
        .into_iter()
        .filter(|row| row[0] == "D07")
        .collect();
    // The row that was taken out is no longer in the reads of the gene
    // and of the donor.
    assert_eq!(
        of_donor,
        texts(&[
            &["D07", "IGHV1-1*01", "100", "100", "200"],
            &["D07", "IGHV2-2*01", "100", "100", "200"],
        ])
    );
    let shares = rows(&found, &["case", "allele_name", "allele_share_of_gene"]);
    for row in shares.iter().filter(|row| row[0] == "D07") {
        assert_eq!(row[2].parse::<f64>().unwrap(), 1.0, "{row:?}");
    }
}

/// When `--read-border` leaves no place to count, the error names it.
/// (The command said that none of the database sequences occurs
/// unchanged in any read, right under the line that counted the places
/// where they do, and sent the user to check species and gene type.)
#[test]
fn a_read_border_that_leaves_nothing_to_count_is_named_as_the_cause() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_B0AD_E006);
    let allele = rng.sequence(60);
    let before = rng.sequence(30);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    let command = [
        "search",
        "exact",
        "reads.tsv",
        "db.fasta",
        "exact.tsv",
        "--read-border",
        "10",
        "--no-plot",
        "--no-log",
    ];
    // The heptamer lies within the last ten bases of every read.
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(1, "D01", &format!("{before}{allele}{HEPTAMER}ACG"), 30),
    );
    let said = failed(dir.path(), &command);
    assert!(
        said.contains(
            "the database sequences occur unchanged at 30 places in the reads, but none of \
             them is counted"
        ),
        "{said}"
    );
    assert!(said.contains("Give a smaller --read-border"), "{said}");
    assert!(!said.contains("occurs unchanged in any read"), "{said}");

    // Reads that hold no allele are another fault, with another remedy.
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(1, "D01", &rng.sequence(120), 30),
    );
    let said = failed(dir.path(), &command);
    assert!(
        said.contains("none of the database sequences occurs unchanged in any read"),
        "{said}"
    );
    assert!(!said.contains("--read-border"), "{said}");
}

#[test]
fn the_read_border_holds_for_the_recombination_signal() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_B0AD_E005);
    let allele = rng.sequence(60);
    let before = rng.sequence(30);
    let far = rng.sequence(40);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    let mut reads = Vec::new();
    // The heptamer far from the end of the read; within its last ten
    // bases; cut by the end; and not there at all.
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{allele}{HEPTAMER}{far}"),
        20,
    ));
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{allele}{HEPTAMER}ACG"),
        30,
    ));
    reads.extend(copies(1, "D01", &format!("{before}{allele}CACA"), 10));
    reads.extend(copies(1, "D01", &format!("{before}{allele}"), 7));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(
        dir.path(),
        &["--read-border", "10", "--flank-variants", "10"],
    );
    assert!(
        said.contains("Border filter rejected 47 of 67 potential matches"),
        "{said}"
    );
    assert_eq!(
        rows(&found, &["allele_name", "count", "full_count", "heptamer"]),
        texts(&[&["IGHV1-1*01", "20", "20", HEPTAMER]])
    );
    // Without a border every read counts.
    let (found, _) = exact(dir.path(), &[]);
    assert_eq!(column(&found, "count"), ["67"]);
}

#[test]
fn the_rows_of_the_exact_search_do_not_depend_on_the_order_of_the_reads() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0006_04DE_4006);
    let allele = rng.sequence(60);
    let before = rng.sequence(30);
    let far = rng.sequence(40);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    // As many reads with one heptamer as with another.
    let one = copies(1, "D01", &format!("{before}{allele}CACAGTG{far}"), 10);
    let other = copies(1, "D01", &format!("{before}{allele}CACAATG{far}"), 10);
    let mut tables = Vec::new();
    for turned in [false, true] {
        let mut reads = Vec::new();
        if turned {
            reads.extend(other.clone());
            reads.extend(one.clone());
        } else {
            reads.extend(one.clone());
            reads.extend(other.clone());
        }
        write_reads(&dir.path().join("reads.tsv"), &reads);
        let (found, _) = exact(dir.path(), &[]);
        tables.push(rows(
            &found,
            &["allele_name", "count", "full_count", "heptamer", "prefix"],
        ));
    }
    assert_eq!(tables[0], tables[1]);
    // Of the two, the one that comes first by its bases is shown.
    assert_eq!(tables[0][0][..4], ["IGHV1-1*01", "20", "10", "CACAATG"]);
}

#[test]
fn a_read_with_one_wrong_base_next_to_the_allele_counts_with_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_0001);
    let allele = rng.sequence(60);
    let second = rng.sequence(60);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &allele), ("IGHV2-1*01", &second)],
    );
    let read = |before: &str, allele: &str, after: &str| format!("{before}{allele}{after}");
    // Seven reads show the first allele. Four agree on what stands next
    // to it; three were read wrongly there, each at another base: two
    // before the allele, one in the heptamer.
    let mut reads = copies(1, "D01", &read(&before, &allele, &after), 4);
    for (before, after) in [
        (substitute(&before, 20), after.clone()),
        (substitute(&before, 27), after.clone()),
        (before.clone(), substitute(&after, 3)),
    ] {
        reads.extend(copies(1, "D01", &read(&before, &allele, &after), 1));
    }
    // The second allele: four reads agree, and two more agree on another
    // base before it. Two reads that agree are no misreading: they are a
    // second surrounding, and neither of the two has five reads.
    reads.extend(copies(1, "D01", &read(&before, &second, &after), 4));
    reads.extend(copies(
        1,
        "D01",
        &read(&substitute(&before, 20), &second, &after),
        2,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(
        rows(
            &found,
            &["allele_name", "count", "full_count", "full_ratio"]
        ),
        texts(&[&["IGHV1-1*01", "7", "7", "1.0"]])
    );
    assert!(
        said.contains("counted with the neighbouring bases they come from: 3 reads"),
        "{said}"
    );
    // The allele that is not reported is said, with what to do about it.
    assert!(
        said.contains("1 time(s) an allele passes --min-count 5 and --min-ratio 0.1 in a donor but is not reported"),
        "{said}"
    );
    assert!(said.contains("IGHV2-1*01 in 1"), "{said}");
    let (found, said) = exact(
        dir.path(),
        &["--min-full-count", "2", "--flank-variants", "5"],
    );
    assert_eq!(
        rows(&found, &["allele_name", "count", "full_count"]),
        texts(&[
            &["IGHV1-1*01", "7", "7"],
            &["IGHV2-1*01", "6", "4"],
            &["IGHV2-1*01", "6", "2"],
        ])
    );
    assert!(!said.contains("is not reported"), "{said}");
}

/// A cycle that failed: a base next to the allele was not read in part
/// of the reads, and an `N` stands there. (These reads were a version
/// of the neighbouring bases of their own, a row with `CACNGTG` for a
/// heptamer, and the true surrounding of the allele had that many reads
/// fewer in `full_count`.)
#[test]
fn reads_with_a_base_next_to_the_allele_that_was_not_read_count_with_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_004E);
    let allele = without_heptamer(&mut rng, 60);
    let (before, after) = (
        without_heptamer(&mut rng, 30),
        without_heptamer(&mut rng, 40),
    );
    let after = format!("{HEPTAMER}{after}");
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    let unread = |text: &str, at: usize| -> String {
        let mut bytes = text.as_bytes().to_vec();
        bytes[at] = b'N';
        String::from_utf8(bytes).unwrap()
    };
    let read = |before: &str, after: &str| format!("{before}{allele}{after}");
    // Twenty reads were read at every base. In twelve the fourth base
    // of the heptamer was not read, in three a base before the allele.
    let mut reads = copies(1, "D01", &read(&before, &after), 20);
    reads.extend(copies(1, "D01", &read(&before, &unread(&after, 3)), 12));
    reads.extend(copies(1, "D01", &read(&unread(&before, 25), &after), 3));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(
        dir.path(),
        &["--flank-variants", "5", "--min-full-count", "1"],
    );
    assert_eq!(
        rows(&found, &["allele_name", "count", "full_count", "heptamer"]),
        texts(&[&["IGHV1-1*01", "35", "35", HEPTAMER]])
    );
    assert!(
        said.contains("that was not read (an N), counted with the neighbouring bases they agree with: 15 reads"),
        "{said}"
    );
    assert!(
        sorted_rows(&found)
            .iter()
            .flatten()
            .all(|cell| !cell.contains('N')),
        "no cell of the table holds an N"
    );

    // The heptamer search has a row per heptamer: none for one that was
    // not read. The base before the allele is no part of its rows.
    let (found, said) = heptamer(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["allele_name", "count", "full_count", "heptamer"]),
        texts(&[&["IGHV1-1*01", "35", "35", HEPTAMER]])
    );
    assert!(
        said.contains("counted with the heptamer they agree with: 12 reads"),
        "{said}"
    );
}

#[test]
fn two_reference_genes_of_one_gene_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00EF_6E4E_0001);
    let first = rng.sequence(60);
    let variant = substitute(&first, 30);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV1-1*02", &variant)],
    );
    let mut reads = copies(1, "D01", &format!("{before}{first}{after}"), 20);
    reads.extend(copies(1, "D01", &format!("{before}{variant}{after}"), 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let refused = failed(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--no-plot",
            "--reference-genes",
            "IGHV1-1*01",
            "IGHV1-1*02",
        ],
    );
    assert!(
        refused.contains("--reference-genes names IGHV1-1*01 and IGHV1-1*02, which both stand for the gene IGHV1-1"),
        "{refused}"
    );
}

#[test]
fn an_allele_with_a_threshold_of_its_own_is_not_held_to_the_ratio_of_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00A1_1E1E_7401);
    let first = rng.sequence(60);
    let variant = substitute(&first, 30);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV1-1*02", &variant)],
    );
    let mut reads = Vec::new();
    for donor in 1..=4 {
        let name = format!("D{donor:02}");
        reads.extend(copies(
            donor,
            &name,
            &format!("{before}{first}{after}"),
            100,
        ));
        // Six reads beside a hundred: below --min-ratio 0.1.
        reads.extend(copies(
            donor,
            &name,
            &format!("{before}{variant}{after}"),
            6,
        ));
    }
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = exact(dir.path(), &[]);
    assert_eq!(found.nrows(), 4);
    assert!(!said.contains("--allele-thresholds"), "{said}");

    std::fs::write(
        dir.path().join("expected.tsv"),
        "name\tratio\nIGHV1-1*02\t0.02\n",
    )
    .unwrap();
    let (found, said) = exact(dir.path(), &["--allele-thresholds", "expected.tsv"]);
    assert_eq!(found.nrows(), 8);
    assert!(
        said.contains("--min-ratio and --min-full-ratio are not applied to 1 allele(s) listed, by name or by gene, in the table of --allele-thresholds: IGHV1-1*02"),
        "{said}"
    );
    // Its own threshold is the one that holds: with a share of 0.06 it
    // passes 0.02 and not 0.1.
    std::fs::write(
        dir.path().join("expected.tsv"),
        "name\tratio\nIGHV1-1*02\t0.1\n",
    )
    .unwrap();
    let (found, _) = exact(dir.path(), &["--allele-thresholds", "expected.tsv"]);
    assert_eq!(found.nrows(), 4);
}

// ---------------------------------------------------------------------
// search heptamer
// ---------------------------------------------------------------------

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

// ---------------------------------------------------------------------
// discover dgenes
// ---------------------------------------------------------------------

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

// ---------------------------------------------------------------------
// search genome
// ---------------------------------------------------------------------

fn write_genome(path: &Path, records: &[(&str, &str)]) {
    let mut text = String::new();
    for (header, bases) in records {
        let _ = writeln!(text, ">{header}");
        for line in bases.as_bytes().chunks(60) {
            let _ = writeln!(text, "{}", std::str::from_utf8(line).unwrap());
        }
    }
    std::fs::write(path, text).unwrap();
}

fn write_candidates(path: &Path, candidates: &[(&str, &str)]) {
    let mut text = String::from("allele_name\tsequence\n");
    for (name, sequence) in candidates {
        let _ = writeln!(text, "{name}\t{sequence}");
    }
    std::fs::write(path, text).unwrap();
}

/// `length` random bases with `planted` written into them at `at`.
fn record_with(rng: &mut Generator, length: usize, at: usize, planted: &str) -> String {
    let mut bases = rng.sequence(length);
    bases.replace_range(at..at + planted.len(), planted);
    bases
}

fn substituted(sequence: &str, positions: &[usize]) -> String {
    positions.iter().fold(sequence.to_string(), |changed, &at| {
        substitute(&changed, at)
    })
}

fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

/// The fewest differences with which `sequence` lies anywhere in
/// `genome`, as written.
fn fewest_differences(sequence: &str, genome: &str) -> usize {
    let sequence = sequence.as_bytes();
    let mut column: Vec<usize> = (0..=sequence.len()).collect();
    let mut fewest = sequence.len();
    for base in genome.bytes() {
        let mut diagonal = column[0];
        column[0] = 0;
        for i in 1..=sequence.len() {
            let above = column[i];
            let pair = diagonal + usize::from(sequence[i - 1] != base);
            column[i] = pair.min(above + 1).min(column[i - 1] + 1);
            diagonal = above;
        }
        fewest = fewest.min(column[sequence.len()]);
    }
    fewest
}

/// The numbers of `=`, `X`, `I` and `D` of a CIGAR.
fn letters_of(cigar: &str) -> [usize; 4] {
    let mut found = [0; 4];
    let mut run = 0;
    for c in cigar.chars() {
        match c.to_digit(10) {
            Some(digit) => run = run * 10 + digit as usize,
            None => {
                found["=XID".find(c).unwrap()] += run;
                run = 0;
            }
        }
    }
    found
}

fn genome(dir: &Path, genome: &str, output: &str, more: &[&str]) -> String {
    let mut arguments = vec![
        "search",
        "genome",
        "candidates.tsv",
        output,
        genome,
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    printed(&run(dir, &arguments))
}

const PLACE: [&str; 5] = [
    "allele_name",
    "genome_chromosome",
    "genome_record",
    "genome_start",
    "genome_distance",
];
const OTHER_PLACE: [&str; 3] = [
    "genome_other_chromosome",
    "genome_other_position",
    "genome_other_distance",
];

#[test]
fn an_alternate_locus_of_ensembl_belongs_to_its_chromosome() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_E45E_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    let near = substituted(&candidate, &[20, 200]);
    let primary = record_with(&mut rng, 9_000, 3_000, &near);
    let other = rng.sequence(9_000);
    let alternate = record_with(&mut rng, 9_000, 3_000, &candidate);
    let scaffold = rng.sequence(5_000);
    write_genome(
        &dir.path().join("ensembl.fa"),
        &[
            ("14 dna:chromosome chromosome:GRCh38:14:1:107043718:1 REF", &primary),
            ("15 dna:chromosome chromosome:GRCh38:15:1:101991189:1 REF", &other),
            (
                "CHR_HSCHR14_3_CTG1 dna:chromosome chromosome:GRCh38:CHR_HSCHR14_3_CTG1:1:107043718:1 HAP",
                &alternate,
            ),
            ("KI270728.1 dna:scaffold scaffold:GRCh38:KI270728.1:1:1872759:1 REF", &scaffold),
        ],
    );
    let said = genome(
        dir.path(),
        "ensembl.fa",
        "found.tsv",
        &["--chromosome", "14"],
    );
    assert!(
        said.contains("4 genome records searched, 2 of them of chromosome 14"),
        "{said}"
    );
    assert!(
        said.contains("1 of them lie on chromosome 14 and are kept"),
        "{said}"
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["new", "14", "CHR_HSCHR14_3_CTG1", "3001", "0"]])
    );
    // No other chromosome holds it: the place on the primary record is
    // of the same chromosome.
    assert_eq!(rows(&found, &OTHER_PLACE), texts(&[&["", "", ""]]));
    assert_eq!(table(dir.path().join("found.tsv.discarded.tsv")).nrows(), 0);
}

#[test]
fn a_chromosome_asked_for_is_that_chromosome_and_no_other() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_D06D_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    // A genome with more chromosomes than the human one: the candidate
    // lies unchanged on chromosome 30, and with three other bases on 26.
    let near = substituted(&candidate, &[20, 100, 200]);
    let on_26 = record_with(&mut rng, 9_000, 3_000, &near);
    let on_30 = record_with(&mut rng, 9_000, 3_000, &candidate);
    let on_8 = rng.sequence(9_000);
    write_genome(
        &dir.path().join("dog.fa"),
        &[("chr26", &on_26), ("chr30", &on_30), ("chr8", &on_8)],
    );
    let said = genome(dir.path(), "dog.fa", "found.tsv", &["--chromosome", "26"]);
    assert!(
        said.contains("3 genome records searched, 1 of them of chromosome 26"),
        "{said}"
    );
    assert!(said.contains("Nearest place by chromosome 30: 1"), "{said}");
    assert!(
        said.contains("0 of them lie on chromosome 26 and are kept"),
        "{said}"
    );
    assert_eq!(table(dir.path().join("found.tsv.gz")).nrows(), 0);
    let discarded = table(dir.path().join("found.tsv.discarded.tsv"));
    assert_eq!(
        rows(&discarded, &PLACE),
        texts(&[&["new", "30", "chr30", "3001", "0"]])
    );
    assert_eq!(
        rows(&discarded, &OTHER_PLACE),
        texts(&[&["26", "chr26:3001", "3"]])
    );
    // Asked for chromosome 30, it is kept.
    genome(
        dir.path(),
        "dog.fa",
        "thirty.tsv",
        &["--chromosome", "chr30"],
    );
    assert_eq!(table(dir.path().join("thirty.tsv.gz")).nrows(), 1);
}

#[test]
fn a_chromosome_the_genome_does_not_have_is_refused_with_those_it_has() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_0041_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    let on_14 = record_with(&mut rng, 9_000, 3_000, &candidate);
    let (on_15, on_2, unplaced) = (
        rng.sequence(9_000),
        rng.sequence(9_000),
        rng.sequence(5_000),
    );
    write_genome(
        &dir.path().join("genome.fa"),
        &[
            ("chr15", &on_15),
            ("chr14", &on_14),
            ("chrUn_KI270728v1", &unplaced),
            ("chr2", &on_2),
        ],
    );
    // 41 for 14.
    let refused = failed(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "found.tsv",
            "genome.fa",
            "--no-plot",
            "--chromosome",
            "41",
        ],
    );
    assert!(
        refused.contains("No record of the genome belongs to chromosome 41"),
        "{refused}"
    );
    assert!(
        refused.contains(
            "It has the chromosomes 2, 14, 15, and 1 record that belongs to no chromosome"
        ),
        "{refused}"
    );
    assert!(refused.contains("Check --chromosome"), "{refused}");
    assert!(!dir.path().join("found.tsv.gz").exists());

    // A pattern that leaves out every record of the chromosome.
    let refused = failed(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "found.tsv",
            "genome.fa",
            "--no-plot",
            "--chromosome",
            "14",
            "--header-pattern",
            "Primary Assembly",
        ],
    );
    assert!(
        refused.contains("--header-pattern leaves out all 1 records of that chromosome"),
        "{refused}"
    );
}

#[test]
fn exactly_the_share_of_differences_that_is_allowed_counts() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0018_0018_0018);
    // Twenty of a hundred bases differ, one in five: every third from
    // the 37th on. No other alignment has fewer differences.
    let changed: Vec<usize> = (0..20).map(|k| 36 + 3 * k).collect();
    let (candidate, record) = loop {
        let candidate = rng.sequence(100);
        let in_genome = substituted(&candidate, &changed);
        let record = record_with(&mut rng, 2_500, 1_000, &in_genome);
        let turned = reverse_complement(&candidate);
        if fewest_differences(&candidate, &record) == 20
            && fewest_differences(&turned, &record) >= 20
        {
            break (candidate, record);
        }
    };
    write_candidates(&dir.path().join("candidates.tsv"), &[("far", &candidate)]);
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    genome(dir.path(), "genome.fa", "found.tsv", &["-i", "0.8"]);
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["far", "1", "chr1", "1001", "20"]])
    );
    assert_eq!(
        letters_of(&column(&found, "genome_cigar")[0]),
        [80, 20, 0, 0]
    );
    // One difference fewer allowed, and the place does not count.
    genome(dir.path(), "genome.fa", "strict.tsv", &["-i", "0.81"]);
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert_eq!(rows(&strict, &PLACE), texts(&[&["far", "", "", "", ""]]));
}

#[test]
fn the_nearest_place_of_a_short_candidate_is_found_by_one_shared_word() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0004_5EED_0004);
    // Sixty bases, as a J gene has. On chromosome 14 every tenth of the
    // first fifty differs; on chromosome 15 the first nine do.
    let candidate = rng.sequence(60);
    let near = substituted(&candidate, &[9, 19, 29, 39, 49]);
    let far = substituted(&candidate, &[0, 1, 2, 3, 4, 5, 6, 7, 8]);
    let on_14 = record_with(&mut rng, 8_000, 3_000, &near);
    let on_15 = record_with(&mut rng, 8_000, 3_000, &far);
    assert_eq!(fewest_differences(&candidate, &on_14), 5);
    assert!(fewest_differences(&candidate, &on_15) > 5);
    write_candidates(&dir.path().join("candidates.tsv"), &[("short", &candidate)]);
    write_genome(
        &dir.path().join("genome.fa"),
        &[("chr14", &on_14), ("chr15", &on_15)],
    );
    genome(
        dir.path(),
        "genome.fa",
        "found.tsv",
        &["--chromosome", "14"],
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["short", "14", "chr14", "3001", "5"]])
    );
    assert_eq!(column(&found, "genome_cigar"), ["9=1X9=1X9=1X9=1X9=1X10="]);
    assert_eq!(column(&found, "genome_other_chromosome"), ["15"]);
}

#[test]
fn a_repeat_behind_a_candidate_does_not_hide_its_place() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00CA_CACA_0001);
    // The candidate ends in twenty CA; the genome goes on with 150 more.
    let candidate = format!("{}{}", rng.sequence(200), "CA".repeat(20));
    let record = format!(
        "{}{candidate}{}{}",
        rng.sequence(3_000),
        "CA".repeat(150),
        rng.sequence(3_000)
    );
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("repeat", &candidate)],
    );
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    genome(dir.path(), "genome.fa", "found.tsv", &[]);
    let found = table(dir.path().join("found.tsv.gz"));
    let names = [
        "genome_record",
        "genome_start",
        "genome_end",
        "genome_strand",
        "genome_distance",
        "genome_cigar",
    ];
    assert_eq!(
        rows(&found, &names),
        texts(&[&["chr1", "3001", "3240", "+", "0", "240="]])
    );
}

#[test]
fn the_alignment_of_a_place_shows_as_many_differences_as_its_distance() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00C1_6A40_0001);
    // Candidates of several lengths, each in the genome with bases
    // changed, missing and added, on either strand.
    let mut candidates: Vec<(String, String)> = Vec::new();
    let mut records: Vec<(String, String)> = Vec::new();
    for number in 0..40 {
        let length = [120, 200, 296, 320][rng.below(4)];
        let candidate = rng.sequence(length);
        let mut in_genome = candidate.clone().into_bytes();
        for _ in 0..length / 12 {
            let at = rng.below(in_genome.len());
            match rng.below(5) {
                0 => in_genome.insert(at, b"ACGT"[rng.below(4)]),
                1 => {
                    in_genome.remove(at);
                }
                _ => in_genome[at] = b"ACGT"[rng.below(4)],
            }
        }
        let mut in_genome = String::from_utf8(in_genome).unwrap();
        if number % 2 == 1 {
            in_genome = reverse_complement(&in_genome);
        }
        records.push((
            format!("chr{}", number + 1),
            record_with(&mut rng, 3_000, 1_000, &in_genome),
        ));
        candidates.push((format!("candidate{number}"), candidate));
    }
    let named: Vec<(&str, &str)> = candidates
        .iter()
        .map(|(name, sequence)| (name.as_str(), sequence.as_str()))
        .collect();
    write_candidates(&dir.path().join("candidates.tsv"), &named);
    let named: Vec<(&str, &str)> = records
        .iter()
        .map(|(name, bases)| (name.as_str(), bases.as_str()))
        .collect();
    write_genome(&dir.path().join("genome.fa"), &named);
    genome(dir.path(), "genome.fa", "found.tsv", &[]);
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(found.nrows(), 40);
    let of = |name: &str| column(&found, name);
    for row in 0..40 {
        let (name, candidate) = &candidates[row];
        assert_eq!(&of("allele_name")[row], name);
        let distance: usize = of("genome_distance")[row].parse().unwrap();
        let on_genome = &of("genome_sequence")[row];
        let [equal, different, only_candidate, only_genome] = letters_of(&of("genome_cigar")[row]);
        assert_eq!(different + only_candidate + only_genome, distance, "{name}");
        assert_eq!(
            equal + different + only_candidate,
            candidate.len(),
            "{name}"
        );
        assert_eq!(equal + different + only_genome, on_genome.len(), "{name}");
        // The distance is the fewest differences there are, and the
        // bases written are those of the genome at the place.
        let whole = &records[row].1;
        let fewest = fewest_differences(candidate, whole)
            .min(fewest_differences(&reverse_complement(candidate), whole));
        assert_eq!(distance, fewest, "{name}");
        let start: usize = of("genome_start")[row].parse().unwrap();
        let end: usize = of("genome_end")[row].parse().unwrap();
        let there = &whole[start - 1..end];
        if of("genome_strand")[row] == "-" {
            assert_eq!(on_genome, &reverse_complement(there), "{name}");
        } else {
            assert_eq!(on_genome, there, "{name}");
        }
        assert_eq!(of("genome_record")[row], format!("chr{}", row + 1));
    }
}

#[test]
fn equally_near_places_are_told_apart_by_the_names_of_the_records() {
    let mut rng = Generator(0x0071_E071_E001);
    let candidate = rng.sequence(296);
    // The candidate lies unchanged on the chromosome and on an alternate
    // locus of it, and on another chromosome too.
    let primary = record_with(&mut rng, 9_000, 3_000, &candidate);
    let alternate = record_with(&mut rng, 9_000, 5_000, &candidate);
    let elsewhere = record_with(&mut rng, 9_000, 1_000, &candidate);
    let records = [
        ("chr14", primary.as_str()),
        ("chr14_KI270846v1_alt", alternate.as_str()),
        ("chr15", elsewhere.as_str()),
    ];
    let mut tables = Vec::new();
    for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        let dir = tempfile::tempdir().unwrap();
        write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
        let ordered: Vec<(&str, &str)> = order.iter().map(|&at| records[at]).collect();
        write_genome(&dir.path().join("genome.fa"), &ordered);
        let said = genome(dir.path(), "genome.fa", "found.tsv", &[]);
        assert!(
            said.contains("1 candidates have an equally near place on another chromosome"),
            "{said}"
        );
        tables.push(sorted_rows(&table(dir.path().join("found.tsv.gz"))));
        let found = table(dir.path().join("found.tsv.gz"));
        assert_eq!(
            rows(&found, &PLACE),
            texts(&[&["new", "14", "chr14", "3001", "0"]])
        );
        assert_eq!(
            rows(&found, &OTHER_PLACE),
            texts(&[&["15", "chr15:1001", "0"]])
        );
    }
    assert_eq!(tables[0], tables[1]);
    assert_eq!(tables[0], tables[2]);
}

#[test]
fn a_letter_of_a_candidate_that_was_not_read_is_no_difference_in_the_genome() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_6E40_0005);
    let mut candidate = rng.sequence(150).into_bytes();
    candidate[70] = b'N';
    let candidate = String::from_utf8(candidate).unwrap();
    // The genome holds the same letters, the N too: the N says nothing.
    let record = record_with(&mut rng, 5_000, 2_000, &candidate);
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("unread", &candidate)],
    );
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    let said = genome(dir.path(), "genome.fa", "found.tsv", &[]);
    assert!(
        said.contains("1 of 1 candidates hold a letter other than A, C, G and T"),
        "{said}"
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &["genome_start", "genome_distance", "genome_cigar"]),
        texts(&[&["2001", "0", "70=1M79="]])
    );
}
