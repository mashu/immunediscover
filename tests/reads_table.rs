//! The reads table from the command line, as the searches and discovery
//! read it: a read whose name stands twice, reads of two donors under the
//! same names, and a table cut off between two of its blocks.

mod common;

use std::fmt::Write as _;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// Run a command that has to fail, without a log and without charts.
fn refused(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    failed(dir, &all)
}

/// A table of reads that was cut off between two of its blocks is still
/// gzip, and is refused: it lacks the block that ends every such file.
#[test]
fn a_table_cut_off_between_two_blocks_is_refused() {
    let (dir, _) = common::demultiplexed();
    let at = dir.path();
    // Where the blocks start, from the index beside the table.
    let index = std::fs::read(at.join("demux.tsv.gz.gzi")).unwrap();
    let number = |from: usize| u64::from_le_bytes(index[from..from + 8].try_into().unwrap());
    let blocks = number(0) as usize;
    assert!(blocks >= 3, "the table has {blocks} blocks");
    let start_of_third = number(8 + 16) as usize;
    let whole = std::fs::read(at.join("demux.tsv.gz")).unwrap();
    std::fs::write(at.join("cut.tsv.gz"), &whole[..start_of_third]).unwrap();
    let said = refused(
        at,
        &[
            "search",
            "exact",
            "cut.tsv.gz",
            "db.fasta",
            "cut-exact.tsv",
            "-g",
            "V",
        ],
    );
    assert!(
        said.contains("cut.tsv.gz") && said.contains("the file is not complete blocked gzip"),
        "{said}"
    );
    assert!(!at.join("cut-exact.tsv.gz").exists());
}

fn write_fasta(path: &Path, records: &[(&str, &str)]) {
    let text: String = records
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(path, text).unwrap();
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
