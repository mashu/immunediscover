//! `search exact` and `search heptamer` with input that is wrong or
//! strange, and the recombination signal of loci other than the heavy
//! chain. Each test names the fault it holds the program to (SE-1 to
//! SE-7); it fails on the program as it was, and passes now.
//!
//! The reads and databases are made up here: alleles from fixed seeds,
//! the bases around them written out, so that every expected value can be
//! worked out by hand.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use immunediscover::frame::Frame;

mod common;
use common::*;

/// A table of reads from (well, donor, read); the reads are named in
/// their order.
fn write_reads_without_errors(path: &Path, reads: &[(usize, &str, String)]) {
    let mut text = String::from("well\tdonor\tname\tgenomic_sequence\n");
    for (number, (well, donor, read)) in reads.iter().enumerate() {
        let _ = writeln!(text, "{well}\t{donor}\tread{number}\t{read}");
    }
    std::fs::write(path, text).unwrap();
}

/// `count` reads of `read` in well 1 of donor D1.
fn copies_in_d1(read: &str, count: usize) -> Vec<(usize, &'static str, String)> {
    (0..count).map(|_| (1, "D1", read.to_string())).collect()
}

/// Run the program and return its exit code and what it printed.
fn outcome(dir: &Path, arguments: &[&str]) -> (Option<i32>, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts");
    (output.status.code(), printed(&output))
}

/// Run a command that has to stop with an error about its input (exit
/// 1, not a panic), and return what it printed.
fn wrong_input(dir: &Path, arguments: &[&str]) -> String {
    let (code, said) = outcome(dir, arguments);
    assert_eq!(
        code,
        Some(1),
        "immunediscover {} should stop with exit 1:\n{said}",
        arguments.join(" ")
    );
    assert!(!said.contains("panicked"), "{said}");
    said
}

fn exact_arguments<'a>(reads: &'a str, db: &'a str, more: &[&'a str]) -> Vec<&'a str> {
    let mut arguments = vec![
        "search",
        "exact",
        reads,
        db,
        "exact.tsv",
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    arguments
}

/// `search exact` of `reads.tsv` and `db.fasta` into `exact.tsv` with only
/// the options given (the gene too), unlike the common `exact`, which
/// searches the V genes.
fn exact_with_options(dir: &Path, more: &[&str]) -> (Frame, String) {
    let output = run(dir, &exact_arguments("reads.tsv", "db.fasta", more));
    (table(dir.join("exact.tsv.gz")), printed(&output))
}

fn heptamer_arguments(db: &str) -> Vec<&str> {
    vec![
        "search",
        "heptamer",
        "reads.tsv",
        db,
        "hits.tsv",
        "summary.tsv",
        "--no-plot",
        "--again",
    ]
}

fn assert_near(row: &BTreeMap<String, String>, name: &str, expected: f64) {
    let found = number(row, name);
    assert!(
        (found - expected).abs() < 1e-9,
        "{name}: {found} where {expected} is right, in {row:?}"
    );
}

// ---------------------------------------------------------------------
// SE-1: nothing counted, with --rss-side-bases
// ---------------------------------------------------------------------

/// With `--rss-side-bases` a run in which no read is counted panicked
/// (exit 101); with `--rss` it stopped with a sentence. Both modes now
/// say the same, for both reasons: no allele in any read, and every
/// place of an allele within the read border.
#[test]
fn se1_a_run_that_counts_nothing_says_why_whatever_is_reported_beside_the_allele() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E01_0000_0001);
    let allele = rng.sequence(60);
    let other = rng.sequence(60);
    let before = rng.sequence(20);
    let after = format!("{HEPTAMER}{}", rng.sequence(30));
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-2*01", &allele)]);
    write_fasta(&dir.path().join("other.fasta"), &[("IGHV3-9*01", &other)]);
    write_reads_without_errors(
        &dir.path().join("reads.tsv"),
        &copies_in_d1(&format!("{before}{allele}{after}"), 12),
    );
    // Reads that end with the allele: the signal side lies in the border.
    write_reads_without_errors(
        &dir.path().join("ending.tsv"),
        &copies_in_d1(&format!("{before}{allele}"), 12),
    );
    for mode in [&[][..], &["--rss-side-bases", "10"][..]] {
        let said = wrong_input(
            dir.path(),
            &exact_arguments("reads.tsv", "other.fasta", mode),
        );
        assert!(
            said.contains("none of the database sequences occurs unchanged in any read"),
            "{said}"
        );
        let mut border = vec!["--read-border", "5"];
        border.extend(mode);
        let said = wrong_input(
            dir.path(),
            &exact_arguments("ending.tsv", "db.fasta", &border),
        );
        assert!(
            said.contains(
                "the database sequences occur unchanged at 12 places in the reads, but none of them is counted"
            ),
            "{said}"
        );
        assert!(
            said.contains("reach into the 5 bases at the end of the read that are kept clear"),
            "{said}"
        );
        assert!(!dir.path().join("exact.tsv.gz").exists());
    }
}

// ---------------------------------------------------------------------
// SE-2: letters that are no base
// ---------------------------------------------------------------------

/// Reads that hold a letter which is neither a base nor an N, beside
/// the allele, at the start, at the end and alone, between reads in
/// which the allele stands at the very start and is the whole read.
/// The letters take two, three and four bytes in the file.
fn hostile_reads(rng: &mut Generator) -> (String, Vec<(usize, &'static str, String)>) {
    let allele = rng.sequence(60);
    let before = rng.sequence(20);
    let behind = rng.sequence(30);
    let mut reads = copies_in_d1(&format!("{before}{allele}{HEPTAMER}{behind}"), 12);
    for read in [
        // The seventh base of the heptamer: letter 20 + 60 + 7 = 87.
        format!("{before}{allele}CACAGTé{behind}"),
        format!("é{allele}{HEPTAMER}{behind}"),
        format!("{before}{allele}{HEPTAMER}{behind}€"),
        "𝔸".to_string(),
        // Only bases: the allele at the very start, and the whole read.
        format!("{allele}{HEPTAMER}"),
        allele.clone(),
    ] {
        reads.push((1, "D1", read));
    }
    (allele, reads)
}

const LEFT_OUT: &str = "4 of 18 reads hold a letter that is neither a base (A, C, G, T) nor an N, and are left out: such a read cannot be compared with an allele. The first of them holds 'é' as letter 87 of its sequence";

/// A letter of more than one byte beside an allele stopped `search
/// exact` with a panic. A read with such a letter is left out and the
/// reads left out are said once; the two reads of bases with the allele
/// at an end are counted.
#[test]
fn se2_search_exact_leaves_out_the_reads_with_a_letter_that_is_no_base() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E02_0000_0001);
    let (allele, reads) = hostile_reads(&mut rng);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-2*01", &allele)]);
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = exact_with_options(dir.path(), &[]);
    assert!(said.contains(LEFT_OUT), "{said}");
    let rows = rows_of(&found);
    assert_eq!(rows.len(), 1, "{rows:?}");
    // 12 reads with the heptamer, one that ends with it, one that is the
    // allele alone; the 12 agree on the heptamer.
    assert_eq!(rows[0]["count"], "14");
    assert_eq!(rows[0]["full_count"], "12");
    assert_eq!(rows[0]["heptamer"], HEPTAMER);
}

/// The same reads in `search heptamer`, by the same rule and with the
/// same words.
#[test]
fn se2_search_heptamer_leaves_out_the_reads_with_a_letter_that_is_no_base() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E02_0000_0001);
    let (allele, reads) = hostile_reads(&mut rng);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-2*01", &allele)]);
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);
    let output = run(dir.path(), &heptamer_arguments("db.fasta"));
    let said = printed(&output);
    assert!(said.contains(LEFT_OUT), "{said}");
    // A row per sequence and heptamer. The 12 reads and the one in which
    // the heptamer ends the read show the heptamer; the read that is the
    // allele alone counts for it without one (rule 3 of the guide).
    let rows = rows_of(&table(dir.path().join("summary.tsv")));
    assert_eq!(rows.len(), 2, "{rows:?}");
    for (heptamer, full_count) in [(HEPTAMER, "13"), ("", "1")] {
        let row = row_with(&rows, &[("heptamer", heptamer)]);
        assert_eq!(row["allele_name"], "IGHV1-2*01");
        assert_eq!(row["sequence"], allele);
        assert_eq!(row["count"], "14");
        assert_eq!(row["full_count"], full_count);
    }
}

/// A database entry with such a letter is refused with its name and
/// line, by both commands.
#[test]
fn se2_a_database_entry_with_a_letter_that_is_no_base_is_refused_with_its_name() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E02_0000_0002);
    let first = rng.sequence(60);
    let second = format!("{}é{}", rng.sequence(9), rng.sequence(50));
    std::fs::write(
        dir.path().join("db.fasta"),
        format!(">IGHV1-2*01\n{first}\n>IGHV3-9*01\n{second}\n"),
    )
    .unwrap();
    write_reads_without_errors(
        &dir.path().join("reads.tsv"),
        &copies_in_d1(&format!("{first}{HEPTAMER}"), 12),
    );
    let expected = "db.fasta: line 3: the sequence of the allele 'IGHV3-9*01' holds 'é' (its letter 10), which is no base";
    let said = wrong_input(dir.path(), &exact_arguments("reads.tsv", "db.fasta", &[]));
    assert!(said.contains(expected), "{said}");
    let said = wrong_input(dir.path(), &heptamer_arguments("db.fasta"));
    assert!(said.contains(expected), "{said}");
}

// ---------------------------------------------------------------------
// SE-3: --reference-genes
// ---------------------------------------------------------------------

/// Donor D1 in wells 1 and 2, donor D2 in well 3; CTRL9 is the gene the
/// others are compared with.
fn reference_plate(dir: &Path) {
    let mut rng = Generator(0x5E03_0000_0001);
    let names = ["IGHV1-2*01", "IGHV1-2*02", "IGHV3-9*01", "CTRL9*01"];
    let sequences: Vec<String> = names.iter().map(|_| rng.sequence(60)).collect();
    let records: Vec<(&str, &str)> = names
        .iter()
        .zip(&sequences)
        .map(|(name, sequence)| (*name, sequence.as_str()))
        .collect();
    write_fasta(&dir.join("db.fasta"), &records);
    let before = rng.sequence(20);
    let behind = rng.sequence(30);
    let plate: [(usize, &str, [usize; 4]); 3] = [
        (1, "D1", [40, 20, 30, 50]),
        (2, "D1", [20, 10, 16, 25]),
        (3, "D2", [30, 0, 24, 20]),
    ];
    let mut reads = Vec::new();
    for (well, donor, counts) in plate {
        for (sequence, count) in sequences.iter().zip(counts) {
            for _ in 0..count {
                reads.push((well, donor, format!("{before}{sequence}{HEPTAMER}{behind}")));
            }
        }
    }
    write_reads_without_errors(&dir.join("reads.tsv"), &reads);
}

/// A reference no allele of the database belongs to was taken, and the
/// whole run made with empty columns. It is refused before the reads
/// are read, with the genes the database holds.
#[test]
fn se3_a_reference_the_database_does_not_hold_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let said = wrong_input(
        dir.path(),
        &exact_arguments("reads.tsv", "db.fasta", &["--reference-genes", "NOPE7"]),
    );
    assert!(
        said.contains(
            "--reference-genes NOPE7: the database holds no gene of this name. A gene is named as the names of its alleles have it before the '*'"
        ),
        "{said}"
    );
    assert!(
        said.contains("The genes of the database are: IGHV1-2, IGHV3-9, CTRL9"),
        "{said}"
    );
    assert!(!said.contains("Reading reads.tsv"), "{said}");
    assert!(!dir.path().join("exact.tsv.gz").exists());
    // A gene named twice, once as an allele of it: settings that cannot
    // stand together, a wrong command line whatever the files hold.
    let (code, said) = outcome(
        dir.path(),
        &exact_arguments(
            "reads.tsv",
            "db.fasta",
            &["--reference-genes", "CTRL9", "CTRL9*01"],
        ),
    );
    assert_eq!(code, Some(2), "{said}");
    assert!(
        said.contains(
            "--reference-genes names CTRL9 and CTRL9*01, which both stand for the gene CTRL9"
        ),
        "{said}"
    );
}

/// `ref_gene_count` was `gene_count` once more. The columns compare the
/// row with the reads of the reference in the same well, as the guide
/// says, worked out here from the reads of the plate:
/// `count_CTRL9_ratio` = count / reads of CTRL9 in the well,
/// `gene_count_CTRL9_ratio` = reads of the gene / reads of CTRL9.
#[test]
fn se3_the_counts_relative_to_a_reference_are_those_of_the_reference_in_the_well() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let (found, _) = exact_with_options(dir.path(), &["--reference-genes", "CTRL9"]);
    assert!(found
        .names()
        .iter()
        .all(|name| !name.contains("ref_gene_count")));
    let rows = rows_of(&found);
    let expected: [(&str, &str, f64, f64); 11] = [
        // Well 1: CTRL9 50 reads; IGHV1-2 40 + 20.
        ("1", "IGHV1-2*01", 40.0 / 50.0, 60.0 / 50.0),
        ("1", "IGHV1-2*02", 20.0 / 50.0, 60.0 / 50.0),
        ("1", "IGHV3-9*01", 30.0 / 50.0, 30.0 / 50.0),
        ("1", "CTRL9*01", 1.0, 1.0),
        // Well 2: CTRL9 25 reads; IGHV1-2 20 + 10.
        ("2", "IGHV1-2*01", 20.0 / 25.0, 30.0 / 25.0),
        ("2", "IGHV1-2*02", 10.0 / 25.0, 30.0 / 25.0),
        ("2", "IGHV3-9*01", 16.0 / 25.0, 16.0 / 25.0),
        ("2", "CTRL9*01", 1.0, 1.0),
        // Well 3: CTRL9 20 reads.
        ("3", "IGHV1-2*01", 30.0 / 20.0, 30.0 / 20.0),
        ("3", "IGHV3-9*01", 24.0 / 20.0, 24.0 / 20.0),
        ("3", "CTRL9*01", 1.0, 1.0),
    ];
    assert_eq!(rows.len(), expected.len(), "{rows:?}");
    for (well, allele, count_ratio, gene_count_ratio) in expected {
        let row = row_with(&rows, &[("well", well), ("allele_name", allele)]);
        assert_near(row, "count_CTRL9_ratio", count_ratio);
        assert_near(row, "gene_count_CTRL9_ratio", gene_count_ratio);
    }
}

/// With the option the rows of a donor in two wells stood in another
/// order. They stand by donor, allele and well, with and without it.
#[test]
fn se3_a_reference_changes_neither_the_rows_nor_their_order() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let order = |frame: &Frame| -> Vec<String> {
        rows_of(frame)
            .iter()
            .map(|row| format!("{} {} {}", row["donor"], row["allele_name"], row["well"]))
            .collect()
    };
    let (plain, _) = exact_with_options(dir.path(), &[]);
    let (with, _) = exact_with_options(dir.path(), &["--reference-genes", "CTRL9"]);
    let expected = [
        "D1 CTRL9*01 1",
        "D1 CTRL9*01 2",
        "D1 IGHV1-2*01 1",
        "D1 IGHV1-2*01 2",
        "D1 IGHV1-2*02 1",
        "D1 IGHV1-2*02 2",
        "D1 IGHV3-9*01 1",
        "D1 IGHV3-9*01 2",
        "D2 CTRL9*01 3",
        "D2 IGHV1-2*01 3",
        "D2 IGHV3-9*01 3",
    ];
    assert_eq!(order(&plain), expected);
    assert_eq!(order(&with), expected);
    // Every other column is the same.
    for name in plain.names() {
        assert_eq!(column(&plain, name), column(&with, name), "{name}");
    }
}

// ---------------------------------------------------------------------
// SE-4: the tables of --allele-thresholds and --gene-thresholds
// ---------------------------------------------------------------------

/// A name twice in the table: the last line won, so the order of the
/// lines decided the result. It is refused with both lines, in either
/// order.
#[test]
fn se4_a_name_that_stands_twice_in_a_table_of_limits_is_refused_with_its_lines() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    for (file, lines) in [
        (
            "high_first.tsv",
            "name\tratio\nIGHV1-2*02\t0.6\nIGHV1-2*02\t0.2\n",
        ),
        (
            "low_first.tsv",
            "name\tratio\nIGHV1-2*02\t0.2\nIGHV1-2*02\t0.6\n",
        ),
    ] {
        std::fs::write(dir.path().join(file), lines).unwrap();
        let said = wrong_input(
            dir.path(),
            &exact_arguments("reads.tsv", "db.fasta", &["--allele-thresholds", file]),
        );
        assert!(
            said.contains(&format!(
                "{file}: line 3 of the table of --allele-thresholds: IGHV1-2*02 stands a second time; line 2 gives it a threshold already"
            )),
            "{said}"
        );
        assert!(!dir.path().join("exact.tsv.gz").exists());
    }
}

/// A limit no share can reach (1.5), one below 0, `nan`, an empty cell
/// and a name the database does not have were taken; they are refused
/// with the line, and a share is refused in a table for the reason it
/// is refused on the command line.
#[test]
fn se4_a_limit_that_is_no_share_or_a_name_the_database_lacks_is_refused_with_its_line() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let (code, said) = outcome(
        dir.path(),
        &exact_arguments("reads.tsv", "db.fasta", &["--min-ratio", "1.5"]),
    );
    assert_eq!(code, Some(2), "{said}");
    let on_the_command_line = said
        .split("'--min-ratio <SHARE>': ")
        .nth(1)
        .and_then(|rest| rest.lines().next())
        .unwrap_or_else(|| panic!("{said}"))
        .to_string();
    for (option, lines, expected) in [
        (
            "--allele-thresholds",
            "name\tratio\nIGHV3-9\t1.5\n",
            format!("line 2 of the table of --allele-thresholds: the threshold '1.5' of IGHV3-9 in the column ratio: {on_the_command_line}"),
        ),
        (
            "--allele-thresholds",
            "name\tratio\nIGHV1-2*01\t0.1\nIGHV3-9\tnan\n",
            "line 3 of the table of --allele-thresholds: the threshold 'nan' of IGHV3-9 in the column ratio: this is not a number".to_string(),
        ),
        (
            "--gene-thresholds",
            "name\tratio\nIGHV3-9\t-0.1\n",
            "line 2 of the table of --gene-thresholds: the threshold '-0.1' of IGHV3-9 in the column ratio".to_string(),
        ),
        (
            "--gene-thresholds",
            "name\tratio\nIGHV3-9\t\n",
            "line 2 of the table of --gene-thresholds:".to_string(),
        ),
        (
            "--allele-thresholds",
            "name\tratio\nIGHV1-2*01\t0.1\nIGHV9-9*01\t0.1\n",
            "line 3 of the table of --allele-thresholds:".to_string(),
        ),
    ] {
        std::fs::write(dir.path().join("limits.tsv"), lines).unwrap();
        let said = wrong_input(
            dir.path(),
            &exact_arguments("reads.tsv", "db.fasta", &[option, "limits.tsv"]),
        );
        assert!(said.contains(&format!("limits.tsv: {expected}")), "{said}");
        assert!(!said.contains("Reading reads.tsv"), "{said}");
    }
}

/// A table that is right does what the guide says: IGHV1-2*02 has
/// 20 of the 60 reads of its gene in well 1, 10 of 30 in well 2: a share
/// of 1/3. A limit of 0.2 keeps it, one of 0.6 takes it out, and the
/// name of the gene stands for all its alleles.
#[test]
fn se4_a_table_of_limits_holds_the_alleles_it_names_to_them() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let alleles = |frame: &Frame| -> Vec<String> {
        let mut found = column(frame, "allele_name");
        found.dedup();
        found
    };
    for (lines, kept) in [
        ("name\tratio\nIGHV1-2*02\t0.2\n", true),
        ("name\tratio\nIGHV1-2*02\t0.6\n", false),
        ("name\tratio\nIGHV1-2\t0.6\n", false),
    ] {
        std::fs::write(dir.path().join("limits.tsv"), lines).unwrap();
        let (found, _) = exact_with_options(dir.path(), &["--allele-thresholds", "limits.tsv"]);
        assert_eq!(
            alleles(&found).contains(&"IGHV1-2*02".to_string()),
            kept,
            "{lines}: {:?}",
            alleles(&found)
        );
        // IGHV1-2*01 has 2/3 of the reads of its gene.
        assert!(alleles(&found).contains(&"IGHV1-2*01".to_string()));
    }
}

// ---------------------------------------------------------------------
// SE-5: the spacer of the recombination signal
// ---------------------------------------------------------------------

/// Bases before the signal of a J or D gene and behind the signal of a
/// V or D gene. Nine bases of either agree with the usual nonamer
/// (`GGTTTTTGT` before a gene, `ACAAAAACC` after it) in no place,
/// wherever they are taken.
const UP: &str = "CACACACACACACACACACACACACACACA";
const DOWN: &str = "TGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTG";

fn repeat(base: char, times: usize) -> String {
    std::iter::repeat_n(base, times).collect()
}

/// The evidence the command wrote for one gene and side: the reads,
/// and the agreement behind 12 and 23 bases.
fn evidence(
    rows: &[BTreeMap<String, String>],
    gene: &str,
    side: &str,
) -> (String, f64, f64, String) {
    let row = row_with(rows, &[("gene", gene), ("side", side)]);
    assert_eq!(row["reads"], "12", "{row:?}");
    assert_eq!(row["reads_12"], "12", "{row:?}");
    assert_eq!(row["reads_23"], "12", "{row:?}");
    (
        row["reads"].clone(),
        number(row, "agreement_12"),
        number(row, "agreement_23"),
        row["spacer_bases"].clone(),
    )
}

/// Every V and J signal was cut as if its spacer had 23 bases. A V gene
/// of the kappa locus (12 bases) and one of the heavy chain (23) are in
/// one run, beside a gene whose reads show no nonamer at either place.
#[test]
fn se5_the_spacer_after_a_v_gene_is_the_one_the_reads_show() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E05_0000_0001);
    let kappa = rng.sequence(60);
    let heavy = rng.sequence(60);
    let unknown = rng.sequence(60);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            ("IGKV1-5*01", &kappa),
            ("IGHV1-2*01", &heavy),
            ("IGHV3-9*01", &unknown),
        ],
    );
    let mut reads = copies_in_d1(
        &format!("{UP}{kappa}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('T', 12)),
        12,
    );
    reads.extend(copies_in_d1(
        &format!("{UP}{heavy}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('G', 23)),
        12,
    ));
    reads.extend(copies_in_d1(&format!("{UP}{unknown}{HEPTAMER}{DOWN}"), 12));
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact_with_options(dir.path(), &["--rss", "nonamer,spacer,heptamer"]);
    let rows = rows_of(&found);
    for (allele, spacer, nonamer) in [
        ("IGKV1-5*01", repeat('T', 12), "ACAAAAACC"),
        ("IGHV1-2*01", repeat('G', 23), "ACAAAAACC"),
        ("IGHV3-9*01", String::new(), ""),
    ] {
        let row = row_with(&rows, &[("allele_name", allele)]);
        assert_eq!(row["heptamer"], HEPTAMER, "{row:?}");
        assert_eq!(row["spacer"], spacer, "{row:?}");
        assert_eq!(row["nonamer"], nonamer, "{row:?}");
    }
    assert!(said.contains("IGHV3-9"), "{said}");

    // The evidence: behind 12 bases the kappa gene shows its nonamer in
    // all nine bases, behind 23 it shows DOWN from its third base on,
    // which agrees in none; the heavy chain gene shows nine G behind 12.
    let spacers = rows_of(&table(dir.path().join("exact.tsv.spacer.tsv")));
    assert_eq!(spacers.len(), 3, "{spacers:?}");
    assert_eq!(
        evidence(&spacers, "IGKV1-5", "after"),
        ("12".to_string(), 9.0, 0.0, "12".to_string())
    );
    assert_eq!(
        evidence(&spacers, "IGHV1-2", "after"),
        ("12".to_string(), 0.0, 9.0, "23".to_string())
    );
    assert_eq!(
        evidence(&spacers, "IGHV3-9", "after"),
        ("12".to_string(), 0.0, 0.0, String::new())
    );

    // --spacer-bases cuts every gene by the length given, and the reads
    // are not asked.
    std::fs::remove_file(dir.path().join("exact.tsv.spacer.tsv")).unwrap();
    let (found, _) = exact_with_options(
        dir.path(),
        &["--rss", "heptamer,spacer,nonamer", "--spacer-bases", "12"],
    );
    let rows = rows_of(&found);
    for (allele, spacer, nonamer) in [
        ("IGKV1-5*01", repeat('T', 12), "ACAAAAACC".to_string()),
        ("IGHV1-2*01", repeat('G', 12), repeat('G', 9)),
        (
            "IGHV3-9*01",
            DOWN[..12].to_string(),
            DOWN[12..21].to_string(),
        ),
    ] {
        let row = row_with(&rows, &[("allele_name", allele)]);
        assert_eq!(row["spacer"], spacer, "{row:?}");
        assert_eq!(row["nonamer"], nonamer, "{row:?}");
    }
    assert!(!dir.path().join("exact.tsv.spacer.tsv").exists());
}

/// Before a J gene: 12 bases in the lambda locus, 23 in the heavy
/// chain.
#[test]
fn se5_the_spacer_before_a_j_gene_is_the_one_the_reads_show() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E05_0000_0002);
    let lambda = rng.sequence(40);
    let heavy = rng.sequence(50);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGLJ2*01", &lambda), ("IGHJ4*01", &heavy)],
    );
    let mut reads = copies_in_d1(
        &format!("{UP}GGTTTTTGT{}CACTGTG{lambda}{DOWN}", repeat('C', 12)),
        12,
    );
    reads.extend(copies_in_d1(
        &format!("{UP}GGTTTTTGT{}CACTGTG{heavy}{DOWN}", repeat('C', 23)),
        12,
    ));
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);
    let (found, _) =
        exact_with_options(dir.path(), &["-g", "J", "--rss", "heptamer,spacer,nonamer"]);
    let rows = rows_of(&found);
    for (allele, spacer) in [("IGLJ2*01", repeat('C', 12)), ("IGHJ4*01", repeat('C', 23))] {
        let row = row_with(&rows, &[("allele_name", allele)]);
        assert_eq!(row["heptamer"], "CACTGTG", "{row:?}");
        assert_eq!(row["spacer"], spacer, "{row:?}");
        assert_eq!(row["nonamer"], "GGTTTTTGT", "{row:?}");
    }
    // Behind 23 bases the lambda gene shows UP from its 20th base: the
    // nine bases ACACACACA, which agree in none.
    let spacers = rows_of(&table(dir.path().join("exact.tsv.spacer.tsv")));
    assert_eq!(
        evidence(&spacers, "IGLJ2", "before"),
        ("12".to_string(), 9.0, 0.0, "12".to_string())
    );
    assert_eq!(
        evidence(&spacers, "IGHJ4", "before"),
        ("12".to_string(), 0.0, 9.0, "23".to_string())
    );
}

/// A D gene of the T cell receptor beta locus has 12 bases before it
/// and 23 after it; one of the heavy chain 12 on both sides.
#[test]
fn se5_the_spacers_beside_a_d_gene_are_the_ones_the_reads_show() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E05_0000_0003);
    let trb = rng.sequence(24);
    let heavy = rng.sequence(24);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("TRBD1*01", &trb), ("IGHD3-10*01", &heavy)],
    );
    let before = format!("{UP}GGTTTTTGT{}CACTGTG", repeat('C', 12));
    let mut reads = copies_in_d1(
        &format!("{before}{trb}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('G', 23)),
        12,
    );
    reads.extend(copies_in_d1(
        &format!(
            "{before}{heavy}{HEPTAMER}{}ACAAAAACC{DOWN}",
            repeat('T', 12)
        ),
        12,
    ));
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);
    let (found, _) = exact_with_options(dir.path(), &["-g", "D"]);
    let rows = rows_of(&found);
    for (allele, post_spacer) in [
        ("TRBD1*01", repeat('G', 23)),
        ("IGHD3-10*01", repeat('T', 12)),
    ] {
        let row = row_with(&rows, &[("allele_name", allele)]);
        assert_eq!(row["pre_nonamer"], "GGTTTTTGT", "{row:?}");
        assert_eq!(row["pre_spacer"], repeat('C', 12), "{row:?}");
        assert_eq!(row["pre_heptamer"], "CACTGTG", "{row:?}");
        assert_eq!(row["post_heptamer"], HEPTAMER, "{row:?}");
        assert_eq!(row["post_spacer"], post_spacer, "{row:?}");
        assert_eq!(row["post_nonamer"], "ACAAAAACC", "{row:?}");
    }
    let spacers = rows_of(&table(dir.path().join("exact.tsv.spacer.tsv")));
    assert_eq!(spacers.len(), 4, "{spacers:?}");
    for gene in ["TRBD1", "IGHD3-10"] {
        assert_eq!(
            evidence(&spacers, gene, "before"),
            ("12".to_string(), 9.0, 0.0, "12".to_string())
        );
    }
    assert_eq!(
        evidence(&spacers, "TRBD1", "after"),
        ("12".to_string(), 0.0, 9.0, "23".to_string())
    );
    assert_eq!(
        evidence(&spacers, "IGHD3-10", "after"),
        ("12".to_string(), 9.0, 0.0, "12".to_string())
    );
}

/// `--spacer-bases` where nothing is cut by it, or with two lengths for
/// a gene with one signal, is refused.
#[test]
fn se5_a_spacer_length_that_cuts_nothing_or_does_not_fit_the_gene_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E05_0000_0004);
    let allele = rng.sequence(60);
    write_fasta(&dir.path().join("db.fasta"), &[("IGKV1-5*01", &allele)]);
    write_reads_without_errors(
        &dir.path().join("reads.tsv"),
        &copies_in_d1(&format!("{UP}{allele}{HEPTAMER}{DOWN}"), 12),
    );
    let said = wrong_input(
        dir.path(),
        &exact_arguments("reads.tsv", "db.fasta", &["--spacer-bases", "12"]),
    );
    assert!(
        said.contains("--spacer-bases gives the length of the spacer")
            && said.contains("neither of them is reported"),
        "{said}"
    );
    let said = wrong_input(
        dir.path(),
        &exact_arguments(
            "reads.tsv",
            "db.fasta",
            &["--rss", "heptamer,spacer", "--spacer-bases", "12,23"],
        ),
    );
    assert!(said.contains("a V gene has one signal"), "{said}");
    let (code, said) = outcome(
        dir.path(),
        &exact_arguments(
            "reads.tsv",
            "db.fasta",
            &["--rss", "spacer", "--spacer-bases", "13"],
        ),
    );
    assert_eq!(code, Some(2), "{said}");
    assert!(said.contains("a spacer has 12 or 23 bases"), "{said}");
}

// ---------------------------------------------------------------------
// SE-6: a name line that begins with a blank
// ---------------------------------------------------------------------

/// " >IGHV1-2*02" was read as bases of the allele above it: two alleles
/// were lost and a warning named another fault. The file is refused
/// with the line, by both commands.
#[test]
fn se6_a_name_line_that_begins_with_a_blank_is_refused_with_its_line() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E06_0000_0001);
    let alleles: Vec<String> = (0..3).map(|_| rng.sequence(60)).collect();
    std::fs::write(
        dir.path().join("db.fasta"),
        format!(
            ">IGHV1-2*01\n{}\n >IGHV1-2*02\n{}\n>IGHV3-9*01\n{}\n",
            alleles[0], alleles[1], alleles[2]
        ),
    )
    .unwrap();
    let reads: Vec<(usize, &str, String)> = alleles
        .iter()
        .flat_map(|allele| copies_in_d1(&format!("{UP}{allele}{HEPTAMER}{DOWN}"), 20))
        .collect();
    write_reads_without_errors(&dir.path().join("reads.tsv"), &reads);
    let expected = "db.fasta: line 3: a blank stands before the '>'";
    let said = wrong_input(dir.path(), &exact_arguments("reads.tsv", "db.fasta", &[]));
    assert!(said.contains(expected), "{said}");
    let said = wrong_input(dir.path(), &heptamer_arguments("db.fasta"));
    assert!(said.contains(expected), "{said}");
}

// ---------------------------------------------------------------------
// SE-7: the shared search inside discover dgenes
// ---------------------------------------------------------------------

/// Inside `discover dgenes` the search spoke of `--min-count 50,
/// --min-ratio 0.0`, options of `search exact` (the 50 was
/// `--train-min-count`), and ended with exit 0 and "No exact D matches"
/// where the known allele lay in 12 reads. It speaks of the option of
/// `discover dgenes`, and both cases in which no known allele can teach
/// the model end with an error that says which it was.
#[test]
fn se7_discover_dgenes_names_its_own_option_when_no_known_allele_can_teach_it() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E07_0000_0001);
    let known = rng.sequence(24);
    let other = rng.sequence(24);
    write_fasta(&dir.path().join("d.fasta"), &[("IGHD3-10*01", &known)]);
    write_fasta(&dir.path().join("other.fasta"), &[("IGHD9-99*01", &other)]);
    write_reads_without_errors(
        &dir.path().join("reads.tsv"),
        &copies_in_d1(
            &format!(
                "{UP}GGTTTTTGT{}CACTGTG{known}{HEPTAMER}{}ACAAAAACC{DOWN}",
                repeat('C', 12),
                repeat('T', 12)
            ),
            12,
        ),
    );
    let without_own = |said: &str| said.replace("--train-min-count", "");

    let said = wrong_input(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "d.fasta",
            "few.tsv",
            "--train-min-count",
            "50",
            "--no-plot",
        ],
    );
    assert!(
        said.contains("Thresholds for D genes: --train-min-count 50"),
        "{said}"
    );
    assert!(
        said.contains(
            "1 allele of the database occurs unchanged in reads, but none in reads enough for the thresholds (--train-min-count 50"
        ),
        "{said}"
    );
    assert!(
        said.contains("the most reads of an allele in a donor are 12"),
        "{said}"
    );
    assert!(said.contains("lower --train-min-count"), "{said}");
    assert!(!without_own(&said).contains("--min-count"), "{said}");
    assert!(!said.contains("--min-ratio"), "{said}");
    assert!(!said.contains("No exact D matches"), "{said}");

    let said = wrong_input(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "other.fasta",
            "none.tsv",
            "--no-plot",
        ],
    );
    assert!(
        said.contains("none of the database sequences occurs unchanged in any read"),
        "{said}"
    );
    assert!(
        said.contains("check that the reads and the database belong together"),
        "{said}"
    );
    assert!(!without_own(&said).contains("--min-count"), "{said}");
    assert!(!said.contains("--min-ratio"), "{said}");
}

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
    let names = ["donor", "allele_name", "count", "gene_count"];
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
        rows(&found, &["donor", "allele_name", "count", "gene_count"]),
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
            &["donor", "gene", "allele_name", "count", "ratio"]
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
    assert_eq!(column(&found, "donor_count"), vec!["80"; 6]);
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
    let donors: BTreeSet<String> = column(&found, "donor").into_iter().collect();
    assert!(donors.contains("D13"));
    assert!(
        said.contains("--gene-prefix IG: 1 of 3 alleles have names that start otherwise and are taken for control genes (CTRL9*01)"),
        "{said}"
    );
    let names = ["donor", "allele_name", "count", "gene_count", "donor_count"];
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
        said.contains("30 of 31 rows pass --min-allele-median-ratio"),
        "{said}"
    );
    let names = ["donor", "allele_name", "count", "gene_count", "donor_count"];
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
    let shares = rows(&found, &["donor", "allele_name", "allele_share_of_gene"]);
    for row in shares.iter().filter(|row| row[0] == "D07") {
        assert_eq!(row[2].parse::<f64>().unwrap(), 1.0, "{row:?}");
    }
}

/// Every donor carries two alleles of one gene and one of another. One well
/// got a twelfth of the reads of the others, one got nine reads. The first
/// is reported as the others are; its reads were held against the reads of
/// the others, and the allele that is read less well was taken for a trace.
/// The second is not reported, and that is said.
#[test]
fn a_well_with_few_reads_keeps_its_alleles_and_one_all_but_empty_is_named() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(71);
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
    let names: Vec<String> = (1..=12).map(|donor| format!("D{donor:02}")).collect();
    let mut reads = Vec::new();
    for (donor, name) in names.iter().enumerate() {
        // The reads of a well per allele, and of the allele that is read
        // less well in the shallow one.
        let (all, less) = match donor {
            10 => (10, 5),
            11 => (3, 3),
            _ => (120, 120),
        };
        for (allele, count) in [(&first, all), (&variant, less), (&second, all)] {
            let read = format!("{before}{allele}{after}");
            reads.extend(copies(donor + 1, name, &read, count));
        }
    }
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let limits = [
        "--min-count",
        "3",
        "--min-allele-median-ratio",
        "0.1",
        "--min-gene-median-ratio",
        "0.1",
    ];
    let of = |donor: &str, found: &Frame| -> Vec<Vec<String>> {
        rows(found, &["donor", "allele_name", "count"])
            .into_iter()
            .filter(|row| row[0] == donor)
            .collect()
    };
    let (found, said) = exact(dir.path(), &limits);
    assert_eq!(
        of("D11", &found),
        texts(&[
            &["D11", "IGHV1-1*01", "10"],
            &["D11", "IGHV1-1*02", "5"],
            &["D11", "IGHV2-2*01", "10"],
        ])
    );
    assert!(of("D12", &found).is_empty());
    assert!(
        said.contains("1 well is not reported") && said.contains(": well 12 (9 reads)"),
        "{said}"
    );
    // With 0 every well is reported.
    let mut every_well = limits.to_vec();
    every_well.extend(["--min-donor-median-ratio", "0"]);
    let (found, said) = exact(dir.path(), &every_well);
    assert_eq!(of("D12", &found).len(), 3);
    assert!(!said.contains("not reported"), "{said}");
}

/// Three wells have many times the reads of the others. The others hold
/// what they held: they are a good part of the plate, and no wells without
/// a sample. (Held against the third deepest well, 45 of the 48 donors
/// were left out as all but empty.) The same holds for three donors with
/// an allele that is read ten times as well as the one the others have.
#[test]
fn three_deep_wells_do_not_make_the_others_empty() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(72);
    let genes: Vec<String> = (0..4).map(|_| rng.sequence(60)).collect();
    let weak = substitute(&genes[0], 30);
    let (before, after) = around(&mut rng);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[
            ("IGHV1-1*01", &genes[0]),
            ("IGHV1-1*02", &weak),
            ("IGHV2-2*01", &genes[1]),
            ("IGHV3-3*01", &genes[2]),
            ("IGHV4-4*01", &genes[3]),
        ],
    );
    let plate = |deep: usize, strong: usize, of_first: usize| {
        let names: Vec<String> = (1..=30).map(|donor| format!("D{donor:02}")).collect();
        let mut reads = Vec::new();
        for (donor, name) in names.iter().enumerate() {
            let times = if donor < 3 { deep } else { 1 };
            let (first, count) = match donor < 3 {
                true => (&genes[0], strong * times),
                false => (&weak, of_first),
            };
            let others = genes[1..].iter().map(|gene| (gene, 20 * times));
            for (allele, count) in others.chain([(first, count)]) {
                let read = format!("{before}{allele}{after}");
                reads.extend(copies(donor + 1, name, &read, count));
            }
        }
        write_reads(&dir.path().join("reads.tsv"), &reads);
        exact(dir.path(), &["--min-count", "5"])
    };
    let (found, said) = plate(25, 20, 20);
    assert_eq!(rows(&found, &["donor"]).len(), 30 * 4, "{said}");
    assert!(!said.contains("not reported"), "{said}");
    // The allele that is read less well: two copies of it in 27 donors.
    let (found, said) = plate(1, 200, 20);
    let of_weak: Vec<BTreeMap<String, String>> = (rows_of(&found).into_iter())
        .filter(|row| row["allele_name"] == "IGHV1-1*02")
        .collect();
    assert_eq!(of_weak.len(), 27, "{said}");
    for row in &of_weak {
        assert_near(row, "copies", 2.0);
        assert_near(row, "gene_to_cross_donor_median_ratio", 1.0);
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

/// The genes of the seven human loci with the bases around them in the
/// reference genome, 100 on either side (`scripts/data`), by locus and
/// segment: the name of the gene, what stands before it, it, and after it.
fn human_genes() -> BTreeMap<String, Vec<[String; 4]>> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("scripts/data/genes-GRCh38.tsv.gz");
    let mut kinds: BTreeMap<String, Vec<[String; 4]>> = BTreeMap::new();
    for row in rows_of(&table(path)) {
        kinds
            .entry(format!("{}{}", row["locus"], row["segment"]))
            .or_default()
            .push(["gene", "before", "sequence", "after"].map(|column| row[column].clone()));
    }
    kinds
}

#[test]
fn every_human_gene_is_found_in_its_own_surroundings_and_with_its_own_ends() {
    const READS: usize = 6;
    let kinds = human_genes();
    assert_eq!(kinds.len(), 17);
    assert_eq!(kinds.values().map(Vec::len).sum::<usize>(), 331);
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let sign = "in donors who may not have";
    for (kind, genes) in &kinds {
        let mut database = String::new();
        // Genes with one sequence cannot be told apart: they are counted
        // for the first.
        let mut reads_of: BTreeMap<&str, (&str, usize)> = BTreeMap::new();
        let mut reads = Vec::new();
        for [gene, before, bases, after] in genes {
            let _ = writeln!(database, ">{gene}*01\n{bases}");
            reads_of.entry(bases).or_insert((gene, 0)).1 += READS;
            for _ in 0..READS {
                reads.push((1, "D1", format!("{before}{bases}{after}")));
            }
        }
        std::fs::write(at.join("genes.fasta"), database).unwrap();
        write_reads_without_errors(&at.join("reads.tsv"), &reads);
        let segment = &kind[3..];
        let search = |reads: &str| {
            let said = quiet(
                at,
                &[
                    "search",
                    "exact",
                    reads,
                    "genes.fasta",
                    "found.tsv",
                    "-g",
                    segment,
                ],
            );
            (said, rows_of(&table(at.join("found.tsv.gz"))))
        };
        let (said, found) = search("reads.tsv");
        assert!(!said.contains(sign), "{kind}:\n{said}");
        let counted: BTreeMap<String, usize> = (found.iter())
            .map(|row| (row["gene"].clone(), row["count"].parse().unwrap()))
            .collect();
        let wanted: BTreeMap<String, usize> = (reads_of.values())
            .map(|(gene, reads)| (gene.to_string(), *reads))
            .collect();
        assert_eq!(counted, wanted, "{kind}");

        // The first gene, as it is in one donor, and in another with a base
        // more on the side of its signal, one the signal does not begin with.
        let [gene, before, bases, after] = &genes[0];
        let longer = match segment {
            "J" => format!("{before}A{bases}{after}"),
            _ => format!("{before}{bases}T{after}"),
        };
        let mut reads = copies_in_d1(&longer, 10);
        reads.extend((0..10).map(|_| (2, "D2", format!("{before}{bases}{after}"))));
        write_reads_without_errors(&at.join("longer.tsv"), &reads);
        let (said, found) = search("longer.tsv");
        assert_eq!(found.len(), 2, "{kind}");
        let side = if segment == "J" { "before" } else { "after" };
        assert!(
            said.contains(&format!(
                "warning: 1 allele is counted {sign} it: the recombination signal, which stands next to a gene, does not stand next to the allele there: {gene}*01 in 1 donor (1 base farther out, {side} the allele). "
            )),
            "{kind}:\n{said}"
        );
    }
}

/// The human genome has eight bases before the gene TRDD1 that differ from
/// the gene in one. An allele with these bases, made up here, would be found
/// in every donor.
#[test]
fn a_d_gene_of_eight_bases_is_not_counted_where_the_bases_stand_by_chance() {
    let genes = human_genes();
    let [_, before, first, after] = (genes["TRDD"].iter())
        .find(|gene| gene[0] == "TRDD1")
        .unwrap();
    let other = "GATATAGT";
    assert!(before.contains(other) && first != other);
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(
        at.join("d.fasta"),
        format!(">TRDD1*01\n{first}\n>TRDD1*new\n{other}\n"),
    )
    .unwrap();
    let search = |allele: &str| {
        let read = format!("{before}{allele}{after}");
        write_reads_without_errors(&at.join("reads.tsv"), &copies_in_d1(&read, 10));
        let said = quiet(
            at,
            &[
                "search",
                "exact",
                "reads.tsv",
                "d.fasta",
                "found.tsv",
                "-g",
                "D",
            ],
        );
        let found = rows_of(&table(at.join("found.tsv.gz")));
        let found: Vec<(String, String)> = (found.iter())
            .map(|row| (row["allele_name"].clone(), row["pre_heptamer"].clone()))
            .collect();
        (found, said)
    };
    let heptamer = &before[before.len() - 7..];
    let (found, said) = search(first);
    assert_eq!(found, [("TRDD1*01".to_string(), heptamer.to_string())]);
    assert!(
        said.contains("as so few bases lie in a read by chance: TRDD1*new (8 bases, in 10 reads)"),
        "{said}"
    );
    // A donor who has it: counted beside its own signal, and nothing said.
    let (found, said) = search(other);
    assert_eq!(found, [("TRDD1*new".to_string(), heptamer.to_string())]);
    assert!(!said.contains("by chance"), "{said}");
}
