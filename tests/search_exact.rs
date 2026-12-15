//! `search exact` and `search heptamer` with input that is wrong or
//! strange, and the recombination signal of loci other than the heavy
//! chain. Each test names the fault it holds the program to (SE-1 to
//! SE-7); it fails on the program as it was, and passes now.
//!
//! The reads and databases are made up here: alleles from fixed seeds,
//! the bases around them written out, so that every expected value can be
//! worked out by hand.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use immunediscover::frame::Frame;

mod common;
use common::*;

/// A table of reads from (well, donor, read); the reads are named in
/// their order.
fn write_reads(path: &Path, reads: &[(usize, &str, String)]) {
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\n");
    for (number, (well, donor, read)) in reads.iter().enumerate() {
        let _ = writeln!(text, "{well}\t{donor}\tread{number}\t{read}");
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

/// `count` reads of `read` in well 1 of donor D1.
fn copies(read: &str, count: usize) -> Vec<(usize, &'static str, String)> {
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
fn refused(dir: &Path, arguments: &[&str]) -> String {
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

fn exact(dir: &Path, more: &[&str]) -> (Frame, String) {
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

/// Every row of a table as a map from column to cell.
fn rows_of(frame: &Frame) -> Vec<BTreeMap<String, String>> {
    let names: Vec<String> = frame.names().to_vec();
    let columns: Vec<Vec<String>> = names.iter().map(|name| column(frame, name)).collect();
    (0..frame.nrows())
        .map(|row| {
            names
                .iter()
                .zip(&columns)
                .map(|(name, cells)| (name.clone(), cells[row].clone()))
                .collect()
        })
        .collect()
}

/// The row of a table whose cells in the named columns are these.
fn row_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    cells: &[(&str, &str)],
) -> &'a BTreeMap<String, String> {
    let found: Vec<&BTreeMap<String, String>> = rows
        .iter()
        .filter(|row| cells.iter().all(|(name, cell)| row[*name] == *cell))
        .collect();
    assert_eq!(found.len(), 1, "one row with {cells:?} in {rows:?}");
    found[0]
}

fn number(row: &BTreeMap<String, String>, name: &str) -> f64 {
    row[name]
        .parse()
        .unwrap_or_else(|_| panic!("{name} is no number in {row:?}"))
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
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(&format!("{before}{allele}{after}"), 12),
    );
    // Reads that end with the allele: the signal side lies in the border.
    write_reads(
        &dir.path().join("ending.tsv"),
        &copies(&format!("{before}{allele}"), 12),
    );
    for mode in [&[][..], &["--rss-side-bases", "10"][..]] {
        let said = refused(
            dir.path(),
            &exact_arguments("reads.tsv", "other.fasta", mode),
        );
        assert!(
            said.contains("none of the database sequences occurs unchanged in any read"),
            "{said}"
        );
        let mut border = vec!["--read-border", "5"];
        border.extend(mode);
        let said = refused(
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
    let mut reads = copies(&format!("{before}{allele}{HEPTAMER}{behind}"), 12);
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
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = exact(dir.path(), &[]);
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
    write_reads(&dir.path().join("reads.tsv"), &reads);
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
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(&format!("{first}{HEPTAMER}"), 12),
    );
    let expected = "db.fasta: line 3: the sequence of the allele 'IGHV3-9*01' holds 'é' (its letter 10), which is no base";
    let said = refused(dir.path(), &exact_arguments("reads.tsv", "db.fasta", &[]));
    assert!(said.contains(expected), "{said}");
    let said = refused(dir.path(), &heptamer_arguments("db.fasta"));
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
    write_reads(&dir.join("reads.tsv"), &reads);
}

/// A reference no allele of the database belongs to was taken, and the
/// whole run made with empty columns. It is refused before the reads
/// are read, with the genes the database holds.
#[test]
fn se3_a_reference_the_database_does_not_hold_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    reference_plate(dir.path());
    let said = refused(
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
    let (found, _) = exact(dir.path(), &["--reference-genes", "CTRL9"]);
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
            .map(|row| format!("{} {} {}", row["case"], row["allele_name"], row["well"]))
            .collect()
    };
    let (plain, _) = exact(dir.path(), &[]);
    let (with, _) = exact(dir.path(), &["--reference-genes", "CTRL9"]);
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
        let said = refused(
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
        let said = refused(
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
        let (found, _) = exact(dir.path(), &["--allele-thresholds", "limits.tsv"]);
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
    let mut reads = copies(
        &format!("{UP}{kappa}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('T', 12)),
        12,
    );
    reads.extend(copies(
        &format!("{UP}{heavy}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('G', 23)),
        12,
    ));
    reads.extend(copies(&format!("{UP}{unknown}{HEPTAMER}{DOWN}"), 12));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, said) = exact(dir.path(), &["--rss", "nonamer,spacer,heptamer"]);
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
    let (found, _) = exact(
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
    let mut reads = copies(
        &format!("{UP}GGTTTTTGT{}CACTGTG{lambda}{DOWN}", repeat('C', 12)),
        12,
    );
    reads.extend(copies(
        &format!("{UP}GGTTTTTGT{}CACTGTG{heavy}{DOWN}", repeat('C', 23)),
        12,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, _) = exact(dir.path(), &["-g", "J", "--rss", "heptamer,spacer,nonamer"]);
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
    let mut reads = copies(
        &format!("{before}{trb}{HEPTAMER}{}ACAAAAACC{DOWN}", repeat('G', 23)),
        12,
    );
    reads.extend(copies(
        &format!(
            "{before}{heavy}{HEPTAMER}{}ACAAAAACC{DOWN}",
            repeat('T', 12)
        ),
        12,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, _) = exact(dir.path(), &["-g", "D"]);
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
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(&format!("{UP}{allele}{HEPTAMER}{DOWN}"), 12),
    );
    let said = refused(
        dir.path(),
        &exact_arguments("reads.tsv", "db.fasta", &["--spacer-bases", "12"]),
    );
    assert!(
        said.contains("--spacer-bases gives the length of the spacer")
            && said.contains("neither of them is reported"),
        "{said}"
    );
    let said = refused(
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
        .flat_map(|allele| copies(&format!("{UP}{allele}{HEPTAMER}{DOWN}"), 20))
        .collect();
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let expected = "db.fasta: line 3: a blank stands before the '>'";
    let said = refused(dir.path(), &exact_arguments("reads.tsv", "db.fasta", &[]));
    assert!(said.contains(expected), "{said}");
    let said = refused(dir.path(), &heptamer_arguments("db.fasta"));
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
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(
            &format!(
                "{UP}GGTTTTTGT{}CACTGTG{known}{HEPTAMER}{}ACAAAAACC{DOWN}",
                repeat('C', 12),
                repeat('T', 12)
            ),
            12,
        ),
    );
    let without_own = |said: &str| said.replace("--train-min-count", "");

    let said = refused(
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

    let said = refused(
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
