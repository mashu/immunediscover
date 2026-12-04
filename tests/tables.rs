//! The commands that work on tables and FASTA files (`table`, `fasta`),
//! run as a user runs them, on a small made-up table.

mod common;

use std::path::Path;

use common::{column, printed, run, table};

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// The made-up table: two donors, three sequences, one of them in both.
const ROWS: &str = "case\tallele_name\tsequence\tcount\n\
D1\tIGHV1-2*01\tACGTAA\t5\n\
D1\tIGHV1-3*01_S1234\tACGTCC\t2\n\
D2\tIGHV1-2*01\tACGTAA\t7\n\
D2\tIGHV2-5*02\tGGGTTT\t1\n";

fn folder() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("t.tsv"), ROWS).unwrap();
    std::fs::write(
        dir.path().join("donors.tsv"),
        "case\tplate\nD1\tP1\nD3\tP2\n",
    )
    .unwrap();
    std::fs::write(dir.path().join("a.fasta"), ">x1\nACGT\n>x2\nGGGG\n").unwrap();
    std::fs::write(dir.path().join("b.fasta"), ">y1 Novel\nACGT\n>x3\nTTTT\n").unwrap();
    dir
}

/// Run `immunediscover <arguments>` without a log and without charts.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    printed(&run(dir, &all))
}

fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap()
}

#[test]
fn columns_are_selected_and_rows_filtered_sorted_and_made_unique() {
    let dir = folder();
    let at = dir.path();

    quiet(
        at,
        &["table", "select", "t.tsv", "short.tsv", "-c", "case,count"],
    );
    let short = table(at.join("short.tsv.gz"));
    assert_eq!(short.names(), ["case", "count"]);
    assert_eq!(column(&short, "count"), ["5", "2", "7", "1"]);

    // By a pattern for text, by a comparison for numbers.
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "new.tsv",
            "-c",
            "allele_name",
            "--pattern",
            "_S",
        ],
    );
    assert_eq!(
        column(&table(at.join("new.tsv.gz")), "allele_name"),
        ["IGHV1-3*01_S1234"]
    );
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "many.tsv",
            "-c",
            "count",
            "--operator",
            ">=",
            "--threshold",
            "5",
        ],
    );
    assert_eq!(column(&table(at.join("many.tsv.gz")), "count"), ["5", "7"]);
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "few.tsv",
            "-c",
            "count",
            "--operator",
            "<",
            "--threshold",
            "5",
        ],
    );
    assert_eq!(column(&table(at.join("few.tsv.gz")), "count"), ["2", "1"]);

    quiet(
        at,
        &["table", "sort", "t.tsv", "sorted.tsv", "-c", "count", "-d"],
    );
    assert_eq!(
        column(&table(at.join("sorted.tsv.gz")), "count"),
        ["7", "5", "2", "1"]
    );
    quiet(
        at,
        &[
            "table",
            "sort",
            "t.tsv",
            "up.tsv",
            "-c",
            "allele_name,count",
        ],
    );
    assert_eq!(
        column(&table(at.join("up.tsv.gz")), "count"),
        ["5", "7", "2", "1"]
    );

    quiet(
        at,
        &["table", "unique", "t.tsv", "once.tsv", "-c", "allele_name"],
    );
    assert_eq!(
        column(&table(at.join("once.tsv.gz")), "allele_name"),
        ["IGHV1-2*01", "IGHV1-3*01_S1234", "IGHV2-5*02"]
    );
}

#[test]
fn a_filter_needs_a_pattern_or_a_comparison() {
    let dir = folder();
    let output = common::failed(
        dir.path(),
        &[
            "table", "filter", "t.tsv", "o.tsv", "-c", "count", "--no-log",
        ],
    );
    assert!(output.contains("--pattern"), "{output}");
    // A comparison of text with a number is refused, with the column named.
    let output = common::failed(
        dir.path(),
        &[
            "table",
            "filter",
            "t.tsv",
            "o.tsv",
            "-c",
            "case",
            "--operator",
            ">",
            "--threshold",
            "1",
            "--no-log",
        ],
    );
    assert!(output.contains("case"), "{output}");
}

#[test]
fn the_rows_of_a_group_are_counted() {
    let dir = folder();
    let at = dir.path();
    let said = quiet(
        at,
        &["table", "count", "t.tsv", "groups.tsv", "-g", "allele_name"],
    );
    assert!(said.contains("4 rows to 3 unique groups"), "{said}");
    let groups = table(at.join("groups.tsv.gz"));
    // The other columns are kept, with the value of the first row of a group.
    assert_eq!(groups.names(), ["allele_name", "count", "case", "sequence"]);
    assert_eq!(column(&groups, "count"), ["2", "1", "1"]);
    assert_eq!(column(&groups, "case"), ["D1", "D1", "D2"]);

    quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "donors.tsv",
            "-g",
            "case",
            "-k",
            "sequence",
            "-c",
            "sequences",
        ],
    );
    let donors = table(at.join("donors.tsv.gz"));
    assert_eq!(donors.names(), ["case", "sequences", "sequence"]);
    assert_eq!(column(&donors, "sequences"), ["2", "2"]);
}

#[test]
fn the_text_of_a_column_is_rewritten() {
    let dir = folder();
    let at = dir.path();
    quiet(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "genes.tsv",
            "-c",
            "allele_name",
            "-p",
            r"(IGHV[0-9-]+)\*(\d+).*",
            "-r",
            r"\1",
            "--new-column",
            "parts",
        ],
    );
    let genes = table(at.join("genes.tsv.gz"));
    assert_eq!(
        column(&genes, "allele_name"),
        ["IGHV1-2", "IGHV1-3", "IGHV1-2", "IGHV2-5"]
    );
    // The bracketed parts, one after the other.
    assert_eq!(
        column(&genes, "parts"),
        ["IGHV1-201", "IGHV1-301", "IGHV1-201", "IGHV2-502"]
    );
    // A pattern that is no regular expression is refused.
    let output = common::failed(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "o.tsv",
            "-c",
            "allele_name",
            "-p",
            "(",
            "-r",
            "x",
            "--no-log",
        ],
    );
    assert!(output.contains('('), "{output}");
}

#[test]
fn two_tables_are_joined_on_their_keys() {
    let dir = folder();
    let at = dir.path();
    quiet(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "donors.tsv",
            "left.tsv",
            "-k",
            "case",
        ],
    );
    let left = table(at.join("left.tsv.gz"));
    assert_eq!(
        left.names(),
        ["case", "allele_name", "sequence", "count", "plate"]
    );
    assert_eq!(column(&left, "case"), ["D1", "D1", "D2", "D2"]);
    assert_eq!(column(&left, "plate"), ["P1", "P1", "", ""]);

    // The rows of both: the donor that only the right table knows comes last.
    quiet(
        at,
        &[
            "table",
            "outer-join",
            "t.tsv",
            "donors.tsv",
            "both.tsv",
            "-k",
            "case",
        ],
    );
    let both = table(at.join("both.tsv.gz"));
    assert_eq!(column(&both, "case"), ["D1", "D1", "D2", "D2", "D3"]);
    assert_eq!(column(&both, "plate"), ["P1", "P1", "", "", "P2"]);

    // Keys of different names, and prefixes for the other columns, with an
    // underscore between prefix and name.
    std::fs::write(at.join("named.tsv"), "donor\tplate\nD2\tP9\n").unwrap();
    quiet(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "named.tsv",
            "named-join.tsv",
            "--left-keys",
            "case",
            "--right-keys",
            "donor",
            "--left-prefix",
            "l",
            "--right-prefix",
            "r",
        ],
    );
    let named = table(at.join("named-join.tsv.gz"));
    assert_eq!(
        named.names(),
        ["case", "l_allele_name", "l_sequence", "l_count", "r_plate"]
    );
    // The rows of the left table stay in their order.
    assert_eq!(column(&named, "case"), ["D1", "D1", "D2", "D2"]);
    assert_eq!(column(&named, "r_plate"), ["", "", "P9", "P9"]);

    // A key that a table lacks is named.
    let output = common::failed(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "donors.tsv",
            "o.tsv",
            "-k",
            "well",
            "--no-log",
        ],
    );
    assert!(output.contains("well"), "{output}");
}

#[test]
fn tables_with_the_same_columns_are_put_one_under_the_other() {
    let dir = folder();
    let at = dir.path();
    std::fs::create_dir(at.join("plates")).unwrap();
    std::fs::write(at.join("plates/p1.tsv"), ROWS).unwrap();
    std::fs::write(at.join("plates/p2.tsv"), ROWS).unwrap();
    quiet(at, &["table", "collect", "plates/*.tsv", "all.tsv"]);
    let all = table(at.join("all.tsv.gz"));
    assert_eq!(all.nrows(), 8);
    assert_eq!(
        &all.names()[..4],
        ["case", "allele_name", "sequence", "count"]
    );

    // No file: said, not an empty table.
    let output = common::failed(
        at,
        &["table", "collect", "nothing/*.tsv", "o.tsv", "--no-log"],
    );
    assert!(output.contains("nothing/*.tsv"), "{output}");
    // Other columns in one of the files: refused.
    std::fs::write(at.join("plates/p3.tsv"), "case\tother\nD1\tx\n").unwrap();
    common::failed(
        at,
        &["table", "collect", "plates/*.tsv", "o.tsv", "--no-log"],
    );
}

#[test]
fn sequences_of_a_table_are_written_as_fasta_and_taken_out_by_fasta() {
    let dir = folder();
    let at = dir.path();
    let said = quiet(at, &["table", "to-fasta", "t.tsv", "all.fasta"]);
    assert!(said.contains("3 unique sequences"), "{said}");
    assert_eq!(
        text(at, "all.fasta"),
        ">IGHV1-2*01\nACGTAA\n>IGHV1-3*01_S1234\nACGTCC\n>IGHV2-5*02\nGGGTTT\n"
    );

    // Only the new ones, with the donor after the name.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "t.tsv",
            "new.fasta",
            "--name-pattern",
            "_S",
            "-d",
            "case",
        ],
    );
    assert_eq!(text(at, "new.fasta"), ">IGHV1-3*01_S1234 D1\nACGTCC\n");

    // What matches is cut from the names.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "t.tsv",
            "cut.fasta",
            "--strip-pattern",
            r"_S\d+",
        ],
    );
    assert!(text(at, "cut.fasta").contains(">IGHV1-3*01\nACGTCC\n"));

    // A column that is not there is named.
    let output = common::failed(
        at,
        &[
            "table", "to-fasta", "t.tsv", "o.fasta", "-n", "name", "--no-log",
        ],
    );
    assert!(output.contains("name"), "{output}");

    // Rows are dropped by their sequence: one that stands in the FASTA file,
    // and one that is part of a longer sequence there. The names decide
    // nothing, and the messages say where they agree.
    std::fs::write(
        at.join("known.fasta"),
        ">IGHV1-2*01\nAAAA\n>other\nACGTCC\n>IGHV2-5*02 x\nTTGGGTTTAA\n",
    )
    .unwrap();
    let said = quiet(
        at,
        &["table", "exclude", "t.tsv", "rest.tsv", "known.fasta"],
    );
    let rest = table(at.join("rest.tsv.gz"));
    assert_eq!(column(&rest, "allele_name"), ["IGHV1-2*01", "IGHV1-2*01"]);
    for line in [
        "Kept IGHV1-2*01: the FASTA file has this name, but with another sequence",
        "Removed IGHV1-3*01_S1234: its sequence is the same as other (the names differ)",
        "Removed IGHV2-5*02: its sequence is part of IGHV2-5*02 x (the names agree)",
        "2 of 4 rows removed: 2 sequences found in the FASTA file, 1 under the same name and 1 under another name",
        "with another sequence: 1",
    ] {
        assert!(said.contains(line), "expected \"{line}\" in:\n{said}");
    }
}

#[test]
fn fasta_files_are_merged_compared_and_named() {
    let dir = folder();
    let at = dir.path();

    // Every distinct sequence once, sorted by name; the first name is kept.
    quiet(
        at,
        &["fasta", "merge", "merged.fasta", "b.fasta", "a.fasta"],
    );
    assert_eq!(
        text(at, "merged.fasta"),
        ">x2\nGGGG\n>x3\nTTTT\n>y1 Novel\nACGT\n"
    );
    // The order of the files, the name of the last file, and a cut name.
    quiet(
        at,
        &[
            "fasta",
            "merge",
            "last.fasta",
            "a.fasta",
            "b.fasta",
            "--no-sort",
            "--prefer-last",
            "--strip-pattern",
            " Novel",
        ],
    );
    assert_eq!(text(at, "last.fasta"), ">y1\nACGT\n>x2\nGGGG\n>x3\nTTTT\n");
    // The file in front of every name.
    let said = quiet(
        at,
        &[
            "fasta",
            "merge",
            "from.fasta",
            "a.fasta",
            "b.fasta",
            "--add-source-prefix",
            "--strip-pattern",
            " Novel",
        ],
    );
    assert!(said.contains("a_x1 (from a.fasta)"), "{said}");
    assert_eq!(
        text(at, "from.fasta"),
        ">a_x1\nACGT\n>a_x2\nGGGG\n>b_x3\nTTTT\n"
    );

    let said = quiet(at, &["fasta", "diff", "a.fasta", "b.fasta"]);
    assert!(said.contains("Union: 3"), "{said}");
    assert!(said.contains("Intersection: 1"), "{said}");
    assert!(said.contains("x1 in set 1, y1 Novel in set 2"), "{said}");

    // The suffix stands for the sequence: the same sequence, the same digits.
    let named = quiet(at, &["fasta", "add-hash", "a.fasta"]);
    assert!(named.contains(">x1_S1086\nACGT\n"), "{named}");
    let again = quiet(at, &["fasta", "add-hash", "b.fasta"]);
    assert!(again.contains("_S1086"), "{again}");
}
