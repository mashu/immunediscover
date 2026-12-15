//! `analyze genotype` from the command line: an allele with several
//! versions of its flanks, a donor in two wells, the order of the rows,
//! and rows without their number of reads, donor or allele.

mod common;

use std::collections::BTreeMap;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

/// Run a command without a log and without charts; what it printed.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    printed(&run(dir, &all))
}

/// A table as rows of cells by column name.
fn rows_of(frame: &Frame) -> Vec<BTreeMap<String, String>> {
    let columns: Vec<(String, Vec<String>)> = frame
        .names()
        .iter()
        .map(|name| (name.to_string(), column(frame, name)))
        .collect();
    (0..frame.nrows())
        .map(|row| {
            columns
                .iter()
                .map(|(name, cells)| (name.clone(), cells[row].clone()))
                .collect()
        })
        .collect()
}

/// The rows in which every named column holds the value beside it.
fn rows_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> Vec<&'a BTreeMap<String, String>> {
    rows.iter()
        .filter(|row| wanted.iter().all(|(name, value)| row[*name] == *value))
        .collect()
}

/// The one row in which every named column holds the value beside it.
fn row_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> &'a BTreeMap<String, String> {
    let found = rows_with(rows, wanted);
    assert_eq!(found.len(), 1, "rows with {wanted:?}");
    found[0]
}

/// Run `analyze genotype` on `rows`; the genotypes.
fn genotypes(dir: &Path, name: &str, rows: &str) -> Vec<BTreeMap<String, String>> {
    std::fs::write(dir.join(format!("{name}.tsv")), rows).unwrap();
    let (input, output) = (format!("{name}.tsv"), format!("{name}-genotypes.tsv"));
    quiet(dir, &["analyze", "genotype", &input, &output]);
    rows_of(&table(dir.join(output)))
}

#[test]
fn an_allele_with_two_versions_of_its_flanks_is_one_allele_with_all_its_reads() {
    let dir = tempfile::tempdir().unwrap();
    // The first donor has 120 reads of the allele: 100 with one version
    // of the bases before it, 20 with another. `count` says 120 in both
    // rows.
    let as_search_writes_it = "well\tcase\tgene\tallele_name\tsequence\tcount\tratio\tfull_count\tfull_ratio\tflank_index\tprefix\theptamer\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t20\t0.2\t2\tAAAAAAAAAAAAC\tCACAGTG\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n";
    // The same without the reads per version of the flanks, and with
    // nothing but the four columns the command asks for.
    let without_full = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\n";
    let bare = "case\tgene\tallele_name\tcount\n\
D1\tIGHV1-2\tIGHV1-2*02\t120\n\
D1\tIGHV1-2\tIGHV1-2*02\t120\n\
D2\tIGHV1-2\tIGHV1-2*02\t100\n";
    for (name, rows) in [
        ("search", as_search_writes_it),
        ("without-full", without_full),
        ("bare", bare),
    ] {
        let called = genotypes(dir.path(), name, rows);
        assert_eq!(called.len(), 2, "{name}");
        for (case, reads) in [("D1", "120"), ("D2", "100")] {
            let row = row_with(&called, &[("case", case)]);
            assert_eq!(row["genotype"], "homozygous", "{name} {case}");
            // The name is the one of the table: nothing is added to it.
            assert_eq!(row["allele_1"], "IGHV1-2*02", "{name} {case}");
            assert_eq!(row["allele_2"], "", "{name} {case}");
            assert_eq!(row["count_1"], reads, "{name} {case}");
            assert_eq!(row["count_2"], "0", "{name} {case}");
            assert_eq!(row["total_count"], reads, "{name} {case}");
        }
    }
}

/// Two sequences of a donor that the table gives one name are two
/// alleles, and the result can only show the name twice: the command
/// says so. (It said nothing, and the donor read `heterozygous` with the
/// same allele twice.)
#[test]
fn two_sequences_of_a_donor_under_one_name_are_said() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let rows = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGA\t80\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\n\
2\tD2\tIGHV1-2\tIGHV1-2*04\tACGTACGA\t90\n";
    std::fs::write(at.join("named.tsv"), rows).unwrap();
    let said = quiet(at, &["analyze", "genotype", "named.tsv", "called.tsv"]);
    assert!(
        said.contains("named.tsv: in 1 donor and gene two different sequences have one name (first: IGHV1-2*02 of the gene IGHV1-2 in the donor D1)"),
        "{said}"
    );
    let called = rows_of(&table(at.join("called.tsv")));
    let row = row_with(&called, &[("case", "D1")]);
    assert_eq!(row["genotype"], "heterozygous");
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*02", "IGHV1-2*02")
    );
    assert_eq!(
        (row["count_1"].as_str(), row["count_2"].as_str()),
        ("120", "80")
    );
    // Names of their own: nothing to say.
    let row = row_with(&called, &[("case", "D2")]);
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*02", "IGHV1-2*04")
    );
    std::fs::write(
        at.join("own.tsv"),
        rows.replace("IGHV1-2*02\tACGTACGA", "IGHV1-2*03\tACGTACGA"),
    )
    .unwrap();
    let said = quiet(at, &["analyze", "genotype", "own.tsv", "own-called.tsv"]);
    assert!(!said.contains("have one name"), "{said}");
}

#[test]
fn a_donor_in_two_wells_is_genotyped_on_the_reads_of_both() {
    let dir = tempfile::tempdir().unwrap();
    // The second allele is only seen in the second well, the third has
    // three reads in each: six in the donor.
    let rows = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t80\n\
1\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
2\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t50\n\
2\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t40\n\
2\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
3\tD2\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t70\n";
    let called = genotypes(dir.path(), "wells", rows);
    assert_eq!(called.len(), 2, "one row for a donor and gene");
    let row = row_with(&called, &[("case", "D1")]);
    assert_eq!(row["genotype"], "heterozygous");
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*01", "IGHV1-2*02")
    );
    assert_eq!(
        (row["count_1"].as_str(), row["count_2"].as_str()),
        ("130", "40")
    );
    // Six reads in the donor reach --min-count, three in a well would not.
    assert_eq!(row["other_alleles"], "IGHV1-2*03");
    assert_eq!(row["total_count"], "176");
    let other = row_with(&called, &[("case", "D2")]);
    assert_eq!(
        (other["genotype"].as_str(), other["count_1"].as_str()),
        ("homozygous", "70")
    );
}

#[test]
fn alleles_with_the_same_reads_are_ranked_by_name_whatever_the_order_of_the_rows() {
    let dir = tempfile::tempdir().unwrap();
    let header = "case\tgene\tallele_name\tsequence\tcount\n";
    let lines = [
        "D1\tIGHV1-2\tIGHV1-2*04\tACGTACGG\t60",
        "D1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t60",
        "D1\tIGHV1-2\tIGHV1-2*06\tACGTACTT\t60",
        "D1\tIGHV1-3\tIGHV1-3*01\tTTGTACGA\t9",
    ];
    let table_of = |order: &[usize]| -> String {
        let mut rows = header.to_string();
        for &line in order {
            rows += lines[line];
            rows.push('\n');
        }
        rows
    };
    let mut seen = Vec::new();
    for (name, order) in [
        ("given", [0, 1, 2, 3]),
        ("turned", [3, 2, 1, 0]),
        ("mixed", [2, 0, 3, 1]),
    ] {
        let called = genotypes(dir.path(), name, &table_of(&order));
        let row = row_with(&called, &[("gene", "IGHV1-2")]);
        assert_eq!(row["genotype"], "more than two alleles", "{name}");
        assert_eq!(
            (
                row["allele_1"].as_str(),
                row["allele_2"].as_str(),
                row["other_alleles"].as_str()
            ),
            ("IGHV1-2*02", "IGHV1-2*04", "IGHV1-2*06"),
            "{name}"
        );
        // The same rows, whatever the order: only their own order follows
        // that of the table.
        let mut rows = called.clone();
        rows.sort();
        seen.push(rows);
    }
    assert_eq!(seen[0], seen[1]);
    assert_eq!(seen[0], seen[2]);
}

#[test]
fn a_row_without_its_number_of_reads_is_named() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(
        dir.path().join("found.tsv"),
        "case\tgene\tallele_name\tcount\nD1\tIGHV1-2\tIGHV1-2*01\t80\nD1\tIGHV1-2\tIGHV1-2*02\t\n",
    )
    .unwrap();
    let said = failed(
        dir.path(),
        &[
            "analyze",
            "genotype",
            "found.tsv",
            "genotypes.tsv",
            "--no-log",
        ],
    );
    assert!(
        said.contains("found.tsv")
            && said.contains("the column 'count' is empty in row 2 of the table")
            && said.contains("Every row needs the number of reads of its allele"),
        "{said}"
    );
    // The donor is not named.
    assert!(!said.contains("D1"), "{said}");
}

#[test]
fn a_row_without_its_donor_or_its_allele_is_refused_and_no_donor_is_made_up() {
    let dir = tempfile::tempdir().unwrap();
    let header = "well\tcase\tgene\tallele_name\tsequence\tcount";
    let whole = "1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGTACGTACGTACGT\t80";
    for (row, column) in [
        ("1\t\tIGHV1-2\tIGHV1-2*02\tACGTACGTACGTACGAACGT\t70", "case"),
        ("1\tD1\tIGHV1-2\t\tACGTACGTACGTACGAACGT\t70", "allele_name"),
    ] {
        std::fs::write(
            dir.path().join("found.tsv"),
            format!("{header}\n{whole}\n{row}\n"),
        )
        .unwrap();
        for command in ["genotype", "haplotypes", "chimera"] {
            let said = failed(
                dir.path(),
                &["analyze", command, "found.tsv", "result.tsv", "--no-log"],
            );
            assert!(
                said.contains(&format!(
                    "found.tsv: line 3 has nothing in the column {column}"
                )),
                "analyze {command}: {said}"
            );
            // An empty cell is never a donor or an allele called "missing".
            assert!(!said.contains("missing"), "{said}");
            assert!(!dir.path().join("result.tsv").exists());
            assert!(!dir.path().join("result.tsv.gz").exists());
        }
    }
}
