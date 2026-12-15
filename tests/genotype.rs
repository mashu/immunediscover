//! `analyze genotype` from the command line: what a row of the result
//! says, and the table it is given.

mod common;

use std::collections::BTreeMap;
use std::path::Path;

use common::{column, failed, printed, run, table};

fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    printed(&run(dir, &all))
}

/// Every row of the result by its donor, as column name to cell.
fn by_donor(path: &Path) -> BTreeMap<String, BTreeMap<String, String>> {
    let result = table(path.to_path_buf());
    let names: Vec<String> = result.names().to_vec();
    let cells: Vec<Vec<String>> = names.iter().map(|name| column(&result, name)).collect();
    (0..result.nrows())
        .map(|row| {
            let of_row: BTreeMap<String, String> = names
                .iter()
                .zip(&cells)
                .map(|(name, cells)| (name.clone(), cells[row].clone()))
                .collect();
            (of_row["case"].clone(), of_row)
        })
        .collect()
}

/// Donors of one gene, each with its sequences and their reads.
const ROWS: &str = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
    1\tD1\tG\tG*01\tAAAA\t100\n\
    1\tD1\tG\tG*01_S1\tAAAC\t7\n\
    2\tD2\tG\tG*01\tAAAA\t100\n\
    2\tD2\tG\tG*02\tAAAG\t9\n\
    2\tD2\tG\tG*03\tAAAT\t6\n\
    3\tD3\tG\tG*01\tAAAA\t100\n\
    3\tD3\tG\tG*02\tAAAG\t90\n\
    3\tD3\tG\tG*04\tAATT\t6\n\
    4\tD4\tG\tG*01\tAAAA\t100\n\
    4\tD4\tG\tG*02\tAAAG\t90\n\
    4\tD4\tG\tG*03\tAAAT\t50\n\
    4\tD4\tG\tG*04\tAATT\t6\n\
    5\tD5\tG\tG*01\tAAAA\t3000\n\
    5\tD5\tG\tG*02\tAAAG\t299\n\
    6\tD6\tG\tG*01\tAAAA\t3000\n\
    6\tD6\tG\tG*02\tAAAG\t298\n\
    7\tD7\tG\tG*01_S1\tAAAC\t80\n\
    7\tD7\tG\tG*01\tAAAA\t60\n";

#[test]
fn a_row_says_what_was_called_and_names_every_other_allele() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("found.tsv"), ROWS).unwrap();
    std::fs::write(at.join("novel.fasta"), ">G*01_S1\nAAAC\n").unwrap();
    quiet(
        at,
        &[
            "analyze",
            "genotype",
            "found.tsv",
            "genotypes.tsv",
            "-f",
            "novel.fasta",
        ],
    );
    let rows = by_donor(&at.join("genotypes.tsv"));
    let cells = |donor: &str, names: &[&str]| -> Vec<String> {
        names
            .iter()
            .map(|name| rows[donor][*name].clone())
            .collect()
    };
    let columns = [
        "genotype",
        "allele_1",
        "allele_2",
        "count_2",
        "ratio",
        "other_alleles",
        "novel_1",
        "novel_2",
    ];
    // 7 of 100 is below 0.1: homozygous. The new sequence is not called,
    // so nothing is said of it as a second allele (before, novel_2 was
    // true beside an empty allele_2); it is another allele.
    assert_eq!(
        cells("D1", &columns),
        [
            "homozygous",
            "G*01",
            "",
            "7",
            "0.07",
            "G*01_S1",
            "false",
            ""
        ]
    );
    // Homozygous: both sequences that are not called are other alleles,
    // most reads first (before, the one with 9 reads was named nowhere).
    assert_eq!(
        cells("D2", &columns),
        [
            "homozygous",
            "G*01",
            "",
            "9",
            "0.09",
            "G*02,G*03",
            "false",
            ""
        ]
    );
    // Heterozygous and more than two: the same rule (before, G*04 was an
    // other allele beside two and not beside three).
    assert_eq!(
        cells("D3", &columns),
        [
            "heterozygous",
            "G*01",
            "G*02",
            "90",
            "0.9",
            "G*04",
            "false",
            "false"
        ]
    );
    assert_eq!(
        cells("D4", &columns),
        [
            "more than two alleles",
            "G*01",
            "G*02",
            "90",
            "0.9",
            "G*03,G*04",
            "false",
            "false"
        ]
    );
    // 299 of 3000 are 0.0997, written as 0.1: at --min-ratio 0.1 the
    // donor is heterozygous, as the row shows (before, homozygous beside
    // 0.1). 298 of 3000 are 0.0993, written as 0.099: homozygous.
    assert_eq!(
        cells("D5", &["genotype", "allele_2", "ratio"]),
        ["heterozygous", "G*02", "0.1"]
    );
    assert_eq!(
        cells("D6", &["genotype", "allele_2", "ratio"]),
        ["homozygous", "", "0.099"]
    );
    // A new allele that is called is marked where it is called.
    assert_eq!(
        cells("D7", &["allele_1", "allele_2", "novel_1", "novel_2"]),
        ["G*01_S1", "G*01", "true", "false"]
    );
}

#[test]
fn without_a_list_of_new_alleles_nothing_is_said_of_which_are_new() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("found.tsv"), ROWS).unwrap();
    quiet(at, &["analyze", "genotype", "found.tsv", "genotypes.tsv"]);
    // Before, novel_1 and novel_2 were false for every allele, the new
    // ones too.
    let result = table(at.join("genotypes.tsv"));
    assert!(
        !result
            .names()
            .iter()
            .any(|name| name == "novel_1" || name == "novel_2"),
        "{:?}",
        result.names()
    );
    assert_eq!(result.nrows(), 7);
}

#[test]
fn a_count_that_is_no_whole_number_is_refused_with_its_file_and_line() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    for (cell, what) in [
        (
            "many",
            "line 3 has 'many' in the column count, which is not a whole number",
        ),
        (
            "7.5",
            "line 3 has '7.5' in the column count, which is not a whole number",
        ),
        ("", "line 3 has nothing in the column count"),
    ] {
        std::fs::write(
            at.join("found.tsv"),
            format!("case\tgene\tallele_name\tcount\nD1\tG\tG*01\t100\nD1\tG\tG*02\t{cell}\n"),
        )
        .unwrap();
        let said = failed(
            at,
            &[
                "analyze",
                "genotype",
                "found.tsv",
                "genotypes.tsv",
                "--no-log",
            ],
        );
        assert!(said.contains("found.tsv: "), "{cell:?}: {said}");
        assert!(said.contains(what), "{cell:?}: {said}");
        assert!(
            said.contains("Every row needs its number of reads"),
            "{cell:?}: {said}"
        );
        assert!(!at.join("genotypes.tsv").exists(), "{cell:?}");
    }
    // Counts written with a fraction of nought are whole numbers.
    std::fs::write(
        at.join("found.tsv"),
        "case\tgene\tallele_name\tcount\nD1\tG\tG*01\t100.0\nD1\tG\tG*02\t90.0\n",
    )
    .unwrap();
    quiet(at, &["analyze", "genotype", "found.tsv", "genotypes.tsv"]);
    let rows = by_donor(&at.join("genotypes.tsv"));
    assert_eq!(rows["D1"]["genotype"], "heterozygous");
    assert_eq!(rows["D1"]["count_2"], "90");
}
