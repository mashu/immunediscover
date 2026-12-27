//! `analyze genotype` from the command line: what a row of the result
//! says, and the table it is given.

mod common;

use std::collections::BTreeMap;
use std::path::Path;

use common::*;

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
            (of_row["donor"].clone(), of_row)
        })
        .collect()
}

/// Donors of one gene, each with its sequences and their reads.
const ROWS: &str = "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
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
            format!("donor\tgene\tallele_name\tcount\nD1\tG\tG*01\t100\nD1\tG\tG*02\t{cell}\n"),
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
        "donor\tgene\tallele_name\tcount\nD1\tG\tG*01\t100.0\nD1\tG\tG*02\t90.0\n",
    )
    .unwrap();
    quiet(at, &["analyze", "genotype", "found.tsv", "genotypes.tsv"]);
    let rows = by_donor(&at.join("genotypes.tsv"));
    assert_eq!(rows["D1"]["genotype"], "heterozygous");
    assert_eq!(rows["D1"]["count_2"], "90");
}

#[test]
fn an_allele_with_two_versions_of_its_flanks_is_one_allele_with_all_its_reads() {
    let dir = tempfile::tempdir().unwrap();
    // The first donor has 120 reads of the allele: 100 with one version
    // of the bases before it, 20 with another. `count` says 120 in both
    // rows.
    let as_search_writes_it = "well\tdonor\tgene\tallele_name\tsequence\tcount\tratio\tfull_count\tfull_ratio\tflank_index\tprefix\theptamer\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t20\t0.2\t2\tAAAAAAAAAAAAC\tCACAGTG\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n";
    // The same without the reads per version of the flanks, and with
    // nothing but the four columns the command asks for.
    let without_full = "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\n";
    let bare = "donor\tgene\tallele_name\tcount\n\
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
        for (donor, reads) in [("D1", "120"), ("D2", "100")] {
            let row = row_with(&called, &[("donor", donor)]);
            assert_eq!(row["genotype"], "homozygous", "{name} {donor}");
            // The name is the one of the table: nothing is added to it.
            assert_eq!(row["allele_1"], "IGHV1-2*02", "{name} {donor}");
            assert_eq!(row["allele_2"], "", "{name} {donor}");
            assert_eq!(row["count_1"], reads, "{name} {donor}");
            assert_eq!(row["count_2"], "0", "{name} {donor}");
            assert_eq!(row["total_count"], reads, "{name} {donor}");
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
    let rows = "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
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
    let row = row_with(&called, &[("donor", "D1")]);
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
    let row = row_with(&called, &[("donor", "D2")]);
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
    let rows = "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t80\n\
1\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
2\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t50\n\
2\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t40\n\
2\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
3\tD2\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t70\n";
    let called = genotypes(dir.path(), "wells", rows);
    assert_eq!(called.len(), 2, "one row for a donor and gene");
    let row = row_with(&called, &[("donor", "D1")]);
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
    let other = row_with(&called, &[("donor", "D2")]);
    assert_eq!(
        (other["genotype"].as_str(), other["count_1"].as_str()),
        ("homozygous", "70")
    );
}

#[test]
fn alleles_with_the_same_reads_are_ranked_by_name_whatever_the_order_of_the_rows() {
    let dir = tempfile::tempdir().unwrap();
    let header = "donor\tgene\tallele_name\tsequence\tcount\n";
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
        "donor\tgene\tallele_name\tcount\nD1\tIGHV1-2\tIGHV1-2*01\t80\nD1\tIGHV1-2\tIGHV1-2*02\t\n",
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
            && said.contains("line 3 has nothing in the column count")
            && said.contains("Every row needs its number of reads"),
        "{said}"
    );
    // The donor is not named.
    assert!(!said.contains("D1"), "{said}");
}

#[test]
fn a_row_without_its_donor_or_its_allele_is_refused_and_no_donor_is_made_up() {
    let dir = tempfile::tempdir().unwrap();
    let header = "well\tdonor\tgene\tallele_name\tsequence\tcount";
    let whole = "1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGTACGTACGTACGT\t80";
    for (row, column) in [
        (
            "1\t\tIGHV1-2\tIGHV1-2*02\tACGTACGTACGTACGAACGT\t70",
            "donor",
        ),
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

#[test]
fn with_few_reads_a_donor_with_one_allele_is_undecided() {
    // Of a donor with two alleles of a gene, each read shows either. All
    // of 5 reads show the same one with a chance of 2 in 32, and more
    // often where one allele is copied better: this donor is not known
    // to be homozygous. With 20 reads that hardly happens.
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(
        at.join("found.tsv"),
        "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
         1\tD1\tG\tG*01\tAAAA\t5\n\
         2\tD2\tG\tG*01\tAAAA\t20\n\
         3\tD3\tG\tG*01\tAAAA\t400\n",
    )
    .unwrap();
    let call = |limits: &[&str]| {
        let command = ["analyze", "genotype", "found.tsv", "out.tsv", "--again"];
        quiet(at, &[&command, limits].concat());
        by_donor(&at.join("out.tsv"))
    };
    let called = |of: &BTreeMap<String, BTreeMap<String, String>>| {
        ["D1", "D2", "D3"].map(|donor| of[donor]["genotype"].clone())
    };
    let usual = call(&["--min-count", "1"]);
    assert_eq!(called(&usual), ["undecided", "homozygous", "homozygous"]);
    let missed: f64 = usual["D1"]["second_missed"].parse().unwrap();
    assert!((0.03..0.2).contains(&missed), "{missed}");
    // The limit is the user's.
    let lax = call(&["--min-count", "1", "--max-missed", "0.5"]);
    assert_eq!(called(&lax), ["homozygous"; 3]);
}

#[test]
fn donors_whose_names_are_equal_as_numbers_are_told_apart() {
    // Before, 1.1 and 1.10 were read as one number, and so were 007 and
    // 7: two donors became one, with the alleles of both.
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let names = ["1.1", "1.10", "007", "7", "1e2", "100"];
    let mut text = String::from("well\tdonor\tgene\tallele_name\tsequence\tcount\n");
    for (name, well) in names.iter().zip(1..) {
        let (allele, sequence) = [("G*01", "AAAA"), ("G*02", "AAAC")][well % 2];
        text.push_str(&format!("{well}\t{name}\tG\t{allele}\t{sequence}\t100\n"));
    }
    std::fs::write(at.join("found.tsv"), text).unwrap();
    quiet(
        at,
        &[
            "analyze",
            "genotype",
            "found.tsv",
            "out.tsv",
            "--donor-column",
            "donor",
        ],
    );
    let written = std::fs::read_to_string(at.join("out.tsv")).unwrap();
    let donors: Vec<&str> = (written.lines().skip(1))
        .filter_map(|line| line.split('\t').next())
        .collect();
    let mut expected = names;
    expected.sort_unstable();
    let mut found = donors.clone();
    found.sort_unstable();
    assert_eq!(found, expected);
    assert!(!written.contains("heterozygous"), "{written}");
}

#[test]
fn the_copies_of_a_gene_are_those_of_its_alleles_together() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // As `search exact` writes them. D1: two alleles, one of them in two
    // wells (1.2 and 0.8, on average 1). D2: one allele on both
    // chromosomes. D3: one chromosome. D4: of one allele the number is
    // not known, so it is not of the gene. D5: the allele with 3 reads is
    // not considered, and neither are its copies.
    std::fs::write(
        at.join("found.tsv"),
        "well\tdonor\tgene\tallele_name\tsequence\tcount\tcopies\n\
         1\tD1\tG\tG*01\tAAAA\t100\t1.2\n\
         9\tD1\tG\tG*01\tAAAA\t100\t0.8\n\
         1\tD1\tG\tG*02\tAAAG\t90\t0.9\n\
         2\tD2\tG\tG*01\tAAAA\t100\t2.13\n\
         3\tD3\tG\tG*01\tAAAA\t100\t0.98\n\
         4\tD4\tG\tG*01\tAAAA\t100\t1\n\
         4\tD4\tG\tG*02\tAAAG\t90\t\n\
         5\tD5\tG\tG*01\tAAAA\t100\t2\n\
         5\tD5\tG\tG*02\tAAAG\t3\t0.1\n",
    )
    .unwrap();
    quiet(at, &["analyze", "genotype", "found.tsv", "genotypes.tsv"]);
    let rows = by_donor(&at.join("genotypes.tsv"));
    for (donor, genotype, copies) in [
        ("D1", "heterozygous", "1.9"),
        ("D2", "homozygous", "2.1"),
        ("D3", "homozygous", "1.0"),
        ("D4", "heterozygous", ""),
        ("D5", "homozygous", "2.0"),
    ] {
        let row = &rows[donor];
        assert_eq!(
            (row["genotype"].as_str(), row["copies"].as_str()),
            (genotype, copies),
            "{donor}"
        );
    }

    // A table without the number says nothing of it.
    std::fs::write(at.join("plain.tsv"), ROWS).unwrap();
    quiet(
        at,
        &["analyze", "genotype", "plain.tsv", "plain-called.tsv"],
    );
    assert!(!table(at.join("plain-called.tsv")).has_column("copies"));
}

/// V genes of the heavy chain, from the far end to the D genes.
const V: [&str; 8] = [
    "IGHV3-74", "IGHV1-69", "IGHV4-59", "IGHV3-48", "IGHV3-23", "IGHV3-7", "IGHV1-2", "IGHV6-1",
];

#[test]
fn donors_who_lost_the_genes_next_to_the_join_are_named() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Eight donors with one allele of every gene; one of them, in the
    // second table, without the four genes next to the D genes.
    let found = |lost: &[&str]| -> String {
        let mut rows = "donor\tgene\tallele_name\tsequence\tcount\n".to_string();
        for donor in 1..=8 {
            for (i, gene) in V.iter().enumerate() {
                if donor != 3 || !lost.contains(gene) {
                    let bases = "ACGT".repeat(i + 3);
                    rows += &format!("D{donor}\t{gene}\t{gene}*01\t{bases}\t100\n");
                }
            }
        }
        rows
    };
    std::fs::write(at.join("whole.tsv"), found(&[])).unwrap();
    std::fs::write(at.join("lost.tsv"), found(&V[4..])).unwrap();
    std::fs::write(at.join("two.tsv"), found(&V[6..])).unwrap();
    let sign =
        "3 or more genes in a row that other donors have, next to where gene segments are joined";
    for command in ["genotype", "haplotypes"] {
        let said = |input: &str| printed(&run(at, &["analyze", command, input, "result.tsv"]));
        for input in ["whole.tsv", "two.tsv"] {
            assert!(!said(input).contains(sign), "{command} {input}");
        }
        let said = said("lost.tsv");
        let wanted =
            format!("warning: 1 donor lacks {sign}: IGHV genes in 1 donor, at most the 4 from IGHV6-1 to IGHV3-23. This is what is left of a locus in B cells");
        assert!(said.contains(&wanted), "{command}:\n{said}");
        std::fs::remove_file(at.join("result.tsv")).unwrap();
    }
}

#[test]
fn an_allele_that_is_with_another_in_every_donor_is_no_allele_of_the_gene() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Forty donors with two alleles of the gene G as they are inherited (a
    // quarter with each alone, half with both). In the second table a
    // sequence of another gene goes under the name of G in all of them.
    let found = |other: bool| -> String {
        let mut rows = "donor\tgene\tallele_name\tsequence\tcount\n".to_string();
        for donor in 0..40 {
            let mut carried = match donor % 4 {
                0 => vec![("G*01", "AAAA")],
                1 => vec![("G*02", "AAAC")],
                _ => vec![("G*01", "AAAA"), ("G*02", "AAAC")],
            };
            if other {
                carried.push(("G*01_S1234", "AAAG"));
            }
            for (name, bases) in carried {
                rows += &format!("D{donor}\tG\t{name}\t{bases}\t100\n");
            }
        }
        rows
    };
    std::fs::write(at.join("one.tsv"), found(false)).unwrap();
    std::fs::write(at.join("two.tsv"), found(true)).unwrap();
    let said = |input: &str| printed(&run(at, &["analyze", "genotype", input, "result.tsv"]));
    let sign = "more often than one allele on each chromosome brings about";
    assert!(!said("one.tsv").contains(sign));
    let said = said("two.tsv");
    assert!(
        said.contains(&format!("warning: 1 gene has two alleles in the same donors {sign}: G*01 and G*01_S1234 (30 of the 30 donors with the rarer one have both). ")),
        "{said}"
    );
}
