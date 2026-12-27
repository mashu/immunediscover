//! End-to-end runs of the command-line program on a small synthetic plate.
//!
//! Nothing here comes from real samples: genes, alleles, donors and reads
//! are generated from a fixed seed. The plate is small enough for the whole
//! file to run in a few seconds.
//!
//! `discover alleles` assigns the reads with its built-in aligner; that is
//! tested everywhere. `--assign-with blast` needs BLAST+: without `blastn`
//! on the `PATH` those parts are skipped, unless
//! `IMMUNEDISCOVER_REQUIRE_BLAST` is set (as in CI), in which case a
//! missing `blastn` fails the test.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use immunediscover::frame::Frame;

mod common;
use common::*;

#[test]
fn every_read_goes_to_its_donor() {
    let (dir, plate) = demultiplexed();
    let demux = table(dir.path().join("demux.tsv.gz"));
    assert_eq!(demux.nrows(), plate.reads.len());
    let mut of_donor: BTreeMap<String, usize> = BTreeMap::new();
    for donor in column(&demux, "donor") {
        *of_donor.entry(donor).or_default() += 1;
    }
    assert_eq!(of_donor.len(), DONORS);
    let per_donor = plate.reads.len() / DONORS;
    assert!(of_donor.values().all(|n| *n == per_donor), "{of_donor:?}");
    // Wells are numbered by the rows of the index sheet.
    let wells: BTreeSet<String> = column(&demux, "well").into_iter().collect();
    assert_eq!(wells.len(), DONORS);
    // Every read carries a pair of indices: no file of unassigned reads.
    assert!(!dir.path().join("demux.tsv.unassigned.fastq.gz").exists());
}

/// The table of the wells says, for every well with reads, its donor and
/// the two indices of its row of the sheet.
#[test]
fn the_table_of_the_wells_names_the_donor_and_the_two_indices() {
    let (dir, _) = demultiplexed();
    let sheet = table(dir.path().join("indices.tsv"));
    let wells = table(dir.path().join("demux.tsv.wells.tsv"));
    assert_eq!(
        wells.names(),
        immunediscover::commands::preprocess::demultiplex::WELL_COLUMNS
    );
    assert!(wells.nrows() > 0);
    let reads = table(dir.path().join("demux.tsv.gz"));
    let read_wells = column(&reads, "well");
    for (row, well) in column(&wells, "well").iter().enumerate() {
        let at: usize = well.parse::<usize>().unwrap() - 1;
        for name in ["donor", "forward_index", "reverse_index"] {
            assert_eq!(column(&wells, name)[row], column(&sheet, name)[at]);
        }
        let count = read_wells.iter().filter(|w| *w == well).count();
        assert_eq!(column(&wells, "count")[row], count.to_string());
    }
}

/// A row of the sheet without indices is a well that is not used: it
/// keeps its place, so the wells after it keep their numbers, and takes
/// no read.
#[test]
fn a_row_without_indices_keeps_its_place_and_takes_no_read() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let sheet = std::fs::read_to_string(dir.path().join("indices.tsv")).unwrap();
    let mut lines: Vec<String> = sheet.lines().map(str::to_string).collect();
    lines[1] = "\t\tnot-used".to_string();
    std::fs::write(dir.path().join("with-gap.tsv"), lines.join("\n") + "\n").unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "with-gap.tsv",
            "gap.tsv",
        ],
    ));
    assert!(
        said.contains("1 row of the index sheet lacks an index"),
        "{said}"
    );
    let all = table(demultiplexed_table(&dir));
    let gap = table(dir.path().join("gap.tsv.gz"));
    let wells = |frame: &Frame| -> BTreeSet<String> { column(frame, "well").into_iter().collect() };
    let mut expected = wells(&all);
    assert!(expected.remove("1"));
    assert_eq!(wells(&gap), expected);
    assert!(!column(&gap, "donor").contains(&"not-used".to_string()));
    let per_well = table(dir.path().join("gap.tsv.wells.tsv"));
    assert!(!column(&per_well, "well").contains(&"1".to_string()));
}

/// A plate whose library was made twice gives two files of reads. With
/// one index sheet they are split into donors together, into one table.
#[test]
fn several_files_of_reads_of_a_plate_give_one_table() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    // The reads of the plate in two files: every third read in the
    // second, as from a second library.
    let text = std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let (mut first, mut second) = (String::new(), String::new());
    for (number, record) in lines.chunks(4).enumerate() {
        let file = if number % 3 == 2 {
            &mut second
        } else {
            &mut first
        };
        file.push_str(&(record.join("\n") + "\n"));
    }
    std::fs::write(dir.path().join("first.fastq"), &first).unwrap();
    std::fs::write(dir.path().join("second.fastq"), &second).unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "first.fastq",
            "indices.tsv",
            "both.tsv",
            "--more-reads",
            "second.fastq",
        ],
    ));
    assert!(
        said.contains("2 files of reads with one index sheet: their reads go into one table"),
        "{said}"
    );
    // What each file gave is said: a library that failed shows here.
    assert!(
        said.contains("- first.fastq: ") && said.contains("- second.fastq: "),
        "{said}"
    );

    // The same reads as from the one file, those of the first file first.
    let whole = table(demultiplexed_table(&dir));
    let both = table(dir.path().join("both.tsv.gz"));
    assert_eq!(both.names(), whole.names());
    assert_eq!(both.nrows(), whole.nrows());
    let rows = |frame: &Frame| -> BTreeSet<Vec<String>> {
        let columns: Vec<Vec<String>> = frame.names().iter().map(|n| column(frame, n)).collect();
        (0..frame.nrows())
            .map(|row| columns.iter().map(|c| c[row].clone()).collect())
            .collect()
    };
    assert_eq!(rows(&both), rows(&whole));
    let second_names: BTreeSet<String> = fastq_reads(&second).into_iter().map(|r| r.0).collect();
    let names = column(&both, "name");
    let first_of_second = names
        .iter()
        .position(|name| second_names.contains(name))
        .unwrap();
    assert!(names[first_of_second..]
        .iter()
        .all(|name| second_names.contains(name)));
    // The wells are counted over both files.
    let per_well = |name: &str| {
        let wells = table(dir.path().join(name));
        (column(&wells, "well"), column(&wells, "count"))
    };
    assert_eq!(
        per_well("both.tsv.wells.tsv"),
        per_well("reference.tsv.wells.tsv")
    );
    // The reads without indices of both files are in one file.
    let unassigned = |name: &str| -> BTreeSet<String> {
        fastq_reads(&unpacked(dir.path(), name))
            .into_iter()
            .map(|read| read.0)
            .collect()
    };
    let of_one = dir.path().join("reference.tsv.unassigned.fastq.gz");
    let of_both = dir.path().join("both.tsv.unassigned.fastq.gz");
    assert_eq!(of_both.is_file(), of_one.is_file());
    if of_one.is_file() {
        assert_eq!(
            unassigned("both.tsv.unassigned.fastq.gz"),
            unassigned("reference.tsv.unassigned.fastq.gz")
        );
    }

    // Files with and without qualities cannot be read together.
    let fasta: String = fastq_reads(&second)
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("second.fasta"), fasta).unwrap();
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .current_dir(dir.path())
        .args([
            "preprocess",
            "demultiplex",
            "first.fastq",
            "indices.tsv",
            "mixed.tsv",
            "--more-reads",
            "second.fasta",
        ])
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(
        printed(&refused).contains("are of different kinds"),
        "{}",
        printed(&refused)
    );
}

/// Reads of a FASTQ text, as (name, bases).
fn fastq_reads(text: &str) -> Vec<(String, String)> {
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|record| (record[0][1..].to_string(), record[1].to_string()))
        .collect()
}

/// Reads of a library with an array index: 2 bases, the array index, 24
/// bases, and then the read as the index sheet describes it.
#[test]
fn an_array_index_before_the_forward_index_is_asked_for_and_found() {
    const ARRAY_INDEX: &str = "TTGACCA";
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let spacer = "ACGTTGCAAGGCTTAACCGGTACC"; // 24 bases
    let mut text = String::new();
    for (i, (name, bases)) in reads.iter().enumerate() {
        // Every tenth read carries the array index one base too late, and
        // every tenth another array index: these are not of this array.
        let lead = match i % 10 {
            0 => format!("GTA{ARRAY_INDEX}{}", &spacer[1..]),
            1 => format!("GTCCAGTTA{spacer}"),
            _ => format!("GT{ARRAY_INDEX}{spacer}"),
        };
        let read = format!("{lead}{bases}");
        text.push_str(&format!("@{name}\n{read}\n+\n{}\n", "I".repeat(read.len())));
    }
    std::fs::write(dir.path().join("array.fastq"), text).unwrap();
    let demultiplex = |output: &str, options: &[&str]| -> (Frame, String) {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            "array.fastq",
            "indices.tsv",
            output,
        ];
        arguments.extend(options);
        let said = printed(&run(dir.path(), &arguments));
        (table(dir.path().join(format!("{output}.gz"))), said)
    };

    let (with_array, _) = demultiplex("array.tsv", &["--forward-array-index", ARRAY_INDEX]);
    let expected: Vec<&(String, String)> = reads
        .iter()
        .enumerate()
        .filter(|(i, _)| i % 10 > 1)
        .map(|(_, read)| read)
        .collect();
    assert_eq!(with_array.nrows(), expected.len());
    let plain = table(demultiplexed_table(&dir));
    let donor_of: std::collections::HashMap<String, String> = column(&plain, "name")
        .into_iter()
        .zip(column(&plain, "donor"))
        .collect();
    let names = column(&with_array, "name");
    let donors = column(&with_array, "donor");
    let sequences = column(&with_array, "genomic_sequence");
    for (row, (name, bases)) in expected.iter().enumerate() {
        assert_eq!(&names[row], name);
        assert_eq!(donors[row], donor_of[name.as_str()], "donor of {name}");
        // The read is kept whole, with what stands before the index.
        assert!(sequences[row].ends_with(bases.as_str()));
        assert_eq!(
            sequences[row].len(),
            bases.len() + 2 + ARRAY_INDEX.len() + 24
        );
    }

    // Without the option the reads do not start with a forward index, and
    // with another array index none is of that array.
    let (without, said) = demultiplex("plain.tsv", &[]);
    assert_eq!(without.nrows(), 0);
    assert!(
        said.contains("warning: No read was given to a donor."),
        "{said}"
    );
    // Fewer than half of the reads in the table is worth a warning, and
    // the table of what became of them says the same.
    assert!(
        said.contains("warning: Only 0 % of the reads were given to a donor."),
        "{said}"
    );
    let became = std::fs::read_to_string(dir.path().join("plain.tsv.reads.tsv")).unwrap();
    assert!(
        became.starts_with("outcome\treads\tshare\ngiven to a donor\t0\t0.0\nno pair of indices\t"),
        "{became}"
    );
    let (other, _) = demultiplex("other.tsv", &["--forward-array-index", "CCAGTTA"]);
    assert_eq!(other.nrows(), reads.len() / 10);

    // `--forward-array-index` alone (and `auto`) pick the most common ARRAY.
    for (label, options) in [
        ("flag", &["--forward-array-index"][..]),
        ("auto", &["--forward-array-index", "auto"][..]),
    ] {
        let (auto, said) = demultiplex(&format!("{label}.tsv"), options);
        assert_eq!(auto.nrows(), expected.len(), "{said}");
        assert!(
            said.contains(&format!(
                "The forward array index of most reads is {ARRAY_INDEX}, and it is used"
            )),
            "{said}"
        );
        assert!(
            said.contains("Array index counts"),
            "expected a chart of the top array indices, got: {said}"
        );
        assert!(
            said.contains(&format!("  1. {ARRAY_INDEX}  "))
                && said.contains(" reads (80.0 %)")
                && said.contains(" reads (10.0 %)"),
            "{said}"
        );
        // What was found is written beside the result: the array indices
        // of the reads (the one that stands a base too late is read as
        // another), the common one marked as used.
        let found = table(dir.path().join(format!("{label}.tsv.array-indices.tsv")));
        assert_eq!(
            column(&found, "array_index"),
            [ARRAY_INDEX, "ATTGACC", "CCAGTTA", "none"]
        );
        assert_eq!(column(&found, "used"), ["yes", "no", "no", "no"]);
        assert_eq!(column(&found, "share")[0], "0.8");
        assert_eq!(column(&found, "reads")[3], "0");
    }
    // A run that does not detect leaves no such table behind.
    assert!(!dir.path().join("array.tsv.array-indices.tsv").exists());

    // On reads without an array index, `auto` finds that there is none
    // and gives every read to its donor, as without the option.
    let said = printed(&run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "none.tsv",
            "--forward-array-index",
            "auto",
        ],
    ));
    assert!(said.contains("The reads have no array index"), "{said}");
    assert_eq!(table(dir.path().join("none.tsv.gz")).nrows(), plain.nrows());
    let found = table(dir.path().join("none.tsv.array-indices.tsv"));
    assert_eq!(column(&found, "array_index"), ["none"]);
    assert_eq!(column(&found, "used"), ["yes"]);

    // Two libraries of the plate, one with an array index and one
    // without: `auto` finds out for each file, and the table of what was
    // found says which file a row is of. The reads of the second library
    // have names of their own.
    std::fs::create_dir(dir.path().join("second")).unwrap();
    let renamed: String = std::fs::read_to_string(dir.path().join("plate.fastq"))
        .unwrap()
        .lines()
        .enumerate()
        .map(|(at, line)| match at % 4 {
            0 => format!("@second_{}\n", &line[1..]),
            _ => format!("{line}\n"),
        })
        .collect();
    std::fs::write(dir.path().join("second").join("plate.fastq"), renamed).unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "array.fastq",
            "indices.tsv",
            "two.tsv",
            "--forward-array-index",
            "auto",
            "--more-reads",
            "second/plate.fastq",
        ],
    ));
    assert!(
        said.contains("The array indices of array.fastq:")
            && said.contains("The array indices of plate.fastq:"),
        "{said}"
    );
    assert_eq!(
        table(dir.path().join("two.tsv.gz")).nrows(),
        expected.len() + plain.nrows()
    );
    let found = table(dir.path().join("two.tsv.array-indices.tsv"));
    assert_eq!(found.names()[0], "file");
    let used: Vec<(String, String)> = (0..found.nrows())
        .filter(|&row| column(&found, "used")[row] == "yes")
        .map(|row| {
            (
                column(&found, "file")[row].clone(),
                column(&found, "array_index")[row].clone(),
            )
        })
        .collect();
    assert_eq!(
        used,
        [
            ("array.fastq".to_string(), ARRAY_INDEX.to_string()),
            ("plate.fastq".to_string(), "none".to_string())
        ]
    );
}

/// The plate of `dir` demultiplexed as it is, for comparison.
fn demultiplexed_table(dir: &tempfile::TempDir) -> PathBuf {
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "reference.tsv",
        ],
    );
    dir.path().join("reference.tsv.gz")
}

#[test]
fn expected_errors_are_a_column_and_can_limit_the_reads() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    // Qualities by read: all Q 40; or the last 30 bases Q 10 (3 expected
    // errors more); or the last 10 bases Q 20 (0.1 more).
    let quality = |i: usize, length: usize| -> String {
        let (poor, mark) = match i % 3 {
            0 => (0, 'I'),
            1 => (30, '+'),
            _ => (10, '5'),
        };
        format!(
            "{}{}",
            "I".repeat(length - poor),
            mark.to_string().repeat(poor)
        )
    };
    let expected = |i: usize, length: usize| -> f64 {
        let (poor, p) = match i % 3 {
            0 => (0, 0.0),
            1 => (30, 0.1),
            _ => (10, 0.01),
        };
        (length - poor) as f64 * 1e-4 + poor as f64 * p
    };
    let text: String = reads
        .iter()
        .enumerate()
        .map(|(i, (name, bases))| format!("@{name}\n{bases}\n+\n{}\n", quality(i, bases.len())))
        .collect();
    std::fs::write(dir.path().join("graded.fastq"), text).unwrap();

    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "graded.tsv",
        ],
    );
    let graded = table(dir.path().join("graded.tsv.gz"));
    assert_eq!(graded.nrows(), reads.len());
    let errors = column(&graded, "expected_errors");
    for (i, (_, bases)) in reads.iter().enumerate() {
        let got: f64 = errors[i].parse().unwrap();
        assert!(
            (got - expected(i, bases.len())).abs() < 6e-5,
            "read {i}: {got} for {}",
            expected(i, bases.len())
        );
    }

    // At most one expected error: the reads with the poor end are left
    // out, and the report says how many.
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "good.tsv",
            "--max-expected-errors",
            "1",
        ],
    );
    let said = printed(&output);
    let good = table(dir.path().join("good.tsv.gz"));
    let left_out = reads.len() / 3;
    assert_eq!(good.nrows(), reads.len() - left_out);
    assert!(
        said.contains("carry a pair of indices but have more than 1 expected errors (--max-expected-errors) and are left out"),
        "{said}"
    );
    assert!(column(&good, "expected_errors")
        .iter()
        .all(|e| e.parse::<f64>().unwrap() <= 1.0));

    // The table with the new column is read by the next steps as before.
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "good.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    assert!(table(dir.path().join("exact.tsv.gz")).nrows() > 0);

    // Reads without qualities and without the number in their names have
    // an empty column, and cannot be limited by it.
    let fasta: String = reads
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("plain.fasta"), fasta).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plain.fasta",
            "indices.tsv",
            "plain.tsv",
        ],
    );
    let plain = table(dir.path().join("plain.tsv.gz"));
    assert!(column(&plain, "expected_errors")
        .iter()
        .all(String::is_empty));
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "preprocess",
            "demultiplex",
            "plain.fasta",
            "indices.tsv",
            "refused.tsv",
            "--max-expected-errors",
            "1",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(
        printed(&refused).contains("--max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name"),
        "{}",
        printed(&refused)
    );

    // With the number in the names (as usearch and merge-pairs write it)
    // it is taken from there.
    let annotated: String = reads
        .iter()
        .enumerate()
        .map(|(i, (name, bases))| {
            format!(
                ">{name};ee={};\n{bases}\n",
                if i % 2 == 0 { "0.25" } else { "2.5" }
            )
        })
        .collect();
    std::fs::write(dir.path().join("annotated.fasta"), annotated).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "annotated.fasta",
            "indices.tsv",
            "annotated.tsv",
            "--max-expected-errors",
            "1",
        ],
    );
    let annotated = table(dir.path().join("annotated.tsv.gz"));
    assert_eq!(annotated.nrows(), reads.len() / 2);
    assert!(column(&annotated, "expected_errors")
        .iter()
        .all(|e| e == "0.25"));
}

/// The expected errors of the reads follow them into the tables of
/// alleles: here every donor is read with its own quality, so that every
/// row of a donor must show that donor's value.
#[test]
fn the_expected_errors_of_its_reads_stand_with_every_allele() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let plain = table(demultiplexed_table(&dir));
    let donor_of: std::collections::HashMap<String, String> = column(&plain, "name")
        .into_iter()
        .zip(column(&plain, "donor"))
        .collect();
    // Donor D01 is read well throughout; D02 has 10 bases of Q 10 at the
    // end of every read (1 expected error), D03 has 20, and so on.
    let number_of = |donor: &str| -> usize { donor[1..].parse::<usize>().unwrap() - 1 };
    let text: String = reads
        .iter()
        .map(|(name, bases)| {
            let poor = 10 * number_of(&donor_of[name]);
            format!(
                "@{name}\n{bases}\n+\n{}{}\n",
                "I".repeat(bases.len() - poor),
                "+".repeat(poor)
            )
        })
        .collect();
    std::fs::write(dir.path().join("graded.fastq"), text).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "graded.tsv",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "graded.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "graded.tsv.gz",
            "db.fasta",
            "novel.tsv",
            "-g",
            "V",
        ],
    );

    for (name, with_novel) in [("exact.tsv.gz", false), ("novel.tsv.gz", true)] {
        let result = table(dir.path().join(name));
        assert!(result.nrows() > 0);
        // The two columns close the table.
        let names = result.names();
        assert_eq!(
            names[names.len() - 2..],
            ["expected_errors_mean", "expected_errors_median"],
            "{name}"
        );
        let donors = column(&result, "donor");
        let means = column(&result, "expected_errors_mean");
        let medians = column(&result, "expected_errors_median");
        for row in 0..result.nrows() {
            let wanted = number_of(&donors[row]) as f64;
            for value in [&means[row], &medians[row]] {
                let value: f64 = value.parse().unwrap();
                // The good bases add a few hundredths.
                assert!(
                    value >= wanted && value < wanted + 0.06,
                    "{name}, row {row} of {}: {value}",
                    donors[row]
                );
            }
        }
        if with_novel {
            // Sequences that are not in the database have them as well.
            let alleles = column(&result, "allele_name");
            assert!(alleles.iter().any(|allele| allele.contains("_S")));
        }
    }

    // A reads table without the column (made by hand, or by an earlier
    // version) gives empty columns, and the same alleles.
    run(
        dir.path(),
        &[
            "table",
            "select",
            "graded.tsv.gz",
            "bare.tsv",
            "-c",
            "well,donor,name,genomic_sequence",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "bare.tsv.gz",
            "db.fasta",
            "bare_exact.tsv",
            "-g",
            "V",
        ],
    );
    let with = table(dir.path().join("exact.tsv.gz"));
    let without = table(dir.path().join("bare_exact.tsv.gz"));
    assert_eq!(with.nrows(), without.nrows());
    assert_eq!(
        column(&with, "allele_name"),
        column(&without, "allele_name")
    );
    assert_eq!(column(&with, "count"), column(&without, "count"));
    for name in ["expected_errors_mean", "expected_errors_median"] {
        assert!(
            column(&without, name).iter().all(String::is_empty),
            "{name}"
        );
    }
}

/// What two commands say about the same allele in the same donor is the
/// same number under the same name, and their tables are laid out alike.
#[test]
fn commands_agree_on_the_columns_they_share() {
    let (dir, _) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "alleles.tsv",
            "-g",
            "V",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let alleles = table(dir.path().join("alleles.tsv.gz"));

    // The same order of the kinds of columns: identity, counts, the
    // command's own, plate, evidence, read quality.
    let position = |frame: &Frame, name: &str| {
        frame
            .names()
            .iter()
            .position(|n| n == name)
            .unwrap_or_else(|| panic!("{name} is missing"))
    };
    for frame in [&exact, &alleles] {
        let order: Vec<usize> = [
            "well",
            "donor",
            "gene",
            "allele_name",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "flank_index",
            "gene_count",
            "allele_share_of_gene",
            "copies",
            "carriers",
            "expected_errors_mean",
            "expected_errors_median",
        ]
        .iter()
        .map(|name| position(frame, name))
        .collect();
        assert!(order.windows(2).all(|pair| pair[0] < pair[1]), "{order:?}");
        assert_eq!(*order.last().unwrap(), frame.ncols() - 1);
    }
    // Only the command that sees sequences outside the database can say
    // how they relate to it and how likely an artifact is.
    for name in ["nearest_allele", "db_distance", "evidence", "relation"] {
        assert!(
            alleles.has_column(name) && !exact.has_column(name),
            "{name}"
        );
    }

    // Every known allele of every donor: the same numbers in both tables.
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "donor")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_alleles: std::collections::HashMap<(String, String), usize> = key(&alleles)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    let mut compared = 0;
    for (row, donor_and_allele) in key(&exact).into_iter().enumerate() {
        let other = rows_of_alleles[&donor_and_allele];
        for name in [
            "gene",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "copies",
            "donors_seen",
            "carriers",
            "segregates",
            "expected_errors_mean",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&exact, name)[row],
                column(&alleles, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
        compared += 1;
    }
    assert!(compared > 20, "{compared} alleles compared");
}

/// The heptamer search keeps the donors and writes the same kind of
/// table as the other commands, with the same numbers where they share a
/// column.
#[test]
fn the_heptamer_search_reports_per_donor_with_the_shared_columns() {
    let (dir, _) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "heptamer",
            "demux.tsv.gz",
            "db.fasta",
            "hits.tsv",
            "summary.tsv",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let summary = table(dir.path().join("summary.tsv"));
    let hits = table(dir.path().join("hits.tsv.gz"));
    for name in ["well", "donor", "nearest_allele", "sequence", "heptamer"] {
        assert!(hits.has_column(name), "{name} in the table of reads");
    }
    // One row per donor and allele, as in the exact search.
    assert_eq!(summary.nrows(), exact.nrows());
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "donor")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_exact: std::collections::HashMap<(String, String), usize> = key(&exact)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    for (row, donor_and_allele) in key(&summary).into_iter().enumerate() {
        let other = rows_of_exact[&donor_and_allele];
        for name in [
            "well",
            "gene",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "heptamer",
            "gene_count",
            "copies",
            "donors_seen",
            "carriers",
            "segregates",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&summary, name)[row],
                column(&exact, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
    }
    // Every allele ends as the database says: nothing is new here.
    assert!(column(&summary, "db_distance").iter().all(|d| d == "0"));
    assert_eq!(
        column(&summary, "allele_name"),
        column(&summary, "nearest_allele")
    );
    assert!(column(&summary, "ratio_within_allele")
        .iter()
        .all(|r| r == "1.0"));

    // A threshold named as elsewhere acts as elsewhere: no sequence has
    // more reads than the best of its gene.
    run(
        dir.path(),
        &[
            "search",
            "heptamer",
            "demux.tsv.gz",
            "db.fasta",
            "hits2.tsv",
            "none.tsv",
            "--min-count",
            "100000",
        ],
    );
    assert_eq!(
        std::fs::read_to_string(dir.path().join("none.tsv"))
            .unwrap()
            .lines()
            .count(),
        1
    );
}

/// D genes between their recombination signals, in a reads table written
/// by hand: twelve donors with three known D genes each, four of them
/// with a D gene that is not in the database.
#[test]
fn d_genes_are_reported_in_the_table_every_command_writes() {
    let dir = tempfile::tempdir().unwrap();
    let before = "GGTTTTTGTACTGATCGATCACACTGTG";
    let after = "CACAGTGTTGACCGATGACACAAAAACC";
    let known = [
        ("IGHD1-1*01", "GGTATAGTGGGAGCTAC"),
        ("IGHD2-2*01", "AGGATATTGTAGTGGTGGTAGC"),
        ("IGHD3-3*01", "GTATTACTATGGTTCGGGGAGTTATTATAAC"),
    ];
    let unknown = "GGTATAGTGGGAGGTAC"; // one base from IGHD1-1*01
    let database: String = known
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("d.fasta"), database).unwrap();
    let mut reads = String::from("well\tdonor\tname\tgenomic_sequence\texpected_errors\n");
    let mut number = 0;
    let mut add = |donor: usize, gene: &str, expected_errors: f64| {
        for _ in 0..30 {
            number += 1;
            reads.push_str(&format!(
                "{donor}\tD{donor:02}\tr{number}\tTTTTTTCCCCCCGGGGGG{before}{gene}{after}AAACCCGGGTTTAAA\t{expected_errors}\n"
            ));
        }
    };
    for donor in 1..=12 {
        for (_, gene) in known {
            add(donor, gene, 0.25);
        }
        if donor <= 4 {
            add(donor, unknown, 0.75);
        }
    }
    std::fs::write(dir.path().join("reads.tsv"), reads).unwrap();

    run(
        dir.path(),
        &["discover", "dgenes", "reads.tsv", "d.fasta", "d.tsv"],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "d.fasta",
            "exact.tsv",
            "-g",
            "D",
        ],
    );
    let found = table(dir.path().join("d.tsv.gz"));
    let exact = table(dir.path().join("exact.tsv.gz"));
    assert_eq!(found.nrows(), 12 * 3 + 4);

    // The table starts and ends like every table of sequences, and says
    // "in the database" by the distance, not by columns of its own.
    let names = found.names();
    assert_eq!(
        names[..10],
        [
            "well",
            "donor",
            "gene",
            "allele_name",
            "nearest_allele",
            "sequence",
            "db_distance",
            "db_differences",
            "named_after_differences",
            "count"
        ]
    );
    assert_eq!(
        names[names.len() - 2..],
        ["expected_errors_mean", "expected_errors_median"]
    );
    for name in [
        "signal_log_odds",
        "placement_doubt",
        "pre_heptamer",
        "gene_count",
        "copies",
        "evidence",
        "relation",
        "donors_seen",
        "carriers",
        "segregates",
    ] {
        assert!(found.has_column(name), "{name}");
    }
    for gone in [
        "isin_db",
        "db_name",
        "nearest_db",
        "nearest_db_dist",
        "posterior_prob",
        "confidence",
    ] {
        assert!(!found.has_column(gone), "{gone}");
    }

    // The D gene that is not in the database: named after its nearest
    // allele, one difference away, in four donors, read less well.
    let alleles = column(&found, "allele_name");
    let new_rows: Vec<usize> = (0..found.nrows())
        .filter(|&row| alleles[row].contains("_S"))
        .collect();
    assert_eq!(new_rows.len(), 4);
    for &row in &new_rows {
        assert!(alleles[row].starts_with("IGHD1-1*01_S"), "{}", alleles[row]);
        assert_eq!(column(&found, "nearest_allele")[row], "IGHD1-1*01");
        assert_eq!(column(&found, "sequence")[row], unknown);
        assert_eq!(column(&found, "db_distance")[row], "1");
        // The one base, with its place in the nearest allele.
        assert_eq!(column(&found, "db_differences")[row], "14C>G");
        assert_eq!(column(&found, "count")[row], "30");
        assert_eq!(column(&found, "donors_seen")[row], "4");
        assert_eq!(column(&found, "segregates")[row], "true");
        assert_eq!(column(&found, "expected_errors_median")[row], "0.75");
    }
    // Of every row the signals fit far better than random bases, also
    // those of the gene the model has not seen; and where the gene lies
    // is hardly in doubt, which is written as what it is, not as nothing.
    for row in 0..found.nrows() {
        let odds: f64 = column(&found, "signal_log_odds")[row].parse().unwrap();
        let doubt: f64 = column(&found, "placement_doubt")[row].parse().unwrap();
        assert!(odds > 5.0, "{odds}");
        assert!(doubt > 0.0 && doubt < 1e-6, "{doubt}");
    }

    // For the known D genes the columns shared with `search exact` hold
    // the same numbers.
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "donor")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_found: std::collections::HashMap<(String, String), usize> = key(&found)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    assert_eq!(exact.nrows(), 36);
    for (row, donor_and_allele) in key(&exact).into_iter().enumerate() {
        let other = rows_of_found[&donor_and_allele];
        for name in [
            "gene",
            "sequence",
            "count",
            "copies",
            "donors_seen",
            "carriers",
            "segregates",
            "expected_errors_mean",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&exact, name)[row],
                column(&found, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
    }
}

/// Which D sequence a read shows, and whether that sequence is new, is
/// decided by the bases between the two heptamers. The signals serve to
/// find them: a gene between signals that differ from the usual ones, or
/// with a misread base in a signal, is the same gene.
#[test]
fn a_d_gene_is_told_by_its_bases_not_by_its_signals() {
    let dir = tempfile::tempdir().unwrap();
    let before = "GGTTTTTGTACTGATCGATCACACTGTG";
    let after = "CACAGTGTTGACCGATGACACAAAAACC";
    // One base of the heptamer changed, on either side.
    let other_before = "GGTTTTTGTACTGATCGATCACATTGTG";
    let other_after = "CACAATGTTGACCGATGACACAAAAACC";
    let known = [
        ("IGHD1-1*01", "GGTATAGTGGGAGCTAC"),
        ("IGHD2-2*01", "AGGATATTGTAGTGGTGGTAGC"),
        ("IGHD3-3*01", "GTATTACTATGGTTCGGGGAGTTATTATAAC"),
    ];
    let unknown = "GGTATAGTGGGAGGTAC"; // one base from IGHD1-1*01
    let database: String = known
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("d.fasta"), database).unwrap();
    let mut reads = String::from("well\tdonor\tname\tgenomic_sequence\n");
    let mut number = 0;
    let mut add = |donor: usize, before: &str, gene: &str, after: &str, count: usize| {
        for _ in 0..count {
            number += 1;
            reads.push_str(&format!(
                "{donor}\tD{donor:02}\tr{number}\tTTTTTTCCCCCCGGGGGG{before}{gene}{after}AAACCCGGGTTTAAA\n"
            ));
        }
    };
    for donor in 1..=12 {
        for (name, gene) in known {
            match (donor, name) {
                // A third of the reads of this gene show another heptamer
                // before it; the first read of the donor is one of them.
                (1, "IGHD1-1*01") => {
                    add(donor, other_before, gene, after, 10);
                    add(donor, before, gene, after, 20);
                }
                // Too few reads to teach the model, all between a
                // heptamer it has not seen.
                (2, "IGHD2-2*01") => add(donor, before, gene, other_after, 9),
                _ => add(donor, before, gene, after, 30),
            }
        }
    }
    // The sequence that is not in the database, between the usual
    // signals in one donor and between another heptamer in the next.
    add(3, before, unknown, after, 30);
    add(4, before, unknown, other_after, 30);
    std::fs::write(dir.path().join("reads.tsv"), reads).unwrap();

    run(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "d.fasta",
            "d.tsv",
            "--min-count",
            "5",
        ],
    );
    let found = table(dir.path().join("d.tsv.gz"));
    let of = |name: &str| column(&found, name);
    let row_of = |donor: &str, sequence: &str| -> usize {
        let rows: Vec<usize> = (0..found.nrows())
            .filter(|&row| of("donor")[row] == donor && of("sequence")[row] == sequence)
            .collect();
        assert_eq!(rows.len(), 1, "{donor} {sequence}");
        rows[0]
    };
    // Every gene of every donor is one row, whatever stands around it.
    assert_eq!(found.nrows(), 12 * 3 + 2);

    // Reads of one gene between two heptamers are counted together, and
    // the row shows the heptamer most of them have, not that of the
    // first read.
    let mixed = row_of("D01", known[0].1);
    assert_eq!(of("allele_name")[mixed], "IGHD1-1*01");
    assert_eq!(of("count")[mixed], "30");
    assert_eq!(of("pre_heptamer")[mixed], "CACTGTG");

    // A known allele between a heptamer the model has not seen is that
    // known allele: found, and not new.
    let unusual = row_of("D02", known[1].1);
    assert_eq!(of("allele_name")[unusual], "IGHD2-2*01");
    assert_eq!(of("db_distance")[unusual], "0");
    assert_eq!(of("count")[unusual], "9");
    assert_eq!(of("post_heptamer")[unusual], "CACAATG");
    let probability: f64 = of("heptamer_prob_post")[unusual].parse().unwrap();
    assert!(probability < 0.05, "{probability}");
    let odds: f64 = of("signal_log_odds")[unusual].parse().unwrap();
    assert!(odds > 3.0, "{odds}");

    // The new sequence has one name, made from its own bases, between
    // either heptamer; nothing else is new.
    let (usual, other) = (row_of("D03", unknown), row_of("D04", unknown));
    assert!(of("allele_name")[usual].starts_with("IGHD1-1*01_S"));
    assert_eq!(of("allele_name")[usual], of("allele_name")[other]);
    assert_eq!(of("post_heptamer")[usual], "CACAGTG");
    assert_eq!(of("post_heptamer")[other], "CACAATG");
    assert_eq!(of("db_distance")[other], "1");
    let new = of("allele_name")
        .iter()
        .filter(|name| name.contains("_S"))
        .count();
    assert_eq!(new, 2);

    // Held to a probability of its own, the unseen heptamer costs the
    // known allele of the second donor its row.
    run(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "d.fasta",
            "strict.tsv",
            "--min-count",
            "5",
            "--min-heptamer-prob-post",
            "0.05",
        ],
    );
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert!(!(0..strict.nrows()).any(|row| {
        column(&strict, "donor")[row] == "D02" && column(&strict, "sequence")[row] == known[1].1
    }));
}

/// Genomic DNA has one allele of a gene on a chromosome and a read is
/// made from one chromosome, without somatic mutations: the plate the
/// tests run on has to be so.
#[test]
fn every_read_of_the_plate_is_one_allele_of_one_chromosome() {
    let plate = Plate::generate();
    let mut of_copy = std::collections::BTreeMap::new();
    let mut with_an_error = 0;
    for read in &plate.reads {
        let donor = (plate.indices.iter())
            .position(|(forward, reverse, _)| read.starts_with(forward) && read.ends_with(reverse))
            .expect("a read of a donor");
        let mut alleles: Vec<&String> = plate.genotypes[donor].iter().flatten().collect();
        alleles.sort();
        alleles.dedup();
        let shown: Vec<&&String> = alleles.iter().filter(|a| read.contains(**a)).collect();
        match shown[..] {
            [allele] => *of_copy.entry((donor, (*allele).clone())).or_insert(0) += 1,
            // A read with an error is one base from an allele of its donor.
            [] => {
                let near = alleles.iter().any(|allele| {
                    (0..=read.len() - allele.len()).any(|at| {
                        let bases = &read.as_bytes()[at..at + allele.len()];
                        (bases.iter().zip(allele.bytes()))
                            .filter(|(a, b)| **a != *b)
                            .count()
                            == 1
                    })
                });
                assert!(near, "{read}");
                with_an_error += 1;
            }
            _ => panic!("a read holds {} alleles", shown.len()),
        }
    }
    // As many reads for every chromosome that has the allele.
    for ((donor, allele), reads) in of_copy {
        let copies = plate.genotypes[donor]
            .iter()
            .flatten()
            .filter(|a| **a == allele);
        assert_eq!(reads, READS_PER_COPY * copies.count());
    }
    assert_eq!(with_an_error, 2 * 2 * DONORS * GENES);
}

#[test]
fn reads_without_a_pair_of_indices_are_counted_and_kept() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let fastq = |reads: &[(String, String)]| -> String {
        reads
            .iter()
            .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
            .collect()
    };

    // Thirty reads that are turned around, twenty that are something
    // else, and five that carry their indices but are too short.
    let mut with_strays = reads.clone();
    for (i, (name, bases)) in reads.iter().take(30).enumerate() {
        with_strays.push((format!("turned{i} of {name}"), reverse_complement(bases)));
    }
    for i in 0..20 {
        with_strays.push((format!("stray{i}"), "ACGGTCA".repeat(40 + i)));
    }
    for (i, (_, bases)) in reads.iter().take(5).enumerate() {
        let short = format!("{}{}", &bases[..40], &bases[bases.len() - 40..]);
        with_strays.push((format!("short{i}"), short));
    }
    std::fs::write(dir.path().join("strays.fastq"), fastq(&with_strays)).unwrap();

    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fastq",
            "indices.tsv",
            "strays.tsv",
        ],
    );
    let said = printed(&output);
    assert_eq!((with_strays.len(), reads.len()), (3895, 3840));
    for line in [
        "Of 3,895 reads, 3,870 (99.4 %) were given to a donor".to_string(),
        "  - 30 of these (0.8 %) carry their indices when read from their other end; they were turned round, so that all reads of the table lie one way".to_string(),
        "  - 5 (".to_string(),
        "carry a pair of indices but are shorter than 200 bases (--min-length) and are left out"
            .to_string(),
        "  - 20 (".to_string(),
        "carry no pair of indices of the sheet; they are written to strays.tsv.unassigned.fastq.gz"
            .to_string(),
    ] {
        assert!(said.contains(&line), "missing \"{line}\" in:\n{said}");
    }
    // The table holds the same reads as without the strays, and the
    // thirty that lay the other way, turned round: each is the read it
    // was made from, in the same well.
    let of_strays = table(dir.path().join("strays.tsv.gz"));
    assert_eq!(of_strays.nrows(), reads.len() + 30);
    let [names, bases, wells] =
        ["name", "genomic_sequence", "well"].map(|name| column(&of_strays, name));
    for (i, (_, original)) in reads.iter().take(30).enumerate() {
        let at = names.iter().position(|name| *name == format!("turned{i}"));
        let at = at.expect("the turned read is in the table");
        assert_eq!((&bases[at], &wells[at]), (&bases[i], &wells[i]));
        assert_eq!(&bases[at], original);
    }
    // What became of the reads stands in a table beside it. Most reads
    // were given to a donor, so nothing is said about too few.
    assert_eq!(
        std::fs::read_to_string(dir.path().join("strays.tsv.reads.tsv")).unwrap(),
        "outcome\treads\tshare\ngiven to a donor\t3870\t0.9936\ntoo short\t5\t0.0013\nno pair of indices\t20\t0.0051\n"
    );
    assert!(
        !said.contains("of the reads were given to a donor."),
        "{said}"
    );
    // The file holds the twenty reads, whole and under their names.
    let kept = fastq_reads(&unpacked(dir.path(), "strays.tsv.unassigned.fastq.gz"));
    assert_eq!(kept.len(), 20);
    assert_eq!(kept[..], with_strays[reads.len() + 30..reads.len() + 50]);

    // Reads without qualities are kept as FASTA; the file of the run
    // before, which no longer belongs to the result, is gone.
    let fasta: String = with_strays
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("strays.fasta"), fasta).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fasta",
            "indices.tsv",
            "strays.tsv",
        ],
    );
    assert!(!dir.path().join("strays.tsv.unassigned.fastq.gz").exists());
    let kept = unpacked(dir.path(), "strays.tsv.unassigned.fasta.gz");
    assert_eq!(kept.matches('>').count(), 20);
    assert!(kept.starts_with(">stray0"), "{kept}");

    // On request the reads are only counted.
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fastq",
            "indices.tsv",
            "counted.tsv",
            "--no-unassigned",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("carry no pair of indices of the sheet\n"),
        "{said}"
    );
    assert!(!dir.path().join("counted.tsv.unassigned.fastq.gz").exists());

    // Reads that all lie the other way: the files of the pairs were
    // probably swapped. Turned round they give the table of the plate.
    let turned: Vec<(String, String)> = reads
        .iter()
        .map(|(name, bases)| (name.clone(), reverse_complement(bases)))
        .collect();
    std::fs::write(dir.path().join("turned.fastq"), fastq(&turned)).unwrap();
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "turned.fastq",
            "indices.tsv",
            "turned.tsv",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("Nearly all reads of the run lay the other way: the two files may have been given to `preprocess merge-pairs` in the wrong order"),
        "{said}"
    );
    demultiplexed_table(&dir);
    assert_eq!(
        unpacked(dir.path(), "turned.tsv.gz"),
        unpacked(dir.path(), "reference.tsv.gz")
    );

    // Reads that carry nothing known: the index sheet is the first suspect.
    let unknown: Vec<(String, String)> = (0..40)
        .map(|i| (format!("u{i}"), "ACGGTCA".repeat(40 + i)))
        .collect();
    std::fs::write(dir.path().join("unknown.fastq"), fastq(&unknown)).unwrap();
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "unknown.fastq",
            "indices.tsv",
            "unknown.tsv",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("warning: More than half of the reads carry no pair of indices of the sheet, in either direction. Check the index sequences"),
        "{said}"
    );
}

/// The charts of the run, as they are written where no terminal is: the
/// title and one line of numbers per bar. On a terminal the same numbers
/// are drawn as bars.
#[test]
fn the_charts_show_reads_per_donor_per_gene_and_what_thresholds_leave() {
    let (dir, plate) = demultiplexed();
    let per_donor = plate.reads.len() / DONORS;

    let demultiplex = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "again.tsv",
        ],
    );
    let said = String::from_utf8_lossy(&demultiplex.stderr).into_owned();
    assert!(
        said.contains(&format!("Reads per donor ({DONORS} donors, ")),
        "{said}"
    );
    let bars: Vec<&str> = said
        .lines()
        .skip_while(|line| !line.starts_with("Reads per donor"))
        .skip(1)
        .take_while(|line| !line.trim().is_empty())
        .collect();
    assert_eq!(bars.len(), DONORS, "one line per donor: {said}");
    assert!(bars
        .iter()
        .all(|line| line.trim_end().ends_with(&per_donor.to_string())));
    assert!(demultiplex.stdout.is_empty(), "charts are not results");

    let exact = [
        "search",
        "exact",
        "demux.tsv.gz",
        "db.fasta",
        "genes.tsv",
        "-g",
        "V",
    ];
    let said = String::from_utf8_lossy(&run(dir.path(), &exact).stderr).into_owned();
    assert!(
        said.contains("Reads per gene, all donors together ("),
        "{said}"
    );
    assert!(said.contains(&format!("of {DONORS} donors")), "{said}");

    // Switched off, the chart is not on the screen but still in the log.
    // (`--again`: the result is there already, and would not be computed.)
    let quiet: Vec<&str> = exact
        .iter()
        .copied()
        .chain(["--no-plot", "--again"])
        .collect();
    let said = String::from_utf8_lossy(&run(dir.path(), &quiet).stderr).into_owned();
    assert!(!said.contains("Reads per gene"), "{said}");
    let log = std::fs::read_to_string(dir.path().join("immunediscover.log")).unwrap();
    assert_eq!(
        log.matches("Reads per gene, all donors together").count(),
        2
    );

    let discover = run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "charted.tsv",
            "-g",
            "V",
            "--assign-with",
            "builtin",
        ],
    );
    let said = String::from_utf8_lossy(&discover.stderr).into_owned();
    let chart: Vec<&str> = said
        .lines()
        .skip_while(|line| !line.starts_with("Left after each threshold"))
        .take_while(|line| !line.trim().is_empty())
        .collect();
    assert!(chart[1].trim_start().starts_with("found "), "{said}");
    for threshold in [
        "after --min-full-count",
        "after --min-full-ratio",
        "after --min-count",
        "after --min-ratio",
        "after --min-length",
        "after cutting off the flanks",
        "after --max-distance",
    ] {
        assert!(
            chart
                .iter()
                .any(|line| line.trim_start().starts_with(threshold)),
            "{threshold}: {said}"
        );
    }
    assert!(
        said.contains(&format!("Reported in {DONORS} donors: ")),
        "{said}"
    );
    assert!(said.contains("not in the database ("), "{said}");
}

#[test]
fn known_alleles_are_found_with_their_reads_and_genotypes_follow() {
    let (dir, plate) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--no-plot",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let found: BTreeMap<(String, String), i64> = column(&exact, "donor")
        .into_iter()
        .zip(column(&exact, "allele_name"))
        .zip(column(&exact, "count"))
        .map(|((donor, allele), count)| ((donor, allele), count.parse().unwrap()))
        .collect();
    // What the genotypes say: reads per database allele and donor. Reads
    // with an error do not contain the allele and are not counted.
    let mut expected: BTreeMap<(String, String), i64> = BTreeMap::new();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for copy in copies {
                if let Some(name) = plate.allele_name(g, copy) {
                    *expected
                        .entry((plate.indices[d].2.clone(), name))
                        .or_default() += READS_PER_COPY as i64;
                }
            }
        }
    }
    assert_eq!(found, expected);
    let heptamers: BTreeSet<String> = column(&exact, "heptamer").into_iter().collect();
    assert_eq!(heptamers, BTreeSet::from([HEPTAMER.to_string()]));

    run(
        dir.path(),
        &["analyze", "genotype", "exact.tsv.gz", "genotypes.tsv"],
    );
    let path = ["genotypes.tsv", "genotypes.tsv.gz"]
        .iter()
        .map(|name| dir.path().join(name))
        .find(|path| path.is_file())
        .expect("the genotype table was written");
    let genotypes = table(path);
    let called: BTreeMap<(String, String), String> = column(&genotypes, "donor")
        .into_iter()
        .zip(column(&genotypes, "gene"))
        .zip(column(&genotypes, "genotype"))
        .collect();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            // Only database alleles are visible to the exact search.
            let known: BTreeSet<String> = copies
                .iter()
                .filter_map(|c| plate.allele_name(g, c))
                .collect();
            let expected = if known.len() == 2 {
                "heterozygous"
            } else {
                "homozygous"
            };
            let key = (plate.indices[d].2.clone(), plate.genes[g].name.clone());
            assert_eq!(
                called.get(&key).map(String::as_str),
                Some(expected),
                "{key:?}"
            );
        }
    }
}

/// What `discover alleles` must report for the plate, whichever aligner
/// compared the reads with the database.
fn check_discovery(plate: &Plate, result: &Frame) {
    let names = column(result, "allele_name");
    let donors = column(result, "donor");
    let sequences = column(result, "sequence");
    let new: Vec<usize> = (0..result.nrows())
        .filter(|r| names[*r].contains("_S"))
        .collect();
    // The new allele in its three carriers, and nothing else that is new.
    let carriers: BTreeSet<&str> = new.iter().map(|r| donors[*r].as_str()).collect();
    let expected: BTreeSet<&str> = NOVEL_CARRIERS
        .iter()
        .map(|d| plate.indices[*d].2.as_str())
        .collect();
    assert_eq!(carriers, expected);
    assert_eq!(new.len(), NOVEL_CARRIERS.len());
    let nearest = format!("{}*01_S", plate.genes[NOVEL_GENE].name);
    for row in &new {
        assert_eq!(sequences[*row], plate.novel);
        assert!(names[*row].starts_with(&nearest), "{}", names[*row]);
    }
    // Every database allele of every donor is reported under its own name.
    let reported: BTreeSet<(&str, &str)> = (0..result.nrows())
        .map(|r| (donors[r].as_str(), names[r].as_str()))
        .collect();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for name in copies.iter().filter_map(|c| plate.allele_name(g, c)) {
                let key = (plate.indices[d].2.as_str(), name.as_str());
                assert!(reported.contains(&key), "{key:?} is missing");
            }
        }
    }

    // The evidence columns of the new allele.
    let number = |name: &str, row: usize| -> f64 {
        column(result, name)[row]
            .parse()
            .unwrap_or_else(|_| panic!("{name} is empty in row {row}"))
    };
    // The base that was changed to make the new allele, by its place in
    // the allele it was made from.
    let known = plate.genes[NOVEL_GENE].alleles[0].as_bytes();
    let changed = format!(
        "101{}>{}",
        known[100] as char,
        plate.novel.as_bytes()[100] as char
    );
    for row in &new {
        assert_eq!(number("db_distance", *row), 1.0);
        assert_eq!(column(result, "db_differences")[*row], changed);
        assert_eq!(number("carriers", *row), NOVEL_CARRIERS.len() as f64);
        let copies = number("copies", *row);
        assert!((0.7..1.4).contains(&copies), "copies {copies}");
        assert!(number("evidence", *row) > 0.0);
        assert_eq!(column(result, "segregates")[*row], "true");
    }
}

#[test]
fn blast_discovers_the_allele_missing_from_the_database_and_keeps_its_search() {
    if !blastn_available() {
        eprintln!("skipped: blastn is not on the PATH");
        return;
    }
    let (dir, plate) = demultiplexed();
    let discover = [
        "discover",
        "alleles",
        "demux.tsv.gz",
        "db.fasta",
        "novel.tsv",
        "-g",
        "V",
        "--assign-with",
        "blast",
    ];
    let first = run(dir.path(), &discover);
    // BLAST is the legacy way; whoever asks for it is told so.
    assert!(
        printed(&first).contains(
            "warning: Assigning the reads with BLAST is the legacy way, kept to repeat analyses that were made with it"
        ),
        "{}",
        printed(&first)
    );
    assert!(!printed(&first).contains("Skipping BLASTn"));
    let result_path = dir.path().join("novel.tsv.gz");
    check_discovery(&plate, &table(result_path.clone()));

    // A second run reuses the search and gives the same table. (`--again`:
    // without it the table itself would not be computed a second time.)
    let before = std::fs::read(&result_path).unwrap();
    let again: Vec<&str> = discover.iter().copied().chain(["--again"]).collect();
    let second = run(dir.path(), &again);
    assert!(printed(&second).contains("Skipping BLASTn"));
    assert_eq!(std::fs::read(&result_path).unwrap(), before);

    // Another database on the same reads has its own intermediate files
    // and leaves the first run's search in place.
    let database = std::fs::read_to_string(dir.path().join("db.fasta")).unwrap();
    let half: String = database
        .lines()
        .take(2 * GENES)
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(dir.path().join("half.fasta"), half).unwrap();
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "half.fasta",
            "half.tsv",
            "-g",
            "V",
            "--assign-with",
            "blast",
        ],
    );
    let run_directories = std::fs::read_dir(dir.path().join(".immunediscover/alleles"))
        .unwrap()
        .count();
    assert_eq!(run_directories, 2);
    let third = run(dir.path(), &again);
    assert!(printed(&third).contains("Skipping BLASTn"));

    // Export of the new allele: one record, found in three donors.
    run(
        dir.path(),
        &[
            "table",
            "to-fasta",
            "novel.tsv.gz",
            "novel.fasta",
            "--name-column",
            "allele_name",
            "--sequence-column",
            "sequence",
            "--name-pattern",
            "_S",
            "--min-donors",
            "2",
        ],
    );
    let exported = std::fs::read_to_string(dir.path().join("novel.fasta")).unwrap();
    assert_eq!(exported.matches('>').count(), 1);
    assert!(exported.replace('\n', "").ends_with(&plate.novel));
}

/// Rows of a discovery table as (donor, sequence, name, reads), sorted.
fn discovered(result: &Frame) -> Vec<(String, String, String, String)> {
    let mut rows: Vec<_> = column(result, "donor")
        .into_iter()
        .zip(column(result, "sequence"))
        .zip(column(result, "allele_name"))
        .zip(column(result, "count"))
        .map(|(((donor, sequence), name), count)| (donor, sequence, name, count))
        .collect();
    rows.sort();
    rows
}

#[test]
fn the_allele_missing_from_the_database_is_discovered() {
    let (dir, plate) = demultiplexed();
    // Nothing is said about the aligner: the built-in one is used.
    let output = run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "builtin.tsv",
            "-g",
            "V",
        ],
    );
    assert!(printed(&output).contains("with the built-in aligner"));
    // The time the alignment took and its speed are reported.
    assert!(printed(&output).contains("reads per second"));
    // The presets are applied, but nothing of BLAST is used or reported.
    assert!(printed(&output).contains("The V preset sets --min-length"));
    for word in ["blastn", "megablast", "preset args", "legacy"] {
        assert!(!printed(&output).contains(word), "{word} in the log");
    }
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "refused.tsv",
            "--blast-args",
            "-task blastn",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains(
        "--blast-args sets options of blastn, but the reads are assigned by the built-in aligner. Add --assign-with blast"
    ));

    let builtin = table(dir.path().join("builtin.tsv.gz"));
    check_discovery(&plate, &builtin);

    // A stricter aligner gives the same alleles here, where every read is
    // near one; its option belongs to the built-in aligner alone.
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "strict.tsv",
            "-g",
            "V",
            "--min-identity",
            "0.9",
        ],
    );
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert_eq!(discovered(&strict), discovered(&builtin));
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "refused.tsv",
            "--assign-with",
            "blast",
            "--min-identity",
            "0.9",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains("--min-identity is an option of the built-in aligner"));

    if !blastn_available() {
        eprintln!("comparison with BLAST skipped: blastn is not on the PATH");
        return;
    }
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "blast.tsv",
            "-g",
            "V",
            "--assign-with",
            "blast",
        ],
    );
    let blast = table(dir.path().join("blast.tsv.gz"));
    assert_eq!(discovered(&builtin), discovered(&blast));
}

/// A sequence that is the beginning of one allele of a donor joined to
/// the end of another is reported as that: with the two alleles and the
/// stretch in which they were joined.
#[test]
fn a_joined_sequence_is_judged_a_chimera_or_not_by_where_it_is_found() {
    let dir = tempfile::tempdir().unwrap();
    // Bases made up by rule, the same in every run.
    let mut state = 20261202u64;
    let mut bases = |length: usize| -> String {
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4] as char
            })
            .collect()
    };
    let other = |base: u8| match base {
        b'A' => 'C',
        b'C' => 'G',
        b'G' => 'T',
        _ => 'A',
    };
    // Two alleles of one gene that differ at bases 20, 30, 90 and 100.
    let first = bases(120);
    let mut second: Vec<char> = first.chars().collect();
    for place in [20, 30, 90, 100] {
        second[place - 1] = other(first.as_bytes()[place - 1]);
    }
    let second: String = second.into_iter().collect();
    // The beginning of the first joined to the end of the second.
    let joined = format!("{}{}", &first[..60], &second[60..]);
    let (before, after) = (bases(40), bases(40));
    std::fs::write(
        dir.path().join("db.fasta"),
        format!(">IGHV9-1*01\n{first}\n>IGHV9-1*02\n{second}\n"),
    )
    .unwrap();
    let mut reads = String::from("well\tdonor\tname\tgenomic_sequence\n");
    let mut number = 0;
    let mut add = |donor: usize, allele: &str, count: usize| {
        for _ in 0..count {
            number += 1;
            reads.push_str(&format!(
                "{donor}\tD{donor:02}\tr{number}\t{before}{allele}{after}\n"
            ));
        }
    };
    for donor in 1..=12 {
        add(donor, &first, 300);
        if donor <= 4 {
            add(donor, &second, 250);
            add(donor, &joined, 12);
        }
    }
    // In the last donor the same sequence stands as an allele: with as
    // many reads as the first allele, and without the second.
    add(12, &joined, 280);
    std::fs::write(dir.path().join("reads.tsv"), reads).unwrap();
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "found.tsv",
            "--min-length",
            "100",
            "--min-count",
            "5",
            "--min-ratio",
            "0.01",
        ],
    );
    let found = table(dir.path().join("found.tsv.gz"));
    let of = |name: &str| column(&found, name);
    let mut rows: Vec<usize> = (0..found.nrows())
        .filter(|&row| of("sequence")[row] == joined)
        .collect();
    // In each of the four donors with both alleles, and in the last.
    assert_eq!(rows.len(), 5);
    let alone = rows
        .iter()
        .position(|&row| of("donor")[row] == "D12")
        .map(|at| rows.remove(at))
        .unwrap();
    for &row in &rows {
        assert_eq!(of("relation")[row], "join of two");
        assert!(of("allele_name")[row].contains("_S"));
    }
    // Where one of the two is missing it cannot be a join of them.
    assert_ne!(of("relation")[alone], "join of two");
    rows.push(alone);
    for row in (0..found.nrows()).filter(|row| !rows.contains(row)) {
        assert_ne!(of("relation")[row], "join of two");
    }

    // Whether it is a chimera is asked of the table. The sequence is
    // found without the second allele in one donor, so it is none; but in
    // the four donors with both alleles it is one.
    let said = printed(&run(
        dir.path(),
        &["analyze", "chimera", "found.tsv.gz", "judged.tsv"],
    ));
    assert!(
        said.contains("3 different sequences: 0 chimeras, 0 unclear, 3 that are none"),
        "{said}"
    );
    let judged = table(dir.path().join("judged.tsv.gz"));
    let of = |name: &str| column(&judged, name);
    assert_eq!(judged.nrows(), found.nrows());
    for row in 0..judged.nrows() {
        let is_joined = of("sequence")[row] == joined;
        assert_eq!(of("chimera")[row], "no");
        if !is_joined {
            // The two alleles are joined from nothing.
            assert_eq!(of("chimera_in_donor")[row], "no");
            assert_eq!(of("chimera_start")[row], "");
            assert_eq!(of("chimera_donors")[row], "0");
            continue;
        }
        assert_eq!(of("chimera_start")[row], "IGHV9-1*01");
        assert_eq!(of("chimera_end")[row], "IGHV9-1*02");
        // Like the first allele up to base 89, like the second from base
        // 31 on: 59 bases fit both.
        assert_eq!(of("chimera_overlap")[row], "59");
        assert_eq!(of("chimera_overlap_first")[row], "31");
        assert_eq!(of("chimera_overlap_last")[row], "89");
        // It differs from the allele it starts like only after that
        // stretch, and from the one it ends like only before it.
        let places = |name: &str| -> Vec<usize> {
            of(name)[row]
                .split(';')
                .map(|difference| {
                    let digits: String = difference
                        .chars()
                        .take_while(char::is_ascii_digit)
                        .collect();
                    digits.parse().unwrap_or_else(|_| panic!("{difference}"))
                })
                .collect()
        };
        let (after, before) = (
            places("chimera_start_differences"),
            places("chimera_end_differences"),
        );
        assert!(
            !after.is_empty() && after.iter().all(|&place| place > 89),
            "{after:?}"
        );
        assert!(
            !before.is_empty() && before.iter().all(|&place| place < 31),
            "{before:?}"
        );
        assert_eq!(of("chimera_donors")[row], "4");
        assert_eq!(of("chimera_other_donors")[row], "1");
        // 12 reads beside the 250 of the rarer allele.
        assert_eq!(of("chimera_parent_ratio")[row], "0.048");
        assert!(
            of("chimera_reason")[row]
                .starts_with("1 of its 5 donors have it without two sequences"),
            "{}",
            of("chimera_reason")[row]
        );
        let alone = of("donor")[row] == "D12";
        assert_eq!(
            of("chimera_in_donor")[row],
            if alone { "no" } else { "yes" }
        );
    }

    // Without the donor that has it on its own, it is a chimera.
    let rows: Vec<String> = std::fs::read_to_string(dir.path().join("reads.tsv"))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with("12\t"))
        .map(|line| format!("{line}\n"))
        .collect();
    std::fs::write(dir.path().join("eleven.tsv"), rows.concat()).unwrap();
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "eleven.tsv",
            "db.fasta",
            "found11.tsv",
            "--min-length",
            "100",
            "--min-count",
            "5",
            "--min-ratio",
            "0.01",
        ],
    );
    let said = printed(&run(
        dir.path(),
        &["analyze", "chimera", "found11.tsv.gz", "judged11.tsv"],
    ));
    assert!(
        said.contains("3 different sequences: 1 chimeras, 0 unclear, 2 that are none"),
        "{said}"
    );
    let judged = table(dir.path().join("judged11.tsv.gz"));
    let of = |name: &str| column(&judged, name);
    let row = (0..judged.nrows())
        .find(|&row| of("sequence")[row] == joined)
        .unwrap();
    assert_eq!(of("chimera")[row], "yes");
    assert!(
        of("chimera_reason")[row].starts_with(
            "It starts like IGHV9-1*01 and ends like IGHV9-1*02. Both are in every one of its 4 donors with more reads, and it has 4.8 % of the reads"
        ),
        "{}",
        of("chimera_reason")[row]
    );
    // Two bases of the first allele and two of the second: the bases
    // say chimera as well.
    let probability: f64 = of("chimera_probability")[row].parse().unwrap();
    assert!(probability > 0.9, "{probability}");
    assert!(
        of("chimera_reason")[row].contains("Its bases agree"),
        "{}",
        of("chimera_reason")[row]
    );
    // A stretch longer than the two share is asked for: no join is left.
    run(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "found11.tsv.gz",
            "strict.tsv",
            "--min-overlap",
            "60",
        ],
    );
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert!(column(&strict, "chimera")
        .iter()
        .all(|answer| answer == "no"));
}

/// A sequence one base from an allele is also the start of that allele
/// joined to the end of another that has the base. Its bases cannot say
/// whether it is a chimera or a copying error, and the answer says so.
#[test]
fn one_base_does_not_make_a_chimera() {
    let dir = tempfile::tempdir().unwrap();
    // Two alleles that differ at six bases, three near either end.
    let first = "ACGTTGCA".repeat(15);
    let mut second = first.clone().into_bytes();
    for place in [5, 14, 23, 84, 94, 112] {
        second[place] = if second[place] == b'A' { b'C' } else { b'A' };
    }
    let second = String::from_utf8(second).unwrap();
    // Three bases of each allele.
    let joined = format!("{}{}", &first[..60], &second[60..]);
    // The first allele with the last of the bases of the second.
    let mut near = first.clone().into_bytes();
    near[112] = second.as_bytes()[112];
    let near = String::from_utf8(near).unwrap();
    let mut rows = String::from("well\tdonor\tallele_name\tsequence\tcount\n");
    for donor in 1..=3 {
        for (name, sequence, count) in [
            ("IGHV9-1*01", &first, 500),
            ("IGHV9-1*02", &second, 400),
            ("IGHV9-1*01_S1", &joined, 20),
            ("IGHV9-1*01_S2", &near, 20),
        ] {
            rows.push_str(&format!(
                "{donor}\tD{donor:02}\t{name}\t{sequence}\t{count}\n"
            ));
        }
    }
    std::fs::write(dir.path().join("found.tsv"), rows).unwrap();
    let said = printed(&run(
        dir.path(),
        &["analyze", "chimera", "found.tsv", "judged.tsv"],
    ));
    assert!(
        said.contains("4 different sequences: 1 chimeras, 1 unclear, 2 that are none"),
        "{said}"
    );
    assert!(said.contains("CHMMera"), "{said}");
    let judged = table(dir.path().join("judged.tsv.gz"));
    let of = |name: &str| column(&judged, name);
    for row in 0..judged.nrows() {
        let probability = &of("chimera_probability")[row];
        match of("allele_name")[row].as_str() {
            "IGHV9-1*01_S1" => {
                assert_eq!(of("chimera")[row], "yes");
                assert_eq!(of("chimera_in_donor")[row], "yes");
                assert!(probability.parse::<f64>().unwrap() > 0.9, "{probability}");
            }
            "IGHV9-1*01_S2" => {
                // Both alleles are there with more reads, and it has few
                // reads beside them: only its bases hold the answer back.
                assert_eq!(of("chimera")[row], "unclear");
                assert_eq!(of("chimera_in_donor")[row], "unclear");
                assert_eq!(of("chimera_start")[row], "IGHV9-1*01");
                assert_eq!(of("chimera_end")[row], "IGHV9-1*02");
                assert_eq!(of("chimera_parent_ratio")[row], "0.05");
                assert!(probability.parse::<f64>().unwrap() < 0.5, "{probability}");
                assert!(
                    of("chimera_reason")[row].contains(
                        "But its bases do not decide. It differs from IGHV9-1*01 at only 1 base: one copying error in IGHV9-1*01 gives the same sequence"
                    ),
                    "{}",
                    of("chimera_reason")[row]
                );
            }
            _ => {
                assert_eq!(of("chimera")[row], "no");
                assert_eq!(probability, "");
            }
        }
    }
    // Asked to go by donors and reads alone, both are chimeras.
    let said = printed(&run(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "found.tsv",
            "by-reads.tsv",
            "--min-probability",
            "0",
        ],
    ));
    assert!(
        said.contains("4 different sequences: 2 chimeras, 0 unclear, 2 that are none"),
        "{said}"
    );
}

/// How much one wrong base explains depends on how often a base is
/// wrong. Asked for, the rate is measured on the plate: on the sequences
/// that differ at one base from a sequence with more reads.
#[test]
fn the_error_rate_of_the_plate_can_take_the_place_of_the_rates_of_chmmera() {
    let dir = tempfile::tempdir().unwrap();
    let first = "ACGTTGCA".repeat(15);
    let change = |sequence: &str, places: &[usize]| -> String {
        let mut bases = sequence.as_bytes().to_vec();
        for &place in places {
            bases[place] = if bases[place] == b'A' { b'C' } else { b'A' };
        }
        String::from_utf8(bases).unwrap()
    };
    // Two alleles that differ at six bases, three near either end.
    let second = change(&first, &[5, 14, 23, 84, 94, 112]);
    // The first allele with the last of the bases of the second.
    let near = change(&first, &[112]);
    // Copies of the first allele with one wrong base, at places where the
    // alleles are alike, with the few reads such copies have.
    let reads_of_copies = [5, 5, 6, 5, 7, 5, 5, 6, 8, 5, 5, 6, 5, 5, 7];
    // The table names the gene of every sequence: the measurement reads
    // from it which share of the reads of its gene a sequence needed to
    // be reported.
    let rows_of = |with_copies: bool| -> String {
        let mut rows = String::from("well\tdonor\tgene\tallele_name\tsequence\tcount\n");
        for donor in 1..=3 {
            let mut add = |name: &str, sequence: &str, count: usize| {
                rows.push_str(&format!(
                    "{donor}\tD{donor:02}\tIGHV9-1\t{name}\t{sequence}\t{count}\n"
                ));
            };
            add("IGHV9-1*01", &first, 2000);
            add("IGHV9-1*02", &second, 1500);
            add("IGHV9-1*01_S1", &near, 20);
            if with_copies {
                for (number, reads) in reads_of_copies.iter().enumerate() {
                    let copy = change(&first, &[30 + 3 * number]);
                    add(&format!("IGHV9-1*01_E{number}"), &copy, *reads);
                }
            }
        }
        rows
    };
    std::fs::write(dir.path().join("found.tsv"), rows_of(true)).unwrap();
    let answer_of_near = |name: &str| -> (String, f64, Vec<String>) {
        let judged = table(dir.path().join(name));
        let of = |column_name: &str| column(&judged, column_name);
        let row = (0..judged.nrows())
            .find(|&row| of("allele_name")[row] == "IGHV9-1*01_S1")
            .unwrap();
        (
            of("chimera")[row].clone(),
            of("chimera_probability")[row].parse().unwrap(),
            judged.names().to_vec(),
        )
    };

    // With the rates of CHMMera, one base does not decide.
    run(
        dir.path(),
        &["analyze", "chimera", "found.tsv", "chmmera.tsv"],
    );
    let (answer, with_chmmera, columns) = answer_of_near("chmmera.tsv.gz");
    assert_eq!(answer, "unclear");
    assert!(!columns.contains(&"chimera_error_rate".to_string()));

    // On this plate a wrong base is rare: a copy with one has a few
    // reads in a thousand of its sequence. One base then weighs more.
    let said = printed(&run(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "found.tsv",
            "plate.tsv",
            "--error-rate-from-plate",
        ],
    ));
    assert!(
        said.contains("Error rate of the plate: 0.") && said.contains("in 3 donors"),
        "{said}"
    );
    let (answer, with_plate, columns) = answer_of_near("plate.tsv.gz");
    assert!(with_plate > with_chmmera, "{with_plate} {with_chmmera}");
    assert_eq!(answer, "yes");
    assert!(columns.contains(&"chimera_error_rate".to_string()));
    let judged = table(dir.path().join("plate.tsv.gz"));
    let rates = column(&judged, "chimera_error_rate");
    let rate: f64 = rates[0].parse().unwrap();
    // Fewer than one base in a hundred is wrong.
    assert!(rate > 0.004 && rate < 0.01, "{rate}");
    assert!(rates.iter().all(|value| value == &rates[0]));

    // Too few copies with one error: said, and CHMMera's rates are used.
    // The sequence that differs from another at one base in each of the
    // three donors is no copy with an error: it could be two joined.
    std::fs::write(dir.path().join("few.tsv"), rows_of(false)).unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "few.tsv",
            "few-judged.tsv",
            "--error-rate-from-plate",
        ],
    ));
    assert!(
        said.contains(
            "that takes at least 30 sequences with one copying error, and the table holds 0"
        ) && said.contains("The mutation rates of CHMMera are used instead"),
        "{said}"
    );
    let judged = table(dir.path().join("few-judged.tsv.gz"));
    assert!(column(&judged, "chimera_error_rate")
        .iter()
        .all(|value| value.is_empty()));
}

#[test]
fn a_difference_at_the_first_base_of_an_allele_is_not_clipped() {
    let (dir, plate) = demultiplexed();
    // A database whose third gene starts with another base than the
    // alleles of the plate: every allele of that gene is new, and differs
    // from the database exactly where a local alignment would stop early.
    let gene = 2;
    let mut database = String::new();
    for (g, known) in plate.genes.iter().enumerate() {
        let allele = &known.alleles[0];
        let sequence = if g == gene {
            substitute(allele, 0)
        } else {
            allele.clone()
        };
        let _ = writeln!(database, ">{}*01\n{sequence}", known.name);
    }
    std::fs::write(dir.path().join("changed.fasta"), database).unwrap();
    // No surrounding bases: the first base of the allele is the first
    // base that is compared.
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "changed.fasta",
            "ends.tsv",
            "-g",
            "V",
            "--flank-before",
            "0",
            "--flank-after",
            "0",
            "--assign-with",
            "builtin",
        ],
    );
    let result = table(dir.path().join("ends.tsv.gz"));
    let rows = discovered(&result);
    let prefix = format!("{}*01_S", plate.genes[gene].name);
    for (d, donor) in plate.genotypes.iter().enumerate() {
        let donor_name = &plate.indices[d].2;
        let copies: BTreeSet<&String> = donor[gene].iter().collect();
        for copy in copies {
            let found = rows
                .iter()
                .find(|(c, sequence, _, _)| c == donor_name && sequence == copy);
            let (_, _, name, _) =
                found.unwrap_or_else(|| panic!("{donor_name}: allele not found whole"));
            assert!(name.starts_with(&prefix), "{name}");
        }
    }
}

#[test]
fn align_names_the_allele_of_every_read() {
    let (dir, plate) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "nearest",
            "demux.tsv.gz",
            "db.fasta",
            "hits.tsv.gz",
        ],
    );
    let hits = table(dir.path().join("hits.tsv.gz"));
    assert_eq!(hits.nrows(), plate.reads.len());
    let donors = column(&hits, "donor");
    let alleles = column(&hits, "allele");
    let differences = column(&hits, "differences");
    let sequences = column(&hits, "sequence");
    let coverage = column(&hits, "coverage");
    assert!(coverage.iter().all(|c| c == "1.0"), "every allele is whole");

    // Reads per donor and allele that match it exactly.
    let mut exact: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for row in 0..hits.nrows() {
        if differences[row] == "0" {
            *exact
                .entry((donors[row].as_str(), alleles[row].as_str()))
                .or_default() += 1;
        }
    }
    let mut expected: BTreeMap<(&str, String), usize> = BTreeMap::new();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for name in copies.iter().filter_map(|c| plate.allele_name(g, c)) {
                *expected
                    .entry((plate.indices[d].2.as_str(), name))
                    .or_default() += READS_PER_COPY;
            }
        }
    }
    for ((donor, name), reads) in &expected {
        // A read with a sequencing error may happen to equal the other
        // allele of the gene; never fewer than the error-free reads.
        let found = exact.get(&(*donor, name.as_str())).copied().unwrap_or(0);
        assert!(found >= *reads, "{donor} {name}: {found} of {reads}");
    }

    // Reads of the new allele: one difference from its nearest allele,
    // and the sequence that is reported is the new allele itself.
    let nearest = format!("{}*01", plate.genes[NOVEL_GENE].name);
    let carriers: BTreeSet<&str> = NOVEL_CARRIERS
        .iter()
        .map(|d| plate.indices[*d].2.as_str())
        .collect();
    let of_novel = (0..hits.nrows())
        .filter(|&row| sequences[row] == plate.novel)
        .inspect(|&row| {
            assert_eq!(alleles[row], nearest);
            assert_eq!(differences[row], "1");
            assert!(carriers.contains(donors[row].as_str()));
        })
        .count();
    assert!(of_novel >= NOVEL_CARRIERS.len() * READS_PER_COPY);

    // The same matches in the layout of BLAST.
    run(
        dir.path(),
        &[
            "search",
            "nearest",
            "demux.tsv.gz",
            "db.fasta",
            "hits.blast",
            "--format",
            "blast",
        ],
    );
    let text = std::fs::read_to_string(dir.path().join("hits.blast")).unwrap();
    assert_eq!(text.lines().count(), plate.reads.len());
    assert!(text.lines().all(|line| line.split('\t').count() == 12));
}

/// `text` with `insert` written over it from `at`.
fn written_over(text: &str, at: usize, insert: &str) -> String {
    format!("{}{insert}{}", &text[..at], &text[at + insert.len()..])
}

/// A small genome and candidates of every kind, written to `dir`.
///
/// Chromosome 14 holds one gene as written and one turned around;
/// chromosome 15 holds a distant relative of a third gene. `headers` are
/// the header lines of chromosomes 1, 14 and 15.
fn genome_and_candidates(dir: &Path, headers: [&str; 3]) -> [String; 3] {
    let mut generator = Generator(0x6E0E_5EA2_C4A7_11D3);
    let genes: [String; 3] = std::array::from_fn(|_| generator.sequence(300));
    let mut relative = genes[2].clone();
    for at in (7..300).step_by(15) {
        relative = substitute(&relative, at);
    }
    let chromosome_1 = generator.sequence(30_000);
    let chromosome_14 = written_over(&generator.sequence(40_000), 10_000, &genes[0]);
    let chromosome_14 = written_over(&chromosome_14, 25_000, &reverse_complement(&genes[1]));
    let chromosome_15 = written_over(&generator.sequence(30_000), 5_000, &relative);
    // Lower case marks repeats in some genome files and means nothing.
    let chromosome_14 = written_over(
        &chromosome_14,
        10_050,
        &chromosome_14[10_050..10_150].to_lowercase(),
    );
    let mut genome = String::new();
    for (header, bases) in headers
        .iter()
        .zip([&chromosome_1, &chromosome_14, &chromosome_15])
    {
        let _ = writeln!(genome, ">{header}");
        for line in bases.as_bytes().chunks(60) {
            let _ = writeln!(genome, "{}", std::str::from_utf8(line).unwrap());
        }
    }
    std::fs::write(dir.join("genome.fa"), genome).unwrap();

    let new_allele = substitute(&substitute(&genes[0], 120), 200);
    let candidates = [
        ("known", genes[0].clone()),
        ("new", new_allele),
        ("turned", genes[1].clone()),
        ("elsewhere", genes[2].clone()),
        ("nowhere", generator.sequence(300)),
    ];
    let mut text = String::from("allele_name\tsequence\n");
    for (name, sequence) in &candidates {
        let _ = writeln!(text, "{name}\t{sequence}");
    }
    std::fs::write(dir.join("candidates.tsv"), text).unwrap();
    genes
}

/// What `search genome` must report for the genome above, whose
/// records of chromosome 14 and 15 are called `names`: every candidate
/// with its nearest place. `rows` are the candidates expected in the
/// table, by their number.
fn check_located(dir: &Path, output: &str, names: [&str; 2], genes: &[String; 3], rows: &[usize]) {
    let found = table(dir.join(output));
    let all = ["known", "new", "turned", "elsewhere", "nowhere"];
    let of = |expected: [&str; 5]| -> Vec<String> {
        rows.iter().map(|&row| expected[row].to_string()).collect()
    };
    assert_eq!(column(&found, "allele_name"), of(all));
    assert_eq!(
        column(&found, "genome_record"),
        of([names[0], names[0], names[0], names[1], ""])
    );
    assert_eq!(
        column(&found, "genome_chromosome"),
        of(["14", "14", "14", "15", ""])
    );
    // First and last base of the place, counted from 1.
    assert_eq!(
        column(&found, "genome_start"),
        of(["10001", "10001", "25001", "5001", ""])
    );
    assert_eq!(
        column(&found, "genome_end"),
        of(["10300", "10300", "25300", "5300", ""])
    );
    assert_eq!(
        column(&found, "genome_strand"),
        of(["+", "+", "-", "+", ""])
    );
    assert_eq!(
        column(&found, "genome_distance"),
        of(["0", "2", "0", "20", ""])
    );
    let cigars = column(&found, "genome_cigar");
    for (at, &row) in rows.iter().enumerate() {
        match row {
            0 | 2 => assert_eq!(cigars[at], "300="),
            1 => assert_eq!(cigars[at], "120=1X79=1X99="),
            _ => {}
        }
    }
    // The genome at the place, written like the candidate and in upper case.
    let sequences = column(&found, "genome_sequence");
    for (at, &row) in rows.iter().enumerate() {
        match row {
            0 | 1 => assert_eq!(sequences[at], genes[0]),
            2 => assert_eq!(sequences[at], genes[1]),
            _ => {}
        }
    }
    // No candidate has a place on a second chromosome.
    for name in [
        "genome_other_chromosome",
        "genome_other_position",
        "genome_other_distance",
    ] {
        assert!(column(&found, name).iter().all(String::is_empty), "{name}");
    }
}

#[test]
fn every_candidate_is_given_its_nearest_place_in_the_genome() {
    let dir = tempfile::tempdir().unwrap();
    // Names as UCSC writes them.
    let genes = genome_and_candidates(dir.path(), ["chr1", "chr14", "chr15"]);
    let names = ["chr14", "chr15"];
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "located.tsv",
            "genome.fa",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("5 sequences processed. Nearest place by chromosome 14: 3, chromosome 15: 1, no place near enough: 1"),
        "{said}"
    );
    assert!(said.contains("bases per second"));
    check_located(
        dir.path(),
        "located.tsv.gz",
        names,
        &genes,
        &[0, 1, 2, 3, 4],
    );
    // Nothing is dropped, so no list of the dropped is written.
    assert!(!dir.path().join("located.tsv.discarded.tsv").exists());

    // Asked for chromosome 14, only the candidates whose nearest place
    // is there are kept; the others are listed with where they lie.
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "kept.tsv",
            "genome.fa",
            "--chromosome",
            "14",
        ],
    );
    assert!(printed(&output).contains("3 of them lie on chromosome 14 and are kept"));
    check_located(dir.path(), "kept.tsv.gz", names, &genes, &[0, 1, 2]);
    check_located(dir.path(), "kept.tsv.discarded.tsv", names, &genes, &[3, 4]);

    // The same genome gzipped, and asked for chromosome 15.
    let text = std::fs::read(dir.path().join("genome.fa")).unwrap();
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(dir.path().join("genome.fa.gz")).unwrap(),
        flate2::Compression::fast(),
    );
    std::io::Write::write_all(&mut encoder, &text).unwrap();
    encoder.finish().unwrap();
    run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "fifteen.tsv",
            "genome.fa.gz",
            "--chromosome",
            "chr15",
        ],
    );
    check_located(dir.path(), "fifteen.tsv.gz", names, &genes, &[3]);
    check_located(
        dir.path(),
        "fifteen.tsv.discarded.tsv",
        names,
        &genes,
        &[0, 1, 2, 4],
    );

    // A chromosome the genome does not have is an error, not an empty table.
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "search",
            "genome",
            "candidates.tsv",
            "none.tsv",
            "genome.fa",
        ])
        .args(["--chromosome", "22"])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains("No record of the genome belongs to chromosome 22"));
}

/// The records of a FASTA text, as (name, bases).
fn fasta_records(text: &str) -> Vec<(String, Vec<u8>)> {
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.lines() {
        match line.strip_prefix('>') {
            Some(name) => records.push((name.to_string(), Vec::new())),
            None => records
                .last_mut()
                .unwrap()
                .1
                .extend_from_slice(line.as_bytes()),
        }
    }
    records
}

#[test]
fn of_a_genome_as_a_2bit_file_only_stretches_are_read() {
    let dir = tempfile::tempdir().unwrap();
    let genes = genome_and_candidates(dir.path(), ["chr1", "chr14", "chr15"]);
    let names = ["chr14", "chr15"];
    let records = fasta_records(&std::fs::read_to_string(dir.path().join("genome.fa")).unwrap());
    let parts: Vec<(&str, &[u8])> = records
        .iter()
        .map(|(name, bases)| (name.as_str(), bases.as_slice()))
        .collect();
    immunediscover::io::twobit::write_twobit(&dir.path().join("genome.2bit"), &parts).unwrap();

    // A 2bit file that is none of the known genomes: every record, whole.
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "whole.tsv",
            "genome.2bit",
        ],
    );
    assert!(
        printed(&output).contains("Reading 3 stretches of genome.2bit, 100,000 bases in all"),
        "{}",
        printed(&output)
    );
    check_located(dir.path(), "whole.tsv.gz", names, &genes, &[0, 1, 2, 3, 4]);

    // Two stretches of it: the places keep their positions in the
    // records, and what lies outside the stretches is not found.
    let stretches = [
        "--region",
        "chr14:9,001-12,000",
        "--region",
        "chr15:4001-6000",
    ];
    let output = run(
        dir.path(),
        &[
            &[
                "search",
                "genome",
                "candidates.tsv",
                "part.tsv",
                "genome.2bit",
            ][..],
            &stretches[..],
        ]
        .concat(),
    );
    let said = printed(&output);
    assert!(
        said.contains("Reading 2 stretches of genome.2bit, 5,000 bases in all"),
        "{said}"
    );
    assert!(
        said.contains(
            "Nearest place by chromosome 14: 2, chromosome 15: 1, no place near enough: 2"
        ),
        "{said}"
    );
    let part = table(dir.path().join("part.tsv.gz"));
    assert_eq!(
        column(&part, "genome_start"),
        ["10001", "10001", "", "5001", ""]
    );
    assert_eq!(
        column(&part, "genome_record"),
        ["chr14", "chr14", "", "chr15", ""]
    );

    // Stretches of a genome that is read from start to end cannot be asked for.
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["search", "genome", "candidates.tsv", "no.tsv", "genome.fa"])
        .args(["--region", "chr14:1-100"])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(
        printed(&refused).contains("needs the genome as a 2bit file"),
        "{}",
        printed(&refused)
    );

    // Behind an address the stretches are fetched range by range.
    let has_curl = Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|out| out.status.success());
    if !has_curl {
        eprintln!("reading from an address skipped: curl is not on the PATH");
        return;
    }
    let address = format!("file://{}", dir.path().join("genome.2bit").display());
    let output = run(
        dir.path(),
        &[
            &[
                "search",
                "genome",
                "candidates.tsv",
                "fetched.tsv",
                &address,
            ][..],
            &stretches[..],
        ]
        .concat(),
    );
    let said = printed(&output);
    // The index, the heads of two records and two stretches of 750 and
    // 500 bytes: five requests.
    assert!(said.contains("in 5 requests"), "{said}");
    assert_eq!(
        column(&table(dir.path().join("fetched.tsv.gz")), "genome_start"),
        ["10001", "10001", "", "5001", ""]
    );
}

#[test]
fn genomes_with_descriptions_and_from_a_stream_give_the_same_answer() {
    let dir = tempfile::tempdir().unwrap();
    // Headers as NCBI writes them; chromosome 1 must not pass for 14.
    let genes = genome_and_candidates(
        dir.path(),
        [
            "NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly",
            "NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly",
            "NC_000015.10 Homo sapiens chromosome 15, GRCh38.p14 Primary Assembly",
        ],
    );
    let names = ["NC_000014.9", "NC_000015.10"];
    run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "kept.tsv",
            "genome.fa",
            "--chromosome",
            "chromosome 14",
            "--header-pattern",
            "Primary Assembly|alternate locus",
        ],
    );
    check_located(dir.path(), "kept.tsv.gz", names, &genes, &[0, 1, 2]);
    check_located(dir.path(), "kept.tsv.discarded.tsv", names, &genes, &[3, 4]);

    // From the standard input.
    let genome = std::fs::File::open(dir.path().join("genome.fa")).unwrap();
    let piped = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["search", "genome", "candidates.tsv", "piped.tsv", "-"])
        .current_dir(dir.path())
        .stdin(genome)
        .output()
        .unwrap();
    assert!(piped.status.success(), "{}", printed(&piped));
    check_located(dir.path(), "piped.tsv.gz", names, &genes, &[0, 1, 2, 3, 4]);

    // From an address, as a genome on a server is read. `curl` fetches
    // it; a file address needs no network.
    let has_curl = Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|out| out.status.success());
    if !has_curl {
        eprintln!("reading from an address skipped: curl is not on the PATH");
        return;
    }
    let address = format!("file://{}", dir.path().join("genome.fa").display());
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "fetched.tsv",
            &address,
        ],
    );
    assert!(printed(&output).contains("not stored"));
    check_located(
        dir.path(),
        "fetched.tsv.gz",
        names,
        &genes,
        &[0, 1, 2, 3, 4],
    );
    // A download that fails is said to have failed.
    let missing = format!("file://{}", dir.path().join("missing.fa").display());
    let failed = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["search", "genome", "candidates.tsv", "failed.tsv", &missing])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!failed.status.success());
    assert!(printed(&failed).contains("curl"), "{}", printed(&failed));
}
