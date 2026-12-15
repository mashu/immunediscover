//! `preprocess demultiplex` from the command line: what it writes, under
//! which names, and what it refuses before a plate is read for nothing.
//! The rule that gives a read to a well is tested in the unit tests of
//! `src/commands/preprocess/demultiplex.rs`.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::process::{Command, Output};

use common::{column, printed, table, Generator};
use immunediscover::commands::preprocess::demultiplex::WELL_COLUMNS;

const SHEET: &str = "forward_index\treverse_index\tcase\n";
/// Two wells: D1 and D3.
const TWO_WELLS: &str = "AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n";
const INSERT: &str = "GATTACAGATTACAGATTACAGATTACAGATTACA";

/// Run `immunediscover <arguments>` without a log and without charts.
fn launch(dir: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .args(["--no-log", "--no-plot"])
        .current_dir(dir)
        .output()
        .expect("the program starts")
}

/// Run a command that has to succeed, and return what it printed.
fn done(dir: &Path, arguments: &[&str]) -> String {
    let output = launch(dir, arguments);
    assert!(
        output.status.success(),
        "immunediscover {} failed:\n{}",
        arguments.join(" "),
        printed(&output)
    );
    printed(&output)
}

/// Run a command that has to stop with `code`, and return what it
/// printed.
fn refused_with(code: i32, dir: &Path, arguments: &[&str]) -> String {
    let output = launch(dir, arguments);
    assert_eq!(
        output.status.code(),
        Some(code),
        "immunediscover {}:\n{}",
        arguments.join(" "),
        printed(&output)
    );
    printed(&output)
}

fn write(dir: &Path, name: &str, text: &str) {
    std::fs::write(dir.join(name), text).unwrap();
}

fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name))
        .unwrap_or_else(|e| panic!("{}: {e}", dir.join(name).display()))
}

/// A FASTQ of the reads `(name, bases)`, every base of quality 40.
fn fastq(reads: &[(&str, String)]) -> String {
    reads
        .iter()
        .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
        .collect()
}

/// A read of the well D1 or D3 of [`TWO_WELLS`], with `insert` between
/// its indices.
fn of_d1(insert: &str) -> String {
    format!("AACCGGTT{insert}TTGGCCAA")
}

fn of_d3(insert: &str) -> String {
    format!("CCCCAAAA{insert}GGGGTTTT")
}

/// The files of a folder whose names begin with `start`.
fn files(dir: &Path, start: &str) -> BTreeSet<String> {
    std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .filter(|name| name.starts_with(start))
        .collect()
}

/// The rows of a table of tabs, header first, each split into its cells.
fn rows(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// The commands that read the table tell its reads apart by their names,
/// so the table never gives one name to two reads. Two libraries of a
/// plate whose reads are numbered alike are refused while they are read,
/// with both reads named and what to do, and nothing of a result is
/// left. A name that only reads that are not in the table share is no
/// matter.
#[test]
fn two_reads_given_to_donors_under_one_name_are_refused_and_no_table_is_left() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("{SHEET}{TWO_WELLS}"));
    let short = "ACGT";
    write(
        at,
        "library1.fastq",
        &fastq(&[
            ("read1", of_d1(INSERT)),
            ("read2", of_d3(INSERT)),
            // No pair of indices, and too short: not in the table.
            ("read3", INSERT.to_string()),
            ("read4", of_d1(short)),
        ]),
    );
    // The second library, numbered alike.
    write(
        at,
        "library2.fastq",
        &fastq(&[
            ("read3", of_d1(INSERT)),
            ("read4", of_d3(INSERT)),
            ("read1", of_d3(INSERT)),
        ]),
    );
    let demultiplex = |reads: &str, more: &[&str]| -> Vec<String> {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            reads,
            "indices.tsv",
            "demux.tsv",
            "-l",
            "30",
        ];
        arguments.extend(more);
        arguments.into_iter().map(str::to_string).collect()
    };
    let arguments = demultiplex("library1.fastq", &["--more-reads", "library2.fastq"]);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let said = refused_with(1, at, &arguments);
    assert!(
        said.contains(
            "library2.fastq: read 3 has the name read1, and so has read 1 of library1.fastq."
        ),
        "{said}"
    );
    assert!(
        said.contains("give the reads of each library names of their own"),
        "{said}"
    );
    assert_eq!(files(at, "demux.tsv"), BTreeSet::new());

    // Two reads of one name in one file.
    write(
        at,
        "twice.fastq",
        &fastq(&[
            ("r1", of_d1(INSERT)),
            ("r2", of_d3(INSERT)),
            ("r1", of_d3(INSERT)),
        ]),
    );
    let arguments = demultiplex("twice.fastq", &[]);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let said = refused_with(1, at, &arguments);
    assert!(
        said.contains("twice.fastq: read 3 has the name r1, and so has read 1 of this file."),
        "{said}"
    );
    assert_eq!(files(at, "demux.tsv"), BTreeSet::new());

    // The second library under names of its own. Its read3 and read4
    // share their names with reads of the first library that are not in
    // the table.
    write(
        at,
        "library2.fastq",
        &fastq(&[
            ("read3", of_d1(INSERT)),
            ("read4", of_d3(INSERT)),
            ("library2_read1", of_d3(INSERT)),
        ]),
    );
    let arguments = demultiplex("library1.fastq", &["--more-reads", "library2.fastq"]);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    done(at, &arguments);
    let reads = table(at.join("demux.tsv.gz"));
    assert_eq!(
        column(&reads, "name"),
        ["read1", "read2", "read3", "read4", "library2_read1"]
    );
    assert_eq!(column(&reads, "case"), ["D1", "D3", "D1", "D3", "D3"]);

    // A read without a name cannot be told apart from any other.
    write(at, "nameless.fastq", &fastq(&[("", of_d1(INSERT))]));
    let arguments = demultiplex("nameless.fastq", &[]);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let said = refused_with(1, at, &arguments);
    assert!(
        said.contains("nameless.fastq: read 1 has no name"),
        "{said}"
    );
}

/// The table of the wells has its eleven columns also when no read was
/// given to a donor. Of a single read the deviation of the length is not
/// known, and its cell is empty.
#[test]
fn the_table_of_the_wells_has_its_columns_without_reads_and_no_deviation_of_one_read() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("{SHEET}{TWO_WELLS}"));
    write(at, "none.fastq", &fastq(&[("stray", INSERT.to_string())]));
    done(
        at,
        &[
            "preprocess",
            "demultiplex",
            "none.fastq",
            "indices.tsv",
            "none.tsv",
            "-l",
            "0",
        ],
    );
    assert_eq!(
        text(at, "none.tsv.wells.tsv"),
        format!("{}\n", WELL_COLUMNS.join("\t"))
    );

    // Well 1 has one read of 51 bases, well 2 two reads of 51 and 55.
    // Every base is of quality 40: an error in 10,000 bases, so 0.0051
    // and 0.0055 expected errors.
    write(
        at,
        "some.fastq",
        &fastq(&[
            ("a", of_d1(INSERT)),
            ("b", of_d3(INSERT)),
            ("c", of_d3(&format!("{INSERT}ACGT"))),
        ]),
    );
    done(
        at,
        &[
            "preprocess",
            "demultiplex",
            "some.fastq",
            "indices.tsv",
            "some.tsv",
            "-l",
            "0",
        ],
    );
    let wells = rows(&text(at, "some.tsv.wells.tsv"));
    assert_eq!(wells[0], WELL_COLUMNS);
    let cells = |row: &Vec<String>| -> Vec<String> { row[4..8].to_vec() };
    // The mean of 51 and 55 is 53; the deviation of a sample of the two
    // is the square root of ((51 - 53)^2 + (55 - 53)^2) / 1 = 8, 2.8.
    assert_eq!(cells(&wells[1]), ["1", "51.0", "", "0.0051"]);
    assert_eq!(cells(&wells[2]), ["2", "53.0", "2.8", "0.0053"]);
    assert_eq!(wells.len(), 3);
}

/// `demux.tsv` and `demux.tsv.gz` name the same result: the table is
/// `demux.tsv.gz` either way, and so are the names of the files beside
/// it and of the record of the run. A run with the one name replaces
/// what a run with the other wrote, also a file of reads without indices
/// that it does not write again.
#[test]
fn output_with_and_without_gz_names_the_same_files() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("{SHEET}{TWO_WELLS}"));
    write(
        at,
        "first.fastq",
        &fastq(&[
            ("a", of_d1(INSERT)),
            ("b", of_d3(INSERT)),
            ("stray", INSERT.to_string()),
        ]),
    );
    write(at, "second.fastq", &fastq(&[("c", of_d1(INSERT))]));
    let all = [
        "demux.tsv.gz",
        "demux.tsv.gz.gzi",
        "demux.tsv.reads.tsv",
        "demux.tsv.run.tsv",
        "demux.tsv.unassigned.fastq.gz",
        "demux.tsv.wells.tsv",
    ];
    for (reads, output) in [
        ("first.fastq", "demux.tsv"),
        ("first.fastq", "demux.tsv.gz"),
    ] {
        done(
            at,
            &[
                "preprocess",
                "demultiplex",
                reads,
                "indices.tsv",
                output,
                "-l",
                "0",
                "--again",
            ],
        );
        assert_eq!(
            files(at, "demux"),
            all.iter().map(|name| name.to_string()).collect(),
            "{output}"
        );
    }
    // Another run under the other name: one well, no read without
    // indices.
    done(
        at,
        &[
            "preprocess",
            "demultiplex",
            "second.fastq",
            "indices.tsv",
            "demux.tsv.gz",
            "-l",
            "0",
        ],
    );
    let left: BTreeSet<String> = all
        .iter()
        .filter(|name| !name.contains("unassigned"))
        .map(|name| name.to_string())
        .collect();
    assert_eq!(files(at, "demux"), left);
    let wells = rows(&text(at, "demux.tsv.wells.tsv"));
    assert_eq!(wells.len(), 2);
    assert_eq!(wells[1][..5], ["1", "D1", "AACCGGTT", "TTGGCCAA", "1"]);
}

/// The table of the wells is a result of the run, named like one: the
/// record of the run lists it, and a run whose table of wells is gone is
/// not taken for done.
#[test]
fn the_table_of_the_wells_is_a_result_of_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("{SHEET}{TWO_WELLS}"));
    write(
        at,
        "reads.fastq",
        &fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
    );
    let demultiplex = [
        "preprocess",
        "demultiplex",
        "reads.fastq",
        "indices.tsv",
        "demux.tsv",
        "-l",
        "0",
    ];
    let said = done(at, &demultiplex);
    assert!(said.contains("demux.tsv.wells.tsv"), "{said}");
    let wrote: Vec<String> = text(at, "demux.tsv.run.tsv")
        .lines()
        .filter_map(|line| line.strip_prefix("wrote\t"))
        .map(|rest| rest.split('\t').next().unwrap().to_string())
        .collect();
    assert_eq!(
        wrote,
        [
            "demux.tsv.gz",
            "demux.tsv.gz.gzi",
            "demux.tsv.reads.tsv",
            "demux.tsv.wells.tsv"
        ]
    );
    let first = text(at, "demux.tsv.wells.tsv");
    std::fs::remove_file(at.join("demux.tsv.wells.tsv")).unwrap();
    let said = done(at, &demultiplex);
    assert!(!said.contains("already there"), "{said}");
    assert_eq!(text(at, "demux.tsv.wells.tsv"), first);
}

/// The first line of the index sheet names its columns, as in every
/// table: a sheet that starts with an empty line is refused with what is
/// wrong, before anything is written, whatever separates its columns.
#[test]
fn an_index_sheet_that_starts_with_an_empty_line_is_refused_with_what_is_wrong() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("\n\n{SHEET}{TWO_WELLS}"));
    write(
        at,
        "indices.csv",
        &format!("\r\n{}", format!("{SHEET}{TWO_WELLS}").replace('\t', ",")),
    );
    write(
        at,
        "reads.fastq",
        &fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
    );
    for (sheet, output) in [("indices.tsv", "tabs.tsv"), ("indices.csv", "commas.tsv")] {
        let said = refused_with(
            1,
            at,
            &[
                "preprocess",
                "demultiplex",
                "reads.fastq",
                sheet,
                output,
                "-l",
                "0",
            ],
        );
        assert!(
            said.contains(&format!(
                "{sheet} (index sheet): the first line is empty. The first line of a table names its columns"
            )),
            "{said}"
        );
        assert!(files(at, output).is_empty(), "{sheet}");
    }
}

/// The reverse complement of a read.
fn turned(bases: &str) -> String {
    bases
        .chars()
        .rev()
        .map(|base| match base {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

/// A sheet in which one row is another turned round cannot tell the two
/// donors apart: a read of the one that lies the other way is a read of
/// the other. It is refused before anything is read or written, with
/// both rows named. Reads with an array index before the forward index
/// do not start with an index turned round, and such a sheet serves
/// them.
#[test]
fn a_sheet_with_a_row_that_is_another_turned_round_is_refused_naming_both() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let (forward, reverse) = ("AACGTCAG", "GGATTCCA");
    write(
        at,
        "indices.tsv",
        &format!(
            "{SHEET}CCCCAAAA\tGGGGTTTT\tD0\n{forward}\t{reverse}\tdonor-A\n{}\t{}\tdonor-B\n",
            turned(reverse),
            turned(forward)
        ),
    );
    let read = format!("{forward}{INSERT}{reverse}");
    // The read of donor-A as it lies the other way carries the indices
    // of donor-B.
    assert!(
        turned(&read).starts_with(&turned(reverse)) && turned(&read).ends_with(&turned(forward))
    );
    write(
        at,
        "reads.fastq",
        &fastq(&[("a", read.clone()), ("a_turned", turned(&read))]),
    );
    for array in [&[][..], &["--forward-array-index", "auto"][..]] {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            "reads.fastq",
            "indices.tsv",
            "demux.tsv",
            "-l",
            "0",
        ];
        arguments.extend(array);
        let said = refused_with(1, at, &arguments);
        assert!(
            said.contains("indices.tsv: rows 2 and 3 of the index sheet cannot be told apart in a read that lies the other way"),
            "{array:?}: {said}"
        );
        assert_eq!(files(at, "demux.tsv"), BTreeSet::new(), "{array:?}");
    }

    // With an array index: the read starts with 2 bases, the array
    // index, 24 bases and then the forward index of its well.
    let lead = "GTTTGACCAACGTTGCAAGGCTTAACCGGTACC";
    write(
        at,
        "array.fastq",
        &fastq(&[
            ("a", format!("{lead}{read}")),
            ("a_turned", format!("{lead}{}", turned(&read))),
        ]),
    );
    done(
        at,
        &[
            "preprocess",
            "demultiplex",
            "array.fastq",
            "indices.tsv",
            "array.tsv",
            "-l",
            "0",
            "--forward-array-index",
            "TTGACCA",
        ],
    );
    let reads = table(at.join("array.tsv.gz"));
    assert_eq!(column(&reads, "case"), ["donor-A", "donor-B"]);
}

/// A FASTQ quality character for `quality`.
fn quality_character(quality: u8) -> char {
    char::from(33 + quality)
}

/// Expected errors of a read from its quality line: the sum of the
/// chances that each base is wrong, to four decimal places.
fn expected_errors(qualities: &str) -> f64 {
    let sum: f64 = qualities
        .bytes()
        .map(|character| 10f64.powf(-f64::from(character - 33) / 10.0))
        .sum();
    (sum * 10_000.0).round() / 10_000.0
}

/// `--max-expected-errors` keeps the same reads whether the merged reads
/// kept their qualities (FASTQ) or not (FASTA, with the number in their
/// names), and the column `expected_errors` holds the same number. The
/// reads are those whose expected errors, summed from the qualities of
/// the merged reads here, are at most the limit.
#[test]
fn the_limit_on_expected_errors_keeps_the_same_reads_with_and_without_qualities() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "indices.tsv",
        &format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\n"),
    );
    // Fragments of 204 bases, reads of 150: the reads overlap by 96. The
    // first read has `poor` bases of quality 10 and `fair` of quality 20
    // where only it reads the fragment: each adds a tenth or a hundredth
    // of an error, so the reads lie on both sides of the limit of 1.
    let mut bases = Generator(23);
    let (mut first, mut second) = (String::new(), String::new());
    for poor in [0usize, 5, 9, 10, 11] {
        for fair in [0usize, 7, 8, 9, 10] {
            let fragment = format!("AACCGGTT{}TTGGCCAA", bases.sequence(188));
            let name = format!("p{poor}f{fair}");
            let forward = &fragment[..150];
            let qualities: String = (0..150)
                .map(|at| match at {
                    _ if (10..10 + poor).contains(&at) => quality_character(10),
                    _ if (30..30 + fair).contains(&at) => quality_character(20),
                    _ => 'I',
                })
                .collect();
            first.push_str(&format!("@{name}\n{forward}\n+\n{qualities}\n"));
            let reverse = turned(&fragment);
            second.push_str(&format!(
                "@{name}\n{}\n+\n{}\n",
                &reverse[..150],
                "I".repeat(150)
            ));
        }
    }
    write(at, "R1.fastq", &first);
    write(at, "R2.fastq", &second);
    for merged in ["merged.fastq", "merged.fasta"] {
        done(
            at,
            &["preprocess", "merge-pairs", "R1.fastq", "R2.fastq", merged],
        );
    }
    // What the qualities of the merged reads say.
    let merged = text(at, "merged.fastq");
    let lines: Vec<&str> = merged.lines().collect();
    let of_read: BTreeMap<String, f64> = lines
        .chunks(4)
        .map(|record| {
            let name = record[0][1..].split(';').next().unwrap().to_string();
            (name, expected_errors(record[3]))
        })
        .collect();
    assert_eq!(of_read.len(), 25);
    let kept: BTreeSet<&str> = of_read
        .iter()
        .filter(|(_, errors)| **errors <= 1.0)
        .map(|(name, _)| name.as_str())
        .collect();
    // On both sides of the limit, and close to it: 0.9169 + 0.08 is kept,
    // 0.9169 + 0.09 and 1.0169 are not.
    assert!(kept.contains("p9f8") && !kept.contains("p9f9") && !kept.contains("p10f0"));
    assert!(kept.len() > 5 && kept.len() < 20, "{kept:?}");

    let mut tables = Vec::new();
    for (merged, output) in [("merged.fastq", "fastq.tsv"), ("merged.fasta", "fasta.tsv")] {
        done(
            at,
            &[
                "preprocess",
                "demultiplex",
                merged,
                "indices.tsv",
                output,
                "-l",
                "100",
                "--max-expected-errors",
                "1",
            ],
        );
        let reads = table(at.join(format!("{output}.gz")));
        let rows: BTreeMap<String, String> = column(&reads, "name")
            .into_iter()
            .map(|name| name.split(';').next().unwrap().to_string())
            .zip(column(&reads, "expected_errors"))
            .collect();
        assert_eq!(
            rows.keys().map(String::as_str).collect::<BTreeSet<_>>(),
            kept,
            "{merged}"
        );
        for (name, errors) in &rows {
            assert_eq!(
                errors.parse::<f64>().unwrap(),
                of_read[name],
                "{merged}: {name}"
            );
        }
        tables.push(rows);
    }
    assert_eq!(tables[0], tables[1]);
}

/// With `--split` the reads of every donor go to a file of their own in
/// a folder named after the first file of reads. A run that stops while
/// it writes leaves neither these files nor the folder it made, and a
/// folder that was there keeps what it held. A file of reads that has
/// the name of a file per donor is refused before anything is written.
#[test]
fn a_run_with_split_that_stops_leaves_no_folder_and_no_file_of_reads_is_written_over() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", &format!("{SHEET}{TWO_WELLS}"));
    let reads = fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]);
    // The last read lacks its qualities: the run stops on it, after the
    // first reads were written.
    let cut = format!("{reads}@c\n{}\n+\n", of_d1(INSERT));
    write(at, "cut.fastq", &cut);
    let split = ["--split", "-l", "0"];
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "cut.fastq",
        "indices.tsv",
        "out.tsv",
    ];
    arguments.extend(split);
    refused_with(1, at, &arguments);
    assert!(!at.join("cut.fastq_split").exists());
    assert!(files(at, "out.tsv").is_empty());

    // A folder that was there stays, with what it held.
    std::fs::create_dir(at.join("cut.fastq_split")).unwrap();
    write(at, "cut.fastq_split/notes.txt", "mine\n");
    refused_with(1, at, &arguments);
    assert_eq!(text(at, "cut.fastq_split/notes.txt"), "mine\n");
    assert_eq!(
        files(&at.join("cut.fastq_split"), ""),
        BTreeSet::from(["notes.txt".to_string()])
    );

    // The reads of a second library lie where the reads of D1 would go.
    write(at, "plate.fastq", &reads);
    std::fs::create_dir(at.join("plate.fastq_split")).unwrap();
    write(at, "plate.fastq_split/D1.fastq", &reads);
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "two.tsv",
        "--more-reads",
        "plate.fastq_split/D1.fastq",
    ];
    arguments.extend(split);
    let said = refused_with(1, at, &arguments);
    assert!(said.contains("plate.fastq_split/D1.fastq"), "{said}");
    assert_eq!(text(at, "plate.fastq_split/D1.fastq"), reads);
    assert!(files(at, "two.tsv").is_empty());

    // A run that ends well writes a file per donor.
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "one.tsv",
    ];
    arguments.extend(split);
    std::fs::remove_file(at.join("plate.fastq_split/D1.fastq")).unwrap();
    done(at, &arguments);
    assert_eq!(
        files(&at.join("plate.fastq_split"), ""),
        BTreeSet::from(["D1.fastq".to_string(), "D3.fastq".to_string()])
    );
}
