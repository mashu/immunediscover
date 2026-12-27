//! The record of a run, and what a run does to the files around it.
//!
//! A command that is run a second time on the same files with the same
//! settings computes nothing; any change makes it compute anew. The
//! record knows what a run read and wrote because the run said so, not
//! from the names of the files. A run that stops removes nothing but
//! what it was writing itself, and a run that ends well removes only
//! what the earlier run of the same result wrote and it did not write
//! again.

mod common;

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::process::{Command, Output, Stdio};

use common::*;
use immunediscover::io::lock::Lock;

const PROGRAM: &str = env!("CARGO_BIN_EXE_immunediscover");
const EXACT: [&str; 7] = [
    "search",
    "exact",
    "demux.tsv.gz",
    "db.fasta",
    "exact.tsv",
    "-g",
    "V",
];

fn exact(dir: &Path, more: &[&str]) -> String {
    let arguments: Vec<&str> = EXACT.iter().chain(more).copied().collect();
    printed(&run(dir, &arguments))
}

fn bytes(dir: &Path, name: &str) -> Vec<u8> {
    std::fs::read(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn gzipped(content: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(content).unwrap();
    encoder.finish().unwrap()
}

/// Every file below `dir` with its bytes: what a folder holds, to be
/// compared before and after a run. A folder is listed with a `/` at
/// its end.
fn folder(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    fn walk(at: &Path, below: &str, found: &mut BTreeMap<String, Vec<u8>>) {
        for entry in std::fs::read_dir(at).unwrap() {
            let entry = entry.unwrap();
            let name = format!("{below}{}", entry.file_name().to_str().unwrap());
            if entry.file_type().unwrap().is_dir() {
                found.insert(format!("{name}/"), Vec::new());
                walk(&entry.path(), &format!("{name}/"), found);
            } else {
                found.insert(name, std::fs::read(entry.path()).unwrap());
            }
        }
    }
    let mut found = BTreeMap::new();
    walk(dir, "", &mut found);
    found
}

fn names(files: &BTreeMap<String, Vec<u8>>) -> Vec<&str> {
    files.keys().map(String::as_str).collect()
}

/// The folder holds the files it held, byte for byte, and no other.
fn assert_untouched(dir: &Path, before: &BTreeMap<String, Vec<u8>>, said: &str) {
    let after = folder(dir);
    assert_eq!(
        names(&after),
        names(before),
        "the files of the folder\n{said}"
    );
    for (name, held) in before {
        assert!(after[name] == *held, "{name} is not what it was\n{said}");
    }
}

/// The rows of a record: `(what, value, md5, bytes)`.
fn record(dir: &Path, name: &str) -> Vec<(String, String, String, String)> {
    let text = text(dir, name);
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("what\tvalue\tmd5\tbytes"));
    lines
        .map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            assert_eq!(cells.len(), 4, "{line}");
            (
                cells[0].to_string(),
                cells[1].to_string(),
                cells[2].to_string(),
                cells[3].to_string(),
            )
        })
        .collect()
}

/// The values of the rows `what` of a record: the files it lists as
/// `read` or as `wrote`.
fn listed(dir: &Path, name: &str, what: &str) -> Vec<String> {
    record(dir, name)
        .into_iter()
        .filter(|row| row.0 == what)
        .map(|row| row.1)
        .collect()
}

/// The build of the program, as `--version` shows it: 16 digits.
fn build() -> String {
    let dir = tempfile::tempdir().unwrap();
    let shown = printed(&run(dir.path(), &["--version"]));
    let prefix = format!(
        "immunediscover {} (Rust), build ",
        env!("CARGO_PKG_VERSION")
    );
    let build = shown
        .trim()
        .strip_prefix(&prefix)
        .unwrap_or_else(|| panic!("{shown}"));
    assert!(
        build.len() == 16 && build.bytes().all(|b| b.is_ascii_hexdigit()),
        "{shown}"
    );
    build.to_string()
}

/// The program as a record names it.
fn program() -> String {
    format!(
        "immunediscover {}, build {}",
        env!("CARGO_PKG_VERSION"),
        build()
    )
}

/// The plate of `tests/common` with one more read that carries no
/// indices, so that a file of reads without a donor is written.
fn plate_with_a_read_left_over(dir: &Path) -> Plate {
    let plate = Plate::generate();
    plate.write(dir);
    let mut reads = text(dir, "plate.fastq");
    let stray = "T".repeat(120);
    reads.push_str(&format!("@stray\n{stray}\n+\n{}\n", "I".repeat(120)));
    write(dir, "plate.fastq", reads);
    plate
}

const DEMULTIPLEX: [&str; 5] = [
    "preprocess",
    "demultiplex",
    "plate.fastq",
    "indices.tsv",
    "demux.tsv",
];

/// The files `preprocess demultiplex ... demux.tsv` writes for a plate
/// with reads left over: the table, its index, the table of the wells,
/// what became of the reads, and the reads without a donor.
const DEMULTIPLEXED: [&str; 5] = [
    "demux.tsv.gz",
    "demux.tsv.gz.gzi",
    "demux.tsv.reads.tsv",
    "demux.tsv.unassigned.fastq.gz",
    "demux.tsv.wells.tsv",
];

#[test]
fn a_result_that_is_already_there_is_not_computed_again() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let first = exact(at, &["--no-plot"]);
    assert!(
        first.contains("The alleles that were found are written to"),
        "{first}"
    );
    assert!(!first.contains("already there"), "{first}");

    // The record: how it is laid out, the program with its build, the
    // folder of the run seen from the record, the command without the
    // options that leave the result as it is, and every file with its
    // checksum and size.
    let rows = record(at, "exact.tsv.run.tsv");
    let head: Vec<(&str, &str)> = rows[..4]
        .iter()
        .map(|row| (row.0.as_str(), row.1.as_str()))
        .collect();
    let (program, command) = (program(), EXACT.join(" "));
    assert_eq!(
        head,
        [
            ("layout", "2"),
            ("program", program.as_str()),
            ("folder", "."),
            ("command", command.as_str()),
        ]
    );
    assert!(rows[..4]
        .iter()
        .all(|row| row.2.is_empty() && row.3.is_empty()));
    let files: Vec<(&str, &str)> = rows[4..]
        .iter()
        .map(|row| (row.0.as_str(), row.1.as_str()))
        .collect();
    assert_eq!(
        files,
        [
            ("read", "db.fasta"),
            ("read", "demux.tsv.gz"),
            ("wrote", "exact.tsv.gz")
        ]
    );
    for row in &rows[4..] {
        let (md5, size) =
            immunediscover::io::record::md5_of(&at.join(&row.1)).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(
            (row.2.as_str(), row.3.as_str()),
            (md5.as_str(), size.to_string().as_str())
        );
        assert_eq!(row.2.len(), 32, "{row:?}");
    }

    // The same command: nothing is computed, nothing is written, and the
    // run ends well. Options that leave the result as it is change nothing.
    let before = folder(at);
    for more in [&[][..], &["--no-plot", "--color", "never"][..]] {
        let said = exact(at, more);
        assert!(said.contains("exact.tsv.gz is already there"), "{said}");
        assert!(said.contains("add --again"), "{said}");
        assert!(
            !said.contains("The alleles that were found are written to"),
            "{said}"
        );
    }
    let mut after = folder(at);
    // The log says so too, and is the one file that has grown.
    let log = String::from_utf8(after.remove("immunediscover.log").unwrap()).unwrap();
    assert!(log.contains("exact.tsv.gz is already there"), "{log}");
    let mut before = before;
    before.remove("immunediscover.log");
    assert!(after == before);

    // Asked to compute it anew, it does, and gives the same bytes.
    let said = exact(at, &["--again", "--no-plot"]);
    assert!(
        said.contains("The alleles that were found are written to"),
        "{said}"
    );
    assert!(bytes(at, "exact.tsv.gz") == before["exact.tsv.gz"]);
}

#[test]
fn any_change_makes_the_command_compute_anew() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    exact(at, &["--no-plot"]);
    let computed = |said: &str, why: &str| {
        assert!(
            said.contains("The alleles that were found are written to"),
            "{said}"
        );
        assert!(said.contains(why), "expected \"{why}\" in:\n{said}");
    };

    // Another setting.
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "the command or its settings are other ones");
    assert!(exact(at, &["-c", "3"]).contains("already there"));

    // A file that is read has changed: one allele more in the database.
    let mut database = text(at, "db.fasta");
    database.push_str(">IGHV9-9*01\nACGTACGTACGTACGTACGTACGTACGTACGT\n");
    write(at, "db.fasta", database);
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "db.fasta has changed");
    assert!(exact(at, &["-c", "3"]).contains("already there"));

    // The result was changed, and then removed.
    write(at, "exact.tsv.gz", "not the result");
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "exact.tsv.gz has changed");
    std::fs::remove_file(at.join("exact.tsv.gz")).unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "exact.tsv.gz is not there any more");

    // A record that is laid out otherwise.
    let record = text(at, "exact.tsv.run.tsv");
    let without_layout: String = record
        .lines()
        .filter(|line| !line.starts_with("layout\t"))
        .map(|line| format!("{line}\n"))
        .collect();
    write(at, "exact.tsv.run.tsv", without_layout);
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(
        &said,
        "it is not laid out as this program writes its records",
    );

    // A file that is no record is not written over: the run is refused.
    write(at, "exact.tsv.run.tsv", "something else\n");
    let said = failed(at, &exact_with(&["--no-plot", "-c", "3"]));
    assert!(
        said.contains("this is no record of immunediscover"),
        "{said}"
    );
    assert_eq!(text(at, "exact.tsv.run.tsv"), "something else\n");
}

/// The record lists what the run wrote because the run wrote it: every
/// file of a step, whatever its name, and no file that merely lies
/// beside them. A result is there only while all of them are there.
#[test]
fn every_file_a_step_writes_is_in_its_record() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    // Files of the user beside the result, with names like its own.
    write(at, "demux.tsv.notes.txt", "my notes\n");
    write(at, "demux.tsv.gz.bak", "a copy\n");
    run(at, &DEMULTIPLEX);
    assert_eq!(listed(at, "demux.tsv.run.tsv", "wrote"), DEMULTIPLEXED);
    assert_eq!(
        listed(at, "demux.tsv.run.tsv", "read"),
        ["indices.tsv", "plate.fastq"]
    );
    let said = printed(&run(at, &DEMULTIPLEX));
    assert!(said.contains("are already there"), "{said}");

    // A file of the user decides nothing, changed or gone.
    write(at, "demux.tsv.notes.txt", "more notes\n");
    std::fs::remove_file(at.join("demux.tsv.gz.bak")).unwrap();
    let said = printed(&run(at, &DEMULTIPLEX));
    assert!(said.contains("are already there"), "{said}");

    // The table of the wells is one of the files of the result: when it
    // is gone the result is not there, and the run writes it again.
    let wells = bytes(at, "demux.tsv.wells.tsv");
    std::fs::remove_file(at.join("demux.tsv.wells.tsv")).unwrap();
    let said = printed(&run(at, &DEMULTIPLEX));
    assert!(
        said.contains("demux.tsv.wells.tsv is not there any more"),
        "{said}"
    );
    assert!(!said.contains("already there"), "{said}");
    assert!(bytes(at, "demux.tsv.wells.tsv") == wells);
}

/// A command whose arguments name the same files is the same command,
/// however the names are spelt: `demux.tsv` and `demux.tsv.gz` are one
/// result, `./plate.fastq` and `plate.fastq` one file. Another file, be
/// it a copy, is another command.
#[test]
fn the_same_files_under_other_names_are_the_same_command() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    std::fs::create_dir(at.join("below")).unwrap();
    let demultiplex = |names: [&str; 3]| {
        let arguments: Vec<&str> = DEMULTIPLEX[..2].iter().copied().chain(names).collect();
        printed(&run(at, &arguments))
    };
    assert!(!demultiplex(["plate.fastq", "indices.tsv", "demux.tsv"]).contains("already there"));
    for names in [
        ["plate.fastq", "indices.tsv", "demux.tsv.gz"],
        ["./plate.fastq", "./indices.tsv", "./demux.tsv"],
        [
            "below/../plate.fastq",
            "indices.tsv",
            "below/../demux.tsv.gz",
        ],
    ] {
        let said = demultiplex(names);
        assert!(said.contains("are already there"), "{names:?}: {said}");
    }
    std::fs::copy(at.join("indices.tsv"), at.join("sheet.tsv")).unwrap();
    for names in [
        ["plate.fastq", "sheet.tsv", "demux.tsv"],
        ["plate.fastq", "indices.tsv", "demux.tsv.gz"],
    ] {
        let said = demultiplex(names);
        assert!(
            said.contains("the command or its settings are other ones"),
            "{names:?}: {said}"
        );
    }
}

/// A result that is written compressed is named without `.gz`:
/// `exact.tsv` and `exact.tsv.gz` give one result, one record and the
/// same files beside it, and a run with the other name is the same run.
/// Nothing is written under the name without `.gz`, so a file of that
/// name that is read, or the log, is no reason to refuse the run where
/// the result was given with `.gz`; under the name that was given, or
/// the name of the file that is written, it is.
#[test]
fn a_compressed_result_is_one_result_with_and_without_its_ending() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let exact = |output: &str, more: &[&str]| {
        let mut arguments = EXACT.to_vec();
        arguments[4] = output;
        arguments.extend(more);
        quiet(at, &arguments)
    };
    let said = exact("exact.tsv", &[]);
    assert!(!said.contains("already there"), "{said}");
    for output in ["exact.tsv.gz", "./exact.tsv", "exact.tsv"] {
        let said = exact(output, &[]);
        assert!(
            said.contains("exact.tsv.gz is already there") && said.contains("exact.tsv.run.tsv)"),
            "{output}: {said}"
        );
    }
    // Anew under the other name, the record of this result is replaced.
    let said = exact("exact.tsv.gz", &["--again"]);
    assert!(
        said.contains("The alleles that were found are written to"),
        "{said}"
    );
    let records: Vec<String> = folder(at)
        .into_keys()
        .filter(|name| name.starts_with("exact") && name.ends_with(".run.tsv"))
        .collect();
    assert_eq!(records, ["exact.tsv.run.tsv"]);
    assert_eq!(listed(at, "exact.tsv.run.tsv", "wrote"), ["exact.tsv.gz"]);

    // A table that is read under the name without `.gz`.
    let table = "allele_name\tsequence\nA\tACGTACGTAAAA\nB\tTTTTGGGGCCCC\n";
    write(at, "t.tsv", table);
    write(at, "x.fasta", ">x\nTTTTGGGGCCCC\n");
    let exclude = |table: &'static str, output: &'static str| {
        ["table", "exclude", table, output, "--fasta", "x.fasta"]
    };
    let said = quiet(at, &exclude("t.tsv", "t.tsv.gz"));
    assert!(said.contains("1 kept: t.tsv.gz"), "{said}");
    assert!(at.join("t.tsv.run.tsv").exists());
    assert_eq!(text(at, "t.tsv"), table);
    // Under the name that was given, or that of the file that is written.
    let said = refused(at, &exclude("t.tsv", "t.tsv"));
    assert!(
        said.contains("t.tsv (output): this is also an input file"),
        "{said}"
    );
    let said = refused(at, &exclude("t.tsv.gz", "t.tsv"));
    assert!(
        said.contains("t.tsv.gz (output): this is also an input file"),
        "{said}"
    );
    // The log under the name without `.gz`, and under the name given.
    let logged = |log: &'static str, output: &'static str| {
        let mut arguments = vec!["--log", log];
        arguments.extend(exclude("t.tsv", output));
        arguments
    };
    let said = printed(&run(at, &logged("v.tsv", "v.tsv.gz")));
    assert!(said.contains("1 kept: v.tsv.gz"), "{said}");
    assert!(text(at, "v.tsv").contains("table exclude"));
    let said = failed(at, &logged("w.tsv", "w.tsv"));
    assert!(said.contains("w.tsv (log):"), "{said}");
}

/// A second result named by an option is in the record as well, and the
/// command is not done while it is missing. Two results cannot have one
/// name. A command that stops with an error leaves no record.
#[test]
fn every_result_of_a_command_is_in_its_record() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    exact(at, &["--no-plot"]);
    let haplotypes = [
        "analyze",
        "haplotypes",
        "exact.tsv.gz",
        "haplotypes.tsv",
        "--donors-output",
        "donors.tsv",
        "--pairs-output",
        "pairs.tsv",
    ];
    run(at, &haplotypes);
    assert_eq!(
        listed(at, "haplotypes.tsv.run.tsv", "wrote"),
        ["donors.tsv", "haplotypes.tsv", "pairs.tsv"]
    );
    assert!(printed(&run(at, &haplotypes)).contains("are already there"));
    std::fs::remove_file(at.join("donors.tsv")).unwrap();
    let said = printed(&run(at, &haplotypes));
    assert!(said.contains("donors.tsv is not there any more"), "{said}");
    assert!(at.join("donors.tsv").is_file());

    // Two results under one name, said before anything is computed.
    let before = folder(at);
    for (donors, pairs) in [
        ("both.tsv", "both.tsv"),
        ("both.tsv", "./both.tsv"),
        ("other.tsv", "other.tsv"),
    ] {
        let said = refused(
            at,
            &[
                "analyze",
                "haplotypes",
                "exact.tsv.gz",
                "other.tsv",
                "--donors-output",
                donors,
                "--pairs-output",
                pairs,
            ],
        );
        assert!(
            said.contains(
                "(output): another result of the command is written under this name as well"
            ),
            "{said}"
        );
        assert!(!said.contains("Loaded"), "{said}");
        assert_untouched(at, &before, &said);
    }

    // A command that stops with an error leaves no record.
    let said = failed(
        at,
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "missing.fasta",
            "no.tsv",
            "-g",
            "V",
        ],
    );
    assert!(said.contains("missing.fasta"), "{said}");
    assert!(!at.join("no.tsv.run.tsv").exists());
}

// ---------------------------------------------------------------------
// A run that stops removes nothing it did not write.
//
// Each of these chains of commands once ended with files gone that no
// run had written: the reads of a plate, a table that was read, notes
// and copies of the user. After the run that stops, every file of the
// folder is there byte for byte, and the earlier run is still the one
// whose result is there.
// ---------------------------------------------------------------------

/// Reads that end in the middle of a read: the run stops while it
/// writes.
fn cut_off(reads: &str) -> String {
    format!("{reads}@cut\nACGTACGTACGTACGTACGT\n+\nIII\n")
}

/// The result is named like the reads without their ending, and a
/// packed copy of the reads lies beside them. A second run on reads
/// that are cut off stops while it writes.
#[test]
fn a_run_that_stops_while_it_writes_leaves_the_reads_of_the_plate() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    let reads = text(at, "plate.fastq");
    write(at, "plate.fastq.gz", gzipped(reads.as_bytes()));
    write(at, "cut.fastq", cut_off(&reads));
    let demultiplex =
        |reads: &'static str| ["preprocess", "demultiplex", reads, "indices.tsv", "plate"];

    quiet(at, &demultiplex("plate.fastq"));
    // What the run wrote, and nothing it only found there.
    assert_eq!(
        listed(at, "plate.run.tsv", "wrote"),
        [
            "plate.gz",
            "plate.gz.gzi",
            "plate.reads.tsv",
            "plate.unassigned.fastq.gz",
            "plate.wells.tsv"
        ]
    );
    let before = folder(at);
    let said = refused(at, &demultiplex("cut.fastq"));
    assert!(said.contains("cut.fastq: read"), "{said}");
    assert_untouched(at, &before, &said);
    let said = quiet(at, &demultiplex("plate.fastq"));
    assert!(said.contains("are already there"), "{said}");
}

/// The reads are packed, one file of the result was removed by the
/// user, and the command is given again with a value that is refused.
#[test]
fn a_run_that_is_refused_leaves_the_reads_and_the_earlier_result() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    let reads = text(at, "plate.fastq");
    std::fs::remove_file(at.join("plate.fastq")).unwrap();
    write(at, "plate.fastq.gz", gzipped(reads.as_bytes()));
    let demultiplex = [
        "preprocess",
        "demultiplex",
        "plate.fastq.gz",
        "indices.tsv",
        "plate",
    ];
    quiet(at, &demultiplex);
    assert_eq!(
        listed(at, "plate.run.tsv", "read"),
        ["indices.tsv", "plate.fastq.gz"]
    );

    // The file of reads without a donor is not needed and is removed;
    // then a pattern that names no donor, and one that is no pattern.
    std::fs::remove_file(at.join("plate.unassigned.fastq.gz")).unwrap();
    let before = folder(at);
    for (pattern, why) in [
        ("nobody", "--donor-pattern"),
        ("D1(", "is not a valid pattern"),
    ] {
        let said = refused(
            at,
            &[&demultiplex[..], &["--donor-pattern", pattern]].concat(),
        );
        assert!(said.contains(why), "{said}");
        assert_untouched(at, &before, &said);
    }

    // The same with the file moved away instead, under another name.
    quiet(at, &demultiplex);
    std::fs::rename(
        at.join("plate.unassigned.fastq.gz"),
        at.join("moved_away.fastq.gz"),
    )
    .unwrap();
    let before = folder(at);
    let said = refused(
        at,
        &[&demultiplex[..], &["--donor-pattern", "D1("]].concat(),
    );
    assert_untouched(at, &before, &said);
}

/// A merged database with an index and notes of the user beside it;
/// then a merge that is refused because a name stands for two
/// sequences.
#[test]
fn a_merge_that_is_refused_leaves_the_database_and_what_lies_beside_it() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "a.fa", ">IGHV1-1*01\nACGTACGTAAACGTACGTAA\n");
    write(at, "b.fa", ">IGHV1-2*01\nACGTACGTCCACGTACGTCC\n");
    // The name of the first file for another sequence.
    write(at, "c.fa", ">IGHV1-1*01\nTTTTACGTCCACGTACGTCC\n");
    write(at, "db.fasta.notes.txt", "where the sequences came from\n");

    quiet(at, &["fasta", "merge", "a.fa", "db.fasta"]);
    // As a program that indexes FASTA files would write it.
    write(at, "db.fasta.fai", "IGHV1-1*01\t20\t12\t20\t21\n");
    quiet(at, &["fasta", "merge", "a.fa", "b.fa", "db.fasta"]);
    assert_eq!(listed(at, "db.fasta.run.tsv", "wrote"), ["db.fasta"]);
    assert_eq!(listed(at, "db.fasta.run.tsv", "read"), ["a.fa", "b.fa"]);
    write(
        at,
        "db.fasta.fai",
        "IGHV1-1*01\t20\t12\t20\t21\nIGHV1-2*01\t20\t45\t20\t21\n",
    );

    let before = folder(at);
    let refusal = ["fasta", "merge", "a.fa", "b.fa", "c.fa", "db.fasta"];
    let said = refused(at, &refusal);
    assert!(said.contains("stands for different sequences"), "{said}");
    assert_untouched(at, &before, &said);
    let said = quiet(at, &["fasta", "merge", "a.fa", "b.fa", "db.fasta"]);
    assert!(said.contains("db.fasta is already there"), "{said}");

    // The user adds a sequence to the database by hand: it is no longer
    // what the earlier run wrote, and it stays all the same.
    let mut database = text(at, "db.fasta");
    database.push_str(">IGHV9-9*01\nGGGGACGTCCACGTACGTCC\n");
    write(at, "db.fasta", database);
    let before = folder(at);
    let said = refused(at, &refusal);
    assert_untouched(at, &before, &said);
    // Nor is it written over by a merge that would work: it is no
    // longer the file the earlier merge wrote.
    let said = refused(at, &["fasta", "merge", "a.fa", "b.fa", "db.fasta"]);
    assert!(said.contains("no result of `fasta merge`"), "{said}");
    assert_untouched(at, &before, &said);
}

/// The result of `table exclude` is named like the table that is read
/// without its ending, and notes lie beside both. The second run stops
/// on a FASTA file that holds a letter that is no base.
#[test]
fn a_table_command_that_stops_leaves_the_table_it_read() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "plate1.tsv",
        "donor\tallele_name\tsequence\talt\nD1\tIGHV1*01\tACGTACGTAA\tAC\nD2\tIGHV1*02\tACGTACGTCC\t\nD3\tIGHV1*03\tACGTACGTGG\tGG\n",
    );
    write(at, "plate1_notes.txt", "my notes\n");
    write(at, "db.fasta", ">X\nACGTAC-GTAA\n");
    let first = ["table", "exclude", "plate1.tsv", "plate1", "--donors", "D1"];
    quiet(at, &first);
    assert_eq!(listed(at, "plate1.run.tsv", "wrote"), ["plate1.gz"]);
    assert_eq!(listed(at, "plate1.run.tsv", "read"), ["plate1.tsv"]);
    assert_eq!(
        unpacked(at, "plate1.gz"),
        "donor\tallele_name\tsequence\talt\nD2\tIGHV1*02\tACGTACGTCC\t\nD3\tIGHV1*03\tACGTACGTGG\tGG\n"
    );

    let before = folder(at);
    let said = refused(
        at,
        &[
            "table",
            "exclude",
            "plate1.tsv",
            "plate1",
            "--fasta",
            "db.fasta",
            "-s",
            "alt",
        ],
    );
    assert!(said.contains("db.fasta") && said.contains("'-'"), "{said}");
    assert_untouched(at, &before, &said);
    let said = quiet(at, &first);
    assert!(said.contains("plate1.gz is already there"), "{said}");
}

/// The index of a table that `table exclude` wrote was moved away;
/// then a run that is refused before it writes.
#[test]
fn a_run_that_is_refused_leaves_a_result_of_which_a_file_is_missing() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    quiet(
        at,
        &[
            "table",
            "exclude",
            "demux.tsv.gz",
            "kept.tsv",
            "--donors",
            "D01",
        ],
    );
    assert_eq!(
        listed(at, "kept.tsv.run.tsv", "wrote"),
        ["kept.tsv.gz", "kept.tsv.gz.gzi"]
    );
    std::fs::rename(at.join("kept.tsv.gz.gzi"), at.join("moved_index")).unwrap();
    write(at, "gapped.fasta", ">A*01\nACG-T\n");
    let before = folder(at);
    let said = refused(
        at,
        &[
            "table",
            "exclude",
            "demux.tsv.gz",
            "kept.tsv",
            "--fasta",
            "gapped.fasta",
            "-s",
            "genomic_sequence",
            "-n",
            "name",
        ],
    );
    assert!(
        said.contains("gapped.fasta") && said.contains("'-'"),
        "{said}"
    );
    assert_untouched(at, &before, &said);
}

/// The user keeps a copy of a collected table beside it, under a name
/// that begins with the name of the table. A later collection stops on
/// a table that is broken.
#[test]
fn a_collection_that_stops_leaves_the_copy_the_user_made() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::create_dir(at.join("plates")).unwrap();
    write(at, "plates/a.tsv.gz", gzipped(b"donor\tcount\nA\t1\n"));
    write(at, "plates/b.tsv.gz", gzipped(b"donor\tcount\nB\t2\n"));
    let collect = [
        "--log",
        "run.log",
        "--no-plot",
        "table",
        "collect",
        "plates/*.tsv.gz",
        "all.tsv",
    ];
    run(at, &collect);
    std::fs::copy(at.join("all.tsv.gz"), at.join("all.tsv.gz.bak")).unwrap();
    write(at, "plates/c.tsv.gz", gzipped(b"donor\tcount\nC\t3\n"));
    run(at, &collect);
    assert_eq!(listed(at, "all.tsv.run.tsv", "wrote"), ["all.tsv.gz"]);
    assert_eq!(
        listed(at, "all.tsv.run.tsv", "read"),
        ["plates/a.tsv.gz", "plates/b.tsv.gz", "plates/c.tsv.gz"]
    );

    // A fourth table with a row of three fields under two names.
    let mut broken = String::from("donor\tcount\n");
    for donor in 1..10 {
        broken.push_str(&format!("D{donor}\t4\n"));
    }
    broken.push_str("three\tfields\there\n");
    write(at, "plates/d.tsv.gz", gzipped(broken.as_bytes()));
    // The log of the folder is the one file that grows.
    let without_the_log = |at: &Path| {
        let mut files = folder(at);
        files.remove("run.log");
        files
    };
    let before = without_the_log(at);
    let said = failed(at, &collect);
    assert!(said.contains("plates/d.tsv.gz"), "{said}");
    let after = without_the_log(at);
    assert_eq!(names(&after), names(&before), "{said}");
    assert!(after == before, "{said}");
    assert!(text(at, "run.log").contains("plates/d.tsv.gz"));

    // Without the broken table the collection of the three is the one
    // that is there.
    std::fs::remove_file(at.join("plates/d.tsv.gz")).unwrap();
    let said = printed(&run(at, &collect));
    assert!(said.contains("all.tsv.gz is already there"), "{said}");
}

/// A run that fails after it has finished some of its files puts none
/// of them in place: the earlier result is whole, and nothing of the
/// failed run is left under any name.
#[test]
fn a_run_that_fails_after_it_finished_some_files_puts_none_in_place() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    quiet(at, &DEMULTIPLEX);
    // Something lies in the way of the last file the command writes:
    // the table, its index and the table of the wells are finished by
    // then.
    std::fs::create_dir(at.join("demux.tsv.reads.tsv.part")).unwrap();
    let before = folder(at);
    let said = refused(at, &[&DEMULTIPLEX[..], &["-l", "5"]].concat());
    assert!(
        said.contains("demux.tsv.reads.tsv.part: until the file demux.tsv.reads.tsv is complete it is kept under this name"),
        "{said}"
    );
    // The run had got as far as writing: it says how many reads it gave
    // to donors.
    assert!(said.contains("given to a donor"), "{said}");
    assert_untouched(at, &before, &said);
    let said = quiet(at, &DEMULTIPLEX);
    assert!(said.contains("are already there"), "{said}");
}

// ---------------------------------------------------------------------
// A run that ends well removes what the earlier run of its result wrote
// and it did not write again, and nothing else.
// ---------------------------------------------------------------------

/// The earlier run wrote a file of reads without a donor; the new run is
/// asked for none. The file is removed while it is what the earlier run
/// wrote. A file of that name that has changed since stays, and so do
/// the user's files of similar names.
#[test]
fn a_run_removes_what_the_earlier_run_wrote_and_it_does_not_write_again() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    let without = [&DEMULTIPLEX[..], &["--no-unassigned"]].concat();
    quiet(at, &DEMULTIPLEX);
    write(at, "demux.tsv.unassigned.fastq.gz.notes", "mine\n");
    write(at, "demux.tsv.unassigned.fastq", "mine as well\n");
    let before = folder(at);

    let said = quiet(at, &without);
    assert!(
        said.contains("Removed what the earlier run of this result wrote and this run did not write again: demux.tsv.unassigned.fastq.gz\n"),
        "{said}"
    );
    let after = folder(at);
    let gone: Vec<&str> = names(&before)
        .into_iter()
        .filter(|name| !after.contains_key(*name))
        .collect();
    assert_eq!(gone, ["demux.tsv.unassigned.fastq.gz"], "{said}");
    assert_eq!(after.len() + 1, before.len(), "no file was added\n{said}");
    assert_eq!(after["demux.tsv.unassigned.fastq.gz.notes"], b"mine\n");
    assert_eq!(after["demux.tsv.unassigned.fastq"], b"mine as well\n");
    assert_eq!(
        listed(at, "demux.tsv.run.tsv", "wrote"),
        [
            DEMULTIPLEXED[0],
            DEMULTIPLEXED[1],
            DEMULTIPLEXED[2],
            DEMULTIPLEXED[4]
        ]
    );

    // The file is written again, and then changed by the user: it is no
    // longer what a run wrote, and it stays.
    quiet(at, &DEMULTIPLEX);
    assert_eq!(listed(at, "demux.tsv.run.tsv", "wrote"), DEMULTIPLEXED);
    write(
        at,
        "demux.tsv.unassigned.fastq.gz",
        "what the user put there\n",
    );
    let said = quiet(at, &without);
    assert!(
        said.contains("Left as it is: demux.tsv.unassigned.fastq.gz. The earlier run of this result wrote it, this run did not, and it has changed since"),
        "{said}"
    );
    assert!(!said.contains("Removed"), "{said}");
    assert_eq!(
        text(at, "demux.tsv.unassigned.fastq.gz"),
        "what the user put there\n"
    );
}

/// The tables a discovery writes beside its result belong to the result:
/// they are in its record, a run that does not write them removes those
/// of the earlier run, and a result of which one is gone is not there.
#[test]
fn the_tables_beside_a_discovery_belong_to_its_result() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let discover = [
        "discover",
        "alleles",
        "demux.tsv.gz",
        "db.fasta",
        "found.tsv",
        "-g",
        "V",
    ];
    let with_all = [&discover[..], &["--write-unfiltered"]].concat();
    let beside = "found.unfiltered.tsv.gz";

    quiet(at, &with_all);
    let wrote = listed(at, "found.tsv.run.tsv", "wrote");
    assert!(
        wrote.contains(&"found.tsv.gz".to_string()) && wrote.contains(&beside.to_string()),
        "{wrote:?}"
    );
    assert!(
        wrote.iter().all(|name| at.join(name).is_file()),
        "{wrote:?}"
    );
    assert_eq!(
        listed(at, "found.tsv.run.tsv", "read"),
        ["db.fasta", "demux.tsv.gz"]
    );

    // Without the option the table of the earlier run would lie beside
    // a result it does not belong to.
    let said = quiet(at, &discover);
    assert!(
        said.contains(
            "Removed what the earlier run of this result wrote and this run did not write again:"
        ) && said.contains(beside),
        "{said}"
    );
    assert!(!at.join(beside).exists());
    let wrote = listed(at, "found.tsv.run.tsv", "wrote");
    assert!(!wrote.contains(&beside.to_string()), "{wrote:?}");

    // A result of which a table is gone is not there.
    quiet(at, &with_all);
    let said = quiet(at, &with_all);
    assert!(said.contains("already there"), "{said}");
    std::fs::remove_file(at.join(beside)).unwrap();
    let said = quiet(at, &with_all);
    assert!(
        said.contains("found.unfiltered.tsv.gz is not there any more"),
        "{said}"
    );
    assert!(!said.contains("already there"), "{said}");
    assert!(at.join(beside).is_file());
}

/// A record as version 0.12.0 wrote it took every file whose name begins
/// with the name of the result for a file the run wrote: the reads of
/// the plate among them. No file is removed because such a record lists
/// it, whether the run stops or ends well.
#[test]
fn a_record_of_version_0_12_0_is_no_reason_to_remove_a_file() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    let reads = text(at, "plate.fastq");
    write(at, "plate.fastq.gz", gzipped(reads.as_bytes()));
    write(at, "cut.fastq", cut_off(&reads));
    let demultiplex =
        |reads: &'static str| vec!["preprocess", "demultiplex", reads, "indices.tsv", "plate"];
    quiet(at, &demultiplex("plate.fastq"));

    // The files are there as a run of that version left them; the record
    // is written by hand in the layout of that version, with the true
    // checksum of every file it lists.
    let row = |what: &str, name: &str| {
        let (md5, size) = immunediscover::io::record::md5_of(&at.join(name)).unwrap();
        format!("{what}\t{name}\t{md5}\t{size}\n")
    };
    let mut old = String::from(
        "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 0.12.0\t\t\ncommand\tpreprocess demultiplex plate.fastq indices.tsv plate\t\t\n",
    );
    old.push_str(&row("read", "indices.tsv"));
    let taken_for_written = [
        "plate.fastq",
        "plate.fastq.gz",
        "plate.gz",
        "plate.gz.gzi",
        "plate.reads.tsv",
        "plate.unassigned.fastq.gz",
        "plate.wells.tsv",
    ];
    for name in taken_for_written {
        old.push_str(&row("wrote", name));
    }
    write(at, "plate.run.tsv", &old);
    let before = folder(at);

    // A run that stops while it writes.
    let said = refused(at, &demultiplex("cut.fastq"));
    assert!(said.contains("cut.fastq: read"), "{said}");
    assert_untouched(at, &before, &said);

    // A run that ends well and writes less than the record lists.
    let mut fewer = demultiplex("plate.fastq");
    fewer.push("--no-unassigned");
    let said = quiet(at, &fewer);
    assert!(
        said.contains(&format!(
            "plate.run.tsv is the record of another run (it was written by immunediscover 0.12.0, this is {}): computing anew",
            program()
        )),
        "{said}"
    );
    assert!(!said.contains("Removed"), "{said}");
    let after = folder(at);
    assert_eq!(names(&after), names(&before), "{said}");
    for name in ["plate.fastq", "plate.fastq.gz", "plate.unassigned.fastq.gz"] {
        assert!(after[name] == before[name], "{name}\n{said}");
    }
    // The record is now one of this program, and lists what the run
    // wrote.
    assert_eq!(record(at, "plate.run.tsv")[0].1, "2");
    assert_eq!(
        listed(at, "plate.run.tsv", "wrote"),
        [
            "plate.gz",
            "plate.gz.gzi",
            "plate.reads.tsv",
            "plate.wells.tsv"
        ]
    );
}

/// Two programs of one version that were built from different sources
/// are two programs: the record of the one is no record of a run of the
/// other, and no reason for it to remove a file.
#[test]
fn a_record_of_another_build_is_the_record_of_another_run() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    plate_with_a_read_left_over(at);
    quiet(at, &DEMULTIPLEX);
    let this = build();
    let other = if this.starts_with('0') {
        "1111111111111111"
    } else {
        "0000000000000000"
    };
    let version = env!("CARGO_PKG_VERSION");
    let of_this_build = text(at, "demux.tsv.run.tsv");
    assert!(
        of_this_build.contains(&format!(
            "\nprogram\timmunediscover {version}, build {this}\t\t\n"
        )),
        "{of_this_build}"
    );
    let of_the_other = of_this_build.replace(&this, other);
    assert_ne!(of_the_other, of_this_build);

    write(at, "demux.tsv.run.tsv", &of_the_other);
    let said = quiet(at, &DEMULTIPLEX);
    assert!(
        said.contains(&format!(
            "demux.tsv.run.tsv is the record of another run (it was written by immunediscover {version}, build {other}, this is immunediscover {version}, build {this}): computing anew"
        )),
        "{said}"
    );
    assert!(!said.contains("already there"), "{said}");
    assert_eq!(text(at, "demux.tsv.run.tsv"), of_this_build);

    write(at, "demux.tsv.run.tsv", &of_the_other);
    let said = quiet(at, &[&DEMULTIPLEX[..], &["--no-unassigned"]].concat());
    assert!(!said.contains("Removed"), "{said}");
    assert!(at.join("demux.tsv.unassigned.fastq.gz").is_file());
}

/// The build is the fingerprint of the sources and of nothing else: not
/// of the machine, the folder or the time. It is computed here once
/// more, from the files the program was built from: the name and the
/// content of each (FNV-1a, each with its length before it), in the
/// order of the names.
#[test]
fn the_build_is_the_fingerprint_of_the_sources() {
    fn below(folder: &Path, found: &mut Vec<std::path::PathBuf>) {
        for entry in std::fs::read_dir(folder).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                below(&path, found);
            } else {
                found.push(path);
            }
        }
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    below(&root.join("src"), &mut files);
    files.extend(
        ["build.rs", "Cargo.toml", "Cargo.lock"]
            .iter()
            .map(|name| root.join(name))
            .filter(|file| file.is_file()),
    );
    let mut sources: Vec<(String, Vec<u8>)> = files
        .iter()
        .map(|file| {
            let name: Vec<&str> = file
                .strip_prefix(root)
                .unwrap()
                .iter()
                .map(|part| part.to_str().unwrap())
                .collect();
            // A line ends with a line feed, however it was checked out.
            let content = String::from_utf8(std::fs::read(file).unwrap())
                .unwrap()
                .replace("\r\n", "\n");
            (name.join("/"), content.into_bytes())
        })
        .collect();
    sources.sort();
    let mut fingerprint: u64 = 0xcbf2_9ce4_8422_2325;
    let mut add = |bytes: &[u8]| {
        for byte in bytes {
            fingerprint = (fingerprint ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3);
        }
    };
    for (name, content) in &sources {
        add(&(name.len() as u64).to_le_bytes());
        add(name.as_bytes());
        add(&(content.len() as u64).to_le_bytes());
        add(content);
    }
    assert_eq!(build(), format!("{fingerprint:016x}"));
}

/// The names in a record are meant from the folder its run was made in.
/// From another folder the same names are other files: the record is
/// then the record of another run, and no file is removed for it. A
/// folder of results that is moved as a whole stays what it was.
#[test]
fn a_record_stands_for_the_folder_its_run_was_made_in() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path().join("project");
    for folder in ["one", "other", "shared"] {
        std::fs::create_dir_all(at.join(folder)).unwrap();
    }
    write(&at, "t.tsv", "donor\tallele_name\nD1\tA*01\nD2\tA*02\n");
    let exclude = [
        "table",
        "exclude",
        "../t.tsv",
        "../shared/kept.tsv",
        "--donors",
        "D2",
    ];
    // The donors that were left out go to a second table, which lies in
    // the folder of the run.
    let with_second = [&exclude[..], &["--excluded", "gone.tsv"]].concat();
    let folder_of_the_run = |at: &Path| -> String {
        record(at, "shared/kept.tsv.run.tsv")
            .into_iter()
            .find(|row| row.0 == "folder")
            .unwrap()
            .1
    };

    quiet(&at.join("one"), &with_second);
    assert_eq!(folder_of_the_run(&at), "../one");
    assert_eq!(
        listed(&at, "shared/kept.tsv.run.tsv", "wrote"),
        ["../shared/kept.tsv.gz", "gone.tsv.gz"]
    );
    assert_eq!(
        unpacked(&at, "one/gone.tsv.gz"),
        "donor\tallele_name\nD2\tA*02\n"
    );

    // The user has a copy of that second table in another folder, and
    // runs the command there without it. From there `gone.tsv.gz` is the
    // copy, with the very bytes the record has for that name.
    std::fs::copy(at.join("one/gone.tsv.gz"), at.join("other/gone.tsv.gz")).unwrap();
    let before = folder(&at);
    let said = quiet(&at.join("other"), &exclude);
    assert!(
        said.contains("../shared/kept.tsv.run.tsv is the record of another run (it was written by a run in another folder, so the files it names are not the files of this run): computing anew"),
        "{said}"
    );
    assert!(!said.contains("Removed"), "{said}");
    let after = folder(&at);
    for name in ["other/gone.tsv.gz", "one/gone.tsv.gz", "t.tsv"] {
        assert!(after[name] == before[name], "{name}\n{said}");
    }
    assert_eq!(folder_of_the_run(&at), "../other");
    assert_eq!(
        listed(&at, "shared/kept.tsv.run.tsv", "wrote"),
        ["../shared/kept.tsv.gz"]
    );

    // In the folder of the earlier run, the run that writes less leaves
    // what that run wrote under a name of its own, which is not named
    // after the result and may be the result of another run by now. It
    // says so, and nothing in the other folder is touched.
    quiet(&at.join("one"), &with_second);
    let said = quiet(&at.join("one"), &exclude);
    assert!(
        said.contains("Left as it is: gone.tsv.gz. The earlier run of this result wrote it, this run did not, and it is not named after the result, so it may belong to another one"),
        "{said}"
    );
    assert!(!said.contains("Removed"), "{said}");
    assert!(at.join("one/gone.tsv.gz").exists());
    assert!(folder(&at)["other/gone.tsv.gz"] == before["other/gone.tsv.gz"]);

    // Moved as a whole, the folders are what they were to each other.
    quiet(&at.join("one"), &with_second);
    let moved = dir.path().join("moved");
    std::fs::rename(&at, &moved).unwrap();
    let said = quiet(&moved.join("one"), &with_second);
    assert!(said.contains("are already there"), "{said}");
}

// ---------------------------------------------------------------------
// What a run reads, as it was read.
// ---------------------------------------------------------------------

/// Bases of a genome, made from a fixed seed.
fn bases(seed: u64, length: usize) -> String {
    Generator(seed).sequence(length)
}

/// Two genomes and a table with one candidate: in genome A the candidate
/// lies on chromosome 14 from base 1001, in genome B on chromosome 2
/// from base 501. Returns the two genomes as FASTA text.
fn two_genomes(dir: &Path) -> (String, String) {
    let (a, b) = (bases(11, 3000), bases(29, 3000));
    let candidate = &a[1000..1300];
    write(
        dir,
        "cands.tsv",
        format!("allele_name\tsequence\nIGHV1-1*01_S0001\t{candidate}\n"),
    );
    (
        format!(">chr14 A\n{a}\n"),
        format!(">chr2 B\n{}{candidate}{}\n", &b[..500], &b[800..]),
    )
}

const GENOME_FROM_STANDARD_INPUT: [&str; 7] = [
    "--no-log",
    "--no-plot",
    "search",
    "genome",
    "cands.tsv",
    "located.tsv",
    "-",
];

/// Run `immunediscover <arguments>` with `input` on its standard input.
fn with_input(dir: &Path, arguments: &[&str], input: &str) -> Output {
    let mut child = Command::new(PROGRAM)
        .args(arguments)
        .current_dir(dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the program starts");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

/// Where `search genome` put the one candidate: chromosome and start.
fn place(dir: &Path) -> (String, String) {
    let table = unpacked(dir, "located.tsv.gz");
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let cell = |name: &str| row[header.iter().position(|column| *column == name).unwrap()];
    (
        cell("genome_chromosome").to_string(),
        cell("genome_start").to_string(),
    )
}

/// What comes on standard input cannot be read a second time: the record
/// says that it was read, without a checksum, and the same command with
/// another genome on standard input computes anew.
#[test]
fn a_run_that_reads_standard_input_is_never_already_there() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let (a, b) = two_genomes(at);
    let first = with_input(at, &GENOME_FROM_STANDARD_INPUT, &a);
    assert!(first.status.success(), "{}", printed(&first));
    assert_eq!(place(at), ("14".to_string(), "1001".to_string()));
    let rows = record(at, "located.tsv.run.tsv");
    let files: Vec<(&str, &str, bool)> = rows
        .iter()
        .filter(|row| row.0 == "read" || row.0 == "wrote")
        .map(|row| {
            (
                row.0.as_str(),
                row.1.as_str(),
                row.2.is_empty() && row.3.is_empty(),
            )
        })
        .collect();
    assert_eq!(
        files,
        [
            ("read", "cands.tsv", false),
            ("read", "standard input", true),
            ("wrote", "located.tsv.gz", false),
        ]
    );

    let second = with_input(at, &GENOME_FROM_STANDARD_INPUT, &b);
    let said = printed(&second);
    assert!(second.status.success(), "{said}");
    assert!(
        said.contains("located.tsv.run.tsv is the record of another run (it read standard input, and nobody can say whether the same is given now): computing anew"),
        "{said}"
    );
    assert!(!said.contains("already there"), "{said}");
    assert_eq!(place(at), ("2".to_string(), "501".to_string()));
}

/// The record vouches for the files as the run read them. A file that is
/// replaced while the run works cannot be vouched for: the run says so
/// and leaves no record, so that the next run computes anew. The genome
/// comes on standard input, which holds the run until the table of the
/// candidates has been read and replaced.
#[test]
fn a_run_whose_input_is_replaced_while_it_works_leaves_no_record() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let (a, _) = two_genomes(at);
    let first = with_input(at, &GENOME_FROM_STANDARD_INPUT, &a);
    assert!(first.status.success(), "{}", printed(&first));
    assert!(at.join("located.tsv.run.tsv").is_file());

    let mut child = Command::new(PROGRAM)
        .args(GENOME_FROM_STANDARD_INPUT)
        .current_dir(at)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the program starts");
    let mut messages = BufReader::new(child.stderr.take().unwrap());
    let mut said = String::new();
    loop {
        let mut line = String::new();
        assert!(messages.read_line(&mut line).unwrap() > 0, "{said}");
        said.push_str(&line);
        if line.starts_with("Reading the genome from standard input") {
            break;
        }
    }
    // The table has been read; another one takes its name, at once.
    let mut table = text(at, "cands.tsv");
    table.push_str(&format!("IGHV1-2*01_S0002\t{}\n", bases(47, 300)));
    write(at, "cands.tsv.new", table);
    std::fs::rename(at.join("cands.tsv.new"), at.join("cands.tsv")).unwrap();
    let mut genome = child.stdin.take().unwrap();
    genome.write_all(a.as_bytes()).unwrap();
    drop(genome);
    messages.read_to_string(&mut said).unwrap();
    assert!(child.wait().unwrap().success(), "{said}");

    assert!(
        said.contains("No record of this run is kept: cands.tsv was changed or removed while the run was working, so it cannot be said from which content the result was computed. Run the command again when nothing writes to the file any more"),
        "{said}"
    );
    assert_eq!(place(at), ("14".to_string(), "1001".to_string()));
    assert!(!at.join("located.tsv.run.tsv").exists(), "{said}");
}

/// `--log` naming a file the run writes is refused before anything is
/// read or computed, also where the name is that of the result with
/// `.gz` added, and the refused run leaves nothing behind: no log under
/// the name of the result, and an earlier result as it was.
#[test]
fn a_log_in_the_place_of_a_result_is_refused_before_any_work() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let refusals = [
        (
            "exact.tsv.gz",
            "error: exact.tsv.gz: the command writes a file of this name, and the log of this run is written there as well (--log). Give the log another name",
        ),
        (
            "./exact.tsv.gz",
            "error: exact.tsv.gz: the command writes a file of this name, and the log of this run is written there as well (--log). Give the log another name",
        ),
        (
            "exact.tsv",
            "error: exact.tsv (log): this file is also given to the command, and the log of the run would be written into it. Name another file with --log",
        ),
        (
            "exact.tsv.gz.part",
            "error: exact.tsv.gz.part (log): until the file exact.tsv.gz is complete, the command keeps it under this name, and the log of the run would be written into it. Name another file with --log",
        ),
        (
            "exact.tsv.gz.lock",
            "error: exact.tsv.gz.lock (log): while the result exact.tsv.gz is written, the run keeps its lock under this name, and the log of the run would be written into it. Name another file with --log",
        ),
    ];
    let refused_with = |log: &str| -> String {
        let all: Vec<&str> = ["--no-plot", "--log", log]
            .iter()
            .chain(&EXACT)
            .copied()
            .collect();
        failed(at, &all)
    };
    for (log, error) in refusals {
        let before = folder(at);
        let said = refused_with(log);
        assert!(said.starts_with(error), "{said}");
        assert_untouched(at, &before, &said);
    }

    // With the result of an earlier run there, the file is no log, and
    // is refused as one before the command starts.
    quiet(at, &EXACT);
    let before = folder(at);
    let said = refused_with("exact.tsv.gz");
    assert!(
        said.starts_with("error: exact.tsv.gz (log): this file is there already and holds something else than a log of immunediscover: the log of the run would be added to it. Name another file with --log"),
        "{said}"
    );
    assert_untouched(at, &before, &said);
    assert!(quiet(at, &EXACT).contains("exact.tsv.gz is already there"));
}

/// A run that ends well without writing a result leaves no record: the
/// next run does not take an empty list of files for a result that is
/// there. (`discover dgenes` writes nothing when the known D alleles are
/// not found in the reads.)
#[test]
fn a_run_that_writes_no_result_leaves_no_record() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    write(at, "d.fasta", format!(">IGHD9-9*01\n{}\n", bases(5, 24)));
    let before = folder(at);
    for _ in 0..2 {
        let said = printed(
            &Command::new(PROGRAM)
                .args(QUIET)
                .args(["discover", "dgenes", "demux.tsv.gz", "d.fasta", "d.tsv"])
                .current_dir(at)
                .output()
                .unwrap(),
        );
        assert!(!said.contains("already there"), "{said}");
        assert_untouched(at, &before, &said);
    }
}

/// A run that fails leaves nothing under the name of its result: no
/// table, no index of its blocks, no record of the run.
#[test]
fn a_run_that_fails_leaves_nothing_under_the_name_of_its_result() {
    let (dir, _) = plate_folder();
    let at = dir.path();
    // The reads cut off in the middle of a record.
    let reads = text(at, "plate.fastq");
    std::fs::write(at.join("broken.fastq"), &reads[..reads.len() - 200]).unwrap();
    let before = files(at);
    let said = refused(
        at,
        &[
            "preprocess",
            "demultiplex",
            "broken.fastq",
            "indices.tsv",
            "part.tsv",
        ],
    );
    assert!(said.contains("broken.fastq"), "{said}");
    let left: Vec<String> = files(at).difference(&before).cloned().collect();
    assert!(left.is_empty(), "left behind: {left:?}\n{said}");
}

/// The log of a run is none of the files the run works with. A log that
/// is named like a file the command reads was written into that file,
/// and the table of the wells that `preprocess demultiplex` writes
/// replaced a log of its name. Both are refused before anything is
/// written. A file that holds something else than a log is refused as a
/// log whatever the command does with it.
#[test]
fn the_log_is_none_of_the_files_of_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let table = "k\tv\n2\ta\n10\tb\n";
    write(at, "in.tsv", table);

    // The log is the table that is read.
    let said = failed(
        at,
        &[
            "--log", "in.tsv", "table", "sort", "in.tsv", "out.tsv", "-c", "k",
        ],
    );
    assert!(
        said.contains("in.tsv (log): this file is there already and holds something else than a log of immunediscover"),
        "{said}"
    );
    assert_eq!(text(at, "in.tsv"), table);
    // The same file under another name.
    let said = failed(
        at,
        &[
            "--log=./in.tsv",
            "table",
            "sort",
            "in.tsv",
            "out.tsv",
            "-c",
            "k",
        ],
    );
    assert!(
        said.contains("./in.tsv (log): this file is there already"),
        "{said}"
    );
    assert_eq!(text(at, "in.tsv"), table);
    assert!(!at.join("out.tsv.gz").exists());

    // The log is the result: the table is written to out.tsv.gz.
    let said = failed(
        at,
        &[
            "--log",
            "out.tsv.gz",
            "table",
            "sort",
            "in.tsv",
            "out.tsv",
            "-c",
            "k",
        ],
    );
    assert!(
        said.contains("out.tsv.gz: the command writes a file of this name, and the log of this run is written there as well (--log)"),
        "{said}"
    );

    // The log has the name of the table of the wells: said at once, and
    // nothing of a result is written.
    two_reads(at);
    write(
        at,
        "sheet.tsv",
        format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n"),
    );
    let demultiplex = [
        "preprocess",
        "demultiplex",
        "tiny.fastq",
        "sheet.tsv",
        "demux.tsv",
        "-l",
        "0",
        "--no-plot",
    ];
    let said = failed(
        at,
        &[&["--log", "demux.tsv.wells.tsv"], &demultiplex[..]].concat(),
    );
    assert!(
        said.contains("demux.tsv.wells.tsv: the command writes a file of this name"),
        "{said}"
    );
    assert!(!said.contains("has 2 rows, one for every well"), "{said}");
    assert!(!at.join("demux.tsv.gz").exists());
    // A log of another name beside the result is fine.
    run(at, &[&["--log", "demux.log"], &demultiplex[..]].concat());
    assert!(at.join("demux.tsv.gz").exists());
    assert!(text(at, "demux.log").contains("preprocess demultiplex"));
    assert!(text(at, "demux.tsv.wells.tsv").starts_with("well\t"));
}

/// A run that stops leaves the earlier result as it was, whether it
/// stops before it writes or while it writes: the table, its index, the
/// tables written beside it and the record of the earlier run are the
/// same bytes as before, and the earlier run is still known to be done.
/// (A run that stopped while it wrote removed all of them, and with
/// them files it had never written.)
#[test]
fn a_run_that_stops_leaves_the_earlier_result_as_it_was() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    two_reads(at);
    // A third read without indices, so that there are reads left over.
    let mut reads = text(at, "tiny.fastq");
    reads.push_str(&fastq(&[("r9", format!("TTTTTTTT{SHORT_INSERT}TTTTTTTT"))]));
    write(at, "good.fastq", &reads);
    // The same reads with a last read that is cut off in its qualities.
    write(
        at,
        "bad.fastq",
        format!("{reads}@r10\nAACCGGTT{SHORT_INSERT}TTGGCCAA\n+\nIII\n"),
    );
    write(
        at,
        "sheet.tsv",
        format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n"),
    );
    let demultiplex = |reads: &'static str| {
        vec![
            "preprocess",
            "demultiplex",
            reads,
            "sheet.tsv",
            "demux.tsv",
            "-l",
            "0",
        ]
    };
    let of_the_result = |at: &Path| -> Vec<String> {
        files(at)
            .into_iter()
            .filter(|name| name.starts_with("demux.tsv"))
            .collect()
    };
    let whole = [
        "demux.tsv.gz",
        "demux.tsv.gz.gzi",
        "demux.tsv.reads.tsv",
        "demux.tsv.run.tsv",
        "demux.tsv.unassigned.fastq.gz",
        "demux.tsv.wells.tsv",
    ];

    quiet(at, &demultiplex("good.fastq"));
    assert_eq!(of_the_result(at), whole);
    let bytes = |at: &Path| -> Vec<Vec<u8>> {
        whole
            .iter()
            .map(|name| std::fs::read(at.join(name)).unwrap())
            .collect()
    };
    let before = bytes(at);

    // A run that stops before it writes: the result stays as it is, and
    // the same run is still known to be done.
    let said = refused(
        at,
        &[
            &demultiplex("good.fastq")[..],
            &["--donor-pattern", "nobody"],
        ]
        .concat(),
    );
    assert!(said.contains("--donor-pattern"), "{said}");
    assert_eq!(of_the_result(at), whole);
    let said = quiet(at, &demultiplex("good.fastq"));
    assert!(said.contains("already there"), "{said}");

    // A run that stops while it writes.
    let said = refused(at, &demultiplex("bad.fastq"));
    assert!(said.contains("bad.fastq: read 4"), "{said}");
    assert_eq!(of_the_result(at), whole, "{said}");
    assert_eq!(bytes(at), before);

    // The first run is still the one whose result is there.
    let said = quiet(at, &demultiplex("good.fastq"));
    assert!(said.contains("already there"), "{said}");
    assert_eq!(bytes(at), before);
}

/// The arguments of `search exact` into `exact.tsv`, with `more`.
fn exact_with<'a>(more: &[&'a str]) -> Vec<&'a str> {
    EXACT.iter().chain(more).copied().collect()
}

/// Two runs on one result at once would write the same files. A run
/// holds the lock of its result, `exact.tsv.gz.lock` beside it, from
/// before it looks at anything until it ends: a second run is refused
/// before it reads, removes or writes anything, and is told the number
/// of the process that holds the lock. A lock that a killed run left
/// behind is taken over, whatever number it holds; a file of that name
/// that does not say that it is a lock of immunediscover is no lock, and
/// is left as it is, also when it holds nothing but a number.
#[test]
fn a_second_run_on_one_result_is_refused_while_the_first_lasts() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    quiet(at, &EXACT);
    assert!(!at.join("exact.tsv.gz.lock").exists());

    // A run that is going on: this test, by its number.
    let going_on = std::process::id().to_string();
    let hold = |name: &str| Lock::take(&at.join(name)).unwrap();
    let held = hold("exact.tsv.gz.lock");
    let before = folder(at);
    for more in [&[][..], &["--again"][..]] {
        let said = refused_with(1, at, &exact_with(more));
        assert!(
            said.starts_with(&format!("error: exact.tsv.gz: another run of immunediscover (process {going_on}) is writing this result now, and holds its lock exact.tsv.gz.lock. Wait until that run has ended, and run the command again; if no such run is going on, remove exact.tsv.gz.lock")),
            "{said}"
        );
        assert_untouched(at, &before, &said);
    }
    drop(held);
    // A command that keeps no record locks its result as well.
    write(at, "in.tsv", "k\tv\nb\t1\na\t2\n");
    let held = hold("out.tsv.gz.lock");
    let sort = ["table", "sort", "in.tsv", "out.tsv", "-c", "k"];
    let said = refused_with(1, at, &sort);
    assert!(
        said.contains(&format!("out.tsv.gz: another run of immunediscover (process {going_on}) is writing this result now")),
        "{said}"
    );
    assert!(!at.join("out.tsv.gz").exists());
    drop(held);
    quiet(at, &sort);
    assert_eq!(unpacked(at, "out.tsv.gz"), "k\tv\na\t2\nb\t1\n");
    assert!(!at.join("out.tsv.gz.lock").exists());

    // The lock of a run that was killed. A process with its number says
    // nothing: numbers are given again, and in a container every run may
    // have the same.
    let left = format!("{}\n{going_on}\n", immunediscover::io::lock::FIRST_LINE);
    write(at, "exact.tsv.gz.lock", &left);
    let said = quiet(at, &exact_with(&["--again"]));
    assert!(
        said.contains("The alleles that were found are written to"),
        "{said}"
    );
    assert!(!at.join("exact.tsv.gz.lock").exists());
    assert!(bytes(at, "exact.tsv.gz") == before["exact.tsv.gz"]);

    // A file of the user's under the name of the lock, also one that
    // holds the number of a process that is gone.
    for content in ["my notes\n", "4294967294\n"] {
        write(at, "exact.tsv.gz.lock", content);
        let before = folder(at);
        let said = refused_with(1, at, &exact_with(&["--again"]));
        assert!(
            said.starts_with("error: exact.tsv.gz.lock: while the result exact.tsv.gz is written, the run keeps its lock under this name, and what lies there is no lock of immunediscover. Move it away, or choose another name for the result"),
            "{said}"
        );
        assert_untouched(at, &before, &said);
    }
}

/// A result may be given under the name of a link, and is written to the
/// file the link leads to. Two runs that name one file differently write
/// one file, so they ask for one lock. (Each took a lock beside the name
/// it was given, and both wrote into the same unfinished file.)
#[cfg(unix)]
#[test]
fn a_result_named_by_a_link_has_the_lock_of_the_file_it_leads_to() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::create_dir(at.join("real")).unwrap();
    write(at, "in.tsv", "k\tv\nb\t1\na\t2\n");
    write(at, "real/out.tsv.gz", "of an earlier run\n");
    std::os::unix::fs::symlink("real/out.tsv.gz", at.join("link.tsv.gz")).unwrap();
    let sort = ["table", "sort", "in.tsv", "link.tsv.gz", "-c", "k"];
    let held = Lock::take(&at.join("real/out.tsv.gz.lock")).unwrap();
    let said = refused_with(1, at, &sort);
    assert!(said.contains("is writing this result now"), "{said}");
    assert_eq!(text(at, "real/out.tsv.gz"), "of an earlier run\n");
    drop(held);
    quiet(at, &sort);
    assert_eq!(unpacked(at, "real/out.tsv.gz"), "k\tv\na\t2\nb\t1\n");
    assert!(at.join("link.tsv.gz").is_symlink());
    assert!(!at.join("real/out.tsv.gz.lock").exists());
}

/// Without --heptamers the list in the working folder is used if one is
/// there, else the built-in one. Which of the two it is belongs to what
/// the run read: a list that was put into the folder since makes another
/// result, and so does one that is gone. (The list was looked for after
/// the record had been asked, and the earlier result was taken for this
/// one.)
#[test]
fn a_list_of_heptamers_put_into_the_folder_makes_the_search_run_anew() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let search = [
        "search",
        "heptamer",
        "demux.tsv.gz",
        "db.fasta",
        "found.tsv",
        "summary.tsv",
    ];
    let built_in = quiet(at, &search);
    assert!(built_in.contains("using built-in heptamers"), "{built_in}");
    assert!(quiet(at, &search).contains("already there"));
    let with_built_in = text(at, "summary.tsv");

    write(at, "heptamers.json", r#"{"IGHV": ["CCCCCCC"]}"#);
    let said = quiet(at, &search);
    assert!(said.contains("other files are read"), "{said}");
    assert_ne!(text(at, "summary.tsv"), with_built_in);
    assert!(quiet(at, &search).contains("already there"));

    std::fs::remove_file(at.join("heptamers.json")).unwrap();
    let said = quiet(at, &search);
    assert!(
        said.contains("heptamers.json is not there any more"),
        "{said}"
    );
    assert_eq!(text(at, "summary.tsv"), with_built_in);
}

/// The record is written under the name of the result followed by
/// `.run.tsv`. A file of the user's under that name that is no record
/// is not written over: the run is refused before any work, and says
/// what to do. A record of another version is a record, and is replaced
/// as always; so is an empty file, a record cut off before its first
/// line.
#[test]
fn a_file_that_is_no_record_is_not_written_over_by_the_record() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    for mine in [
        "sample\tlane\tnotes\nP1\t3\tmy own run sheet\n",
        "what\tvalue\tmd5\tbytes and more\n",
    ] {
        write(at, "exact.tsv.run.tsv", mine);
        let before = folder(at);
        let said = refused_with(1, at, &exact_with(&[]));
        assert!(
            said.starts_with("error: exact.tsv.run.tsv: the record of this run is kept under this name (the name of the result followed by `.run.tsv`), and this is no record of immunediscover: it would be written over. Move it away, or choose another name for the result"),
            "{said}"
        );
        assert_untouched(at, &before, &said);
    }
    // A folder under that name is no record either.
    std::fs::remove_file(at.join("exact.tsv.run.tsv")).unwrap();
    std::fs::create_dir(at.join("exact.tsv.run.tsv")).unwrap();
    let before = folder(at);
    let said = refused_with(1, at, &exact_with(&[]));
    assert!(
        said.contains("this is no record of immunediscover"),
        "{said}"
    );
    assert_untouched(at, &before, &said);
    std::fs::remove_dir(at.join("exact.tsv.run.tsv")).unwrap();

    // An empty file is replaced by the record.
    write(at, "exact.tsv.run.tsv", "");
    quiet(at, &EXACT);
    assert_eq!(listed(at, "exact.tsv.run.tsv", "wrote"), ["exact.tsv.gz"]);
    // A record of version 0.12.0 is replaced, and no file is removed
    // because it lists it.
    write(
        at,
        "exact.tsv.run.tsv",
        "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 0.12.0\t\t\ncommand\tsearch exact demux.tsv.gz db.fasta exact.tsv -g V\t\t\n",
    );
    let said = quiet(at, &EXACT);
    assert!(said.contains("is the record of another run"), "{said}");
    assert_eq!(listed(at, "exact.tsv.run.tsv", "wrote"), ["exact.tsv.gz"]);
}

/// `fasta merge` writes over a file only when it is its own earlier
/// result. The record names the files from the folder its run was made
/// in, so a result is known for one from any folder.
#[test]
fn a_result_of_fasta_merge_is_known_from_another_folder() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "a.fa", ">IGHV1-1*01\nACGTACGTAAACGTACGTAA\n");
    write(at, "b.fa", ">IGHV1-2*01\nACGTACGTCCACGTACGTCC\n");
    quiet(at, &["fasta", "merge", "a.fa", "b.fa", "db.fasta"]);
    std::fs::create_dir(at.join("elsewhere")).unwrap();
    let from = at.join("elsewhere");
    let merged = text(at, "db.fasta");
    let said = quiet(
        &from,
        &["fasta", "merge", "../a.fa", "../b.fa", "../db.fasta"],
    );
    assert!(!said.contains("no result of `fasta merge`"), "{said}");
    assert_eq!(text(at, "db.fasta"), merged);
    // A file that no merge wrote is still refused, from there as here.
    write(at, "mine.fasta", ">x\nACGT\n");
    let said = refused(
        &from,
        &["fasta", "merge", "../a.fa", "../b.fa", "../mine.fasta"],
    );
    assert!(said.contains("no result of `fasta merge`"), "{said}");
}

/// A run removes only files of its own result: the result, the files
/// named after it, the files in a folder named after it. A file the
/// earlier run wrote under a name of its own (`--spill-output`) may be
/// the result of another run by now: a run without that option leaves
/// it, and says so.
#[test]
fn a_run_removes_no_file_that_is_not_named_after_its_result() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    quiet(at, &exact_with(&["--spill-output", "spill.tsv"]));
    assert_eq!(
        listed(at, "exact.tsv.run.tsv", "wrote"),
        ["exact.tsv.gz", "spill.tsv.gz"]
    );
    let spill = bytes(at, "spill.tsv.gz");
    let said = quiet(at, &EXACT);
    assert!(
        said.contains("Left as it is: spill.tsv.gz. The earlier run of this result wrote it, this run did not, and it is not named after the result, so it may belong to another one"),
        "{said}"
    );
    assert!(!said.contains("Removed"), "{said}");
    assert!(bytes(at, "spill.tsv.gz") == spill);
    assert_eq!(listed(at, "exact.tsv.run.tsv", "wrote"), ["exact.tsv.gz"]);
}
