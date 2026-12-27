//! What the program says when it is used wrongly.
//!
//! Every command is given a missing file, an empty file, a file of the
//! wrong kind, a table without the needed columns, files in the wrong
//! order and option values that make no sense. In each case the program
//! must stop before doing any work, name the file or option, say what is
//! wrong and point to the help of the command.
//!
//! All files are a few bytes written by the test itself.

use std::path::Path;
use std::process::{Command, Output};

/// The kind of file an argument of a command stands for.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Slot {
    /// The demultiplexed reads.
    Reads,
    /// A table that must have certain columns.
    Table,
    /// A table of which no column is known beforehand.
    AnyTable,
    Fasta,
    /// A FASTA file of sequences to compare, merge or name, which may
    /// hold none: an empty file is a FASTA file without sequences.
    Sequences,
    Fastq,
    /// Reads from the sequencer, with qualities (FASTQ) or without (FASTA).
    Sequenced,
    /// Reads as FASTA or as a table.
    ReadsOrFasta,
}

struct Case {
    /// The command, with `{0}`, `{1}` for the files under test.
    arguments: &'static [&'static str],
    slots: &'static [Slot],
    /// A good file for every slot.
    good: &'static [&'static str],
}

const CASES: &[Case] = &[
    Case {
        arguments: &[
            "discover",
            "alleles",
            "{0}",
            "{1}",
            "out.tsv",
            "--assign-with",
            "builtin",
        ],
        slots: &[Slot::Reads, Slot::Fasta],
        good: &["reads.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["discover", "dgenes", "{0}", "{1}", "out.tsv"],
        slots: &[Slot::Reads, Slot::Fasta],
        good: &["reads.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["search", "exact", "{0}", "{1}", "out.tsv"],
        slots: &[Slot::Reads, Slot::Fasta],
        good: &["reads.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["search", "heptamer", "{0}", "{1}", "out.tsv", "summary.tsv"],
        slots: &[Slot::Reads, Slot::Fasta],
        good: &["reads.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["search", "genome", "{0}", "out.tsv", "genome.fa"],
        slots: &[Slot::Table],
        good: &["candidates.tsv"],
    },
    Case {
        arguments: &["search", "nearest", "{0}", "{1}", "out.tsv"],
        slots: &[Slot::ReadsOrFasta, Slot::Fasta],
        good: &["reads.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["analyze", "haplotypes", "{0}", "out.tsv"],
        slots: &[Slot::Table],
        good: &["found.tsv"],
    },
    Case {
        arguments: &["analyze", "genotype", "{0}", "out.tsv"],
        slots: &[Slot::Table],
        good: &["found.tsv"],
    },
    Case {
        arguments: &["preprocess", "demultiplex", "{0}", "{1}", "out.tsv"],
        slots: &[Slot::Sequenced, Slot::Table],
        good: &["reads.fq", "indices.tsv"],
    },
    Case {
        arguments: &["preprocess", "merge-pairs", "{0}", "{1}", "out.fastq"],
        slots: &[Slot::Fastq, Slot::Fastq],
        good: &["reads.fq", "reads2.fq"],
    },
    Case {
        arguments: &["table", "select", "{0}", "out.tsv", "-c", "a"],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &["table", "sort", "{0}", "out.tsv", "-c", "a"],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &["table", "unique", "{0}", "out.tsv", "-c", "a"],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &[
            "table",
            "filter",
            "{0}",
            "out.tsv",
            "-c",
            "a",
            "--pattern",
            "1",
        ],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &[
            "table",
            "transform",
            "{0}",
            "out.tsv",
            "-c",
            "a",
            "-p",
            "1",
            "-r",
            "2",
        ],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &["table", "count", "{0}", "out.tsv", "-g", "a"],
        slots: &[Slot::AnyTable],
        good: &["other.tsv"],
    },
    Case {
        arguments: &["table", "outer-join", "{0}", "{1}", "out.tsv", "-k", "a"],
        slots: &[Slot::AnyTable, Slot::AnyTable],
        good: &["other.tsv", "other.tsv"],
    },
    Case {
        arguments: &["table", "left-join", "{0}", "{1}", "out.tsv", "-k", "a"],
        slots: &[Slot::AnyTable, Slot::AnyTable],
        good: &["other.tsv", "other.tsv"],
    },
    Case {
        arguments: &["table", "to-fasta", "{0}", "out.fa", "--not-in", "{1}"],
        slots: &[Slot::AnyTable, Slot::Sequences],
        good: &["other.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["table", "exclude", "{0}", "out.tsv", "--fasta", "{1}"],
        slots: &[Slot::Table, Slot::Sequences],
        good: &["sequences.tsv", "alleles.fa"],
    },
    Case {
        arguments: &["fasta", "merge", "{0}", "{1}", "out.fa"],
        slots: &[Slot::Sequences, Slot::Sequences],
        good: &["alleles.fa", "alleles.fa"],
    },
    Case {
        arguments: &["fasta", "diff", "{0}", "{1}"],
        slots: &[Slot::Sequences, Slot::Sequences],
        good: &["alleles.fa", "alleles.fa"],
    },
    Case {
        arguments: &["fasta", "add-hash", "{0}"],
        slots: &[Slot::Sequences],
        good: &["alleles.fa"],
    },
];

/// A folder with one good file of every kind and one of every fault.
fn folder() -> tempfile::TempDir {
    let dir = tempfile::tempdir().expect("a temporary folder");
    let write = |name: &str, content: &[u8]| {
        std::fs::write(dir.path().join(name), content).expect("the file is written")
    };
    write(
        "reads.tsv",
        b"well\tdonor\tname\tgenomic_sequence\nA1\tD1\tr1\tACGTACGTACGTACGTACGT\n",
    );
    write("alleles.fa", b">IGHV1-1*01\nACGTACGTACGT\n");
    write("genome.fa", b">chr14\nACGTACGTACGTACGTACGTACGT\n");
    write("reads.fq", b"@r1\nACGTACGT\n+\nIIIIIIII\n");
    write("reads2.fq", b"@r1\nACGTACGT\n+\nIIIIIIII\n");
    write(
        "indices.tsv",
        b"forward_index\treverse_index\tdonor\nACGT\tTTGG\tD1\n",
    );
    write(
        "candidates.tsv",
        b"allele_name\tsequence\nIGHV1-1*01_S1\tACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    );
    write(
        "found.tsv",
        b"donor\tallele_name\tgene\tcount\nD1\tIGHV1-1*01\tIGHV1-1\t30\n",
    );
    write("sequences.tsv", b"allele_name\tseq\nx\tACGT\n");
    write("other.tsv", b"a\tb\n1\t2\n");
    write("header.tsv", b"well\tdonor\tname\tgenomic_sequence\n");
    write("empty.txt", b"");
    write("words.txt", b"these are just words\n");
    write("binary.dat", &[0, 159, 146, 150, 0, 1, 2, 3]);
    write("damaged.gz", &[0x1f, 0x8b, 8, 0, 1, 2, 3, 4, 5, 6, 7, 8]);
    std::fs::create_dir(dir.path().join("a_folder")).expect("a folder");
    dir
}

fn run(dir: &Path, arguments: &[String]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts")
}

/// The command with its files; `replaced` takes the place of slot `at`.
fn arguments(case: &Case, at: usize, replaced: &str) -> Vec<String> {
    case.arguments
        .iter()
        .map(|argument| {
            match (0..case.slots.len()).find(|slot| *argument == format!("{{{slot}}}")) {
                Some(slot) if slot == at => replaced.to_string(),
                Some(slot) => case.good[slot].to_string(),
                None => argument.to_string(),
            }
        })
        .collect()
}

/// The words of the command, as they appear in the pointer to its help.
fn command_of(case: &Case) -> String {
    let words: Vec<&str> = case
        .arguments
        .iter()
        .copied()
        .take_while(|a| !a.starts_with('{') && !a.contains('.'))
        .take(2)
        .collect();
    words.join(" ")
}

/// The faulty files a slot is tried with, and what the answer must say.
fn faults(slot: Slot) -> Vec<(&'static str, &'static str)> {
    let mut faults = vec![
        ("missing.file", "there is no such file"),
        ("a_folder", "this is a folder, not a file"),
        ("binary.dat", "this is not a text file"),
        ("damaged.gz", "damaged"),
    ];
    if slot != Slot::Sequences {
        faults.push(("empty.txt", "the file is empty"));
    }
    match slot {
        Slot::Reads => faults.extend([
            (
                "alleles.fa",
                "this is a FASTA file, but a table is expected",
            ),
            (
                "other.tsv",
                "the columns well, donor, name, genomic_sequence are missing",
            ),
            ("other.tsv", "The table has: a, b"),
            ("other.tsv", "immunediscover preprocess demultiplex"),
            ("header.tsv", "column names but no rows"),
        ]),
        Slot::Table => faults.extend([
            (
                "alleles.fa",
                "this is a FASTA file, but a table is expected",
            ),
            ("other.tsv", "missing. The table has: a, b"),
        ]),
        Slot::AnyTable => faults.push((
            "alleles.fa",
            "this is a FASTA file, but a table is expected",
        )),
        Slot::Fasta | Slot::Sequences => faults.extend([
            (
                "other.tsv",
                "this is a table (columns: a, b), but a FASTA file is expected",
            ),
            ("words.txt", "its first line is \"these are just words\""),
            (
                "reads.fq",
                "this is a FASTQ file, but a FASTA file is expected",
            ),
        ]),
        Slot::Fastq => faults.extend([
            (
                "alleles.fa",
                "this is a FASTA file, but a FASTQ file is expected",
            ),
            (
                "other.tsv",
                "this is a table (columns: a, b), but a FASTQ file is expected",
            ),
        ]),
        Slot::Sequenced => faults.extend([
            (
                "other.tsv",
                "this is a table (columns: a, b), but a file of reads is expected here (FASTQ or FASTA)",
            ),
            ("words.txt", "its first line is \"these are just words\""),
        ]),
        Slot::ReadsOrFasta => faults.push((
            "other.tsv",
            "the columns name, genomic_sequence are missing",
        )),
    }
    faults
}

#[test]
fn a_file_that_cannot_be_used_is_named_before_any_work_starts() {
    let dir = folder();
    let mut checked = 0;
    let mut failures: Vec<String> = Vec::new();
    for case in CASES {
        for (at, &slot) in case.slots.iter().enumerate() {
            for (file, expected) in faults(slot) {
                let arguments = arguments(case, at, file);
                let output = run(dir.path(), &arguments);
                let said = String::from_utf8_lossy(&output.stderr);
                let help = format!(
                    "For more information, try 'immunediscover {} --help'.",
                    command_of(case)
                );
                let demands = [
                    ("it fails with status 1", output.status.code() == Some(1)),
                    (
                        "nothing comes before the error",
                        said.starts_with("error: "),
                    ),
                    ("the file is named", said.contains(file)),
                    ("the fault is said", said.contains(expected)),
                    ("the help is pointed to", said.contains(&help)),
                    ("nothing is printed as a result", output.stdout.is_empty()),
                ];
                for (demand, met) in demands {
                    if !met {
                        failures.push(format!(
                            "{demand} (expected \"{expected}\"):\n$ immunediscover {}\n{said}",
                            arguments.join(" ")
                        ));
                    }
                }
                checked += 1;
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} demands not met:\n\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(checked > 200, "{checked} wrong files were tried");
    assert_nothing_was_written(dir.path());
}

/// Nothing was written: no result, no log of a result, no work folder.
#[track_caller]
fn assert_nothing_was_written(dir: &Path) {
    let left: Vec<String> = std::fs::read_dir(dir)
        .expect("the folder is read")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .filter(|name| {
            name.starts_with("out") || name.starts_with("summary") || name.starts_with('.')
        })
        .collect();
    assert!(left.is_empty(), "left behind: {left:?}");
}

/// Run a command that must fail and return what it said.
fn refused(dir: &Path, code: i32, arguments: &[&str]) -> String {
    let arguments: Vec<String> = arguments.iter().map(|a| a.to_string()).collect();
    let output = run(dir, &arguments);
    let said = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(
        output.status.code(),
        Some(code),
        "immunediscover {}\n{said}",
        arguments.join(" ")
    );
    assert!(said.contains("error: "), "{said}");
    said
}

#[track_caller]
fn assert_says(said: &str, expected: &[&str]) {
    for phrase in expected {
        assert!(said.contains(phrase), "expected \"{phrase}\" in:\n{said}");
    }
}

#[test]
fn files_in_the_wrong_order_are_recognised() {
    let dir = folder();
    let said = refused(
        dir.path(),
        1,
        &["discover", "alleles", "alleles.fa", "reads.tsv", "out.tsv"],
    );
    assert_says(
        &said,
        &[
            "error: 2 files cannot be used:",
            "- alleles.fa (reads of the plate): this is a FASTA file, but a table is expected",
            "- reads.tsv (known alleles): this is a table",
            "The files may have been given in the wrong order. The order is:",
            "immunediscover discover alleles [OPTIONS] <READS> <ALLELES> <OUTPUT>",
        ],
    );

    let said = refused(
        dir.path(),
        1,
        &[
            "preprocess",
            "demultiplex",
            "indices.tsv",
            "reads.fq",
            "out.tsv",
        ],
    );
    assert_says(
        &said,
        &[
            "indices.tsv (reads of the sequencing run): this is a table",
            "reads.fq (index sheet): this is a FASTQ file",
            "immunediscover preprocess demultiplex [OPTIONS] <FASTQ> <INDICES> <OUTPUT>",
        ],
    );

    // The genome where the output belongs would be overwritten.
    let said = refused(
        dir.path(),
        1,
        &["search", "genome", "candidates.tsv", "genome.fa", "out.tsv"],
    );
    assert_says(
        &said,
        &[
            "genome.fa (output): this is an existing FASTA file and would be overwritten",
            "immunediscover search genome [OPTIONS] <CANDIDATES> <OUTPUT> <GENOME>...",
        ],
    );
    let genome = std::fs::read(dir.path().join("genome.fa")).expect("the genome is still there");
    assert!(genome.starts_with(b">chr14"));
}

#[test]
fn a_result_that_cannot_be_written_is_refused_at_the_start() {
    let dir = folder();
    for arguments in [
        &[
            "discover",
            "alleles",
            "reads.tsv",
            "alleles.fa",
            "nowhere/out.tsv",
            "--assign-with",
            "builtin",
        ][..],
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "alleles.fa",
            "nowhere/out.tsv",
        ],
        &[
            "search",
            "exact",
            "reads.tsv",
            "alleles.fa",
            "nowhere/out.tsv",
        ],
        &[
            "search",
            "heptamer",
            "reads.tsv",
            "alleles.fa",
            "nowhere/out.tsv",
            "s.tsv",
        ],
        &[
            "search",
            "heptamer",
            "reads.tsv",
            "alleles.fa",
            "o.tsv",
            "nowhere/out.tsv",
        ],
        &[
            "search",
            "genome",
            "candidates.tsv",
            "nowhere/out.tsv",
            "genome.fa",
        ],
        &[
            "search",
            "nearest",
            "reads.tsv",
            "alleles.fa",
            "nowhere/out.tsv",
        ],
        &["analyze", "genotype", "found.tsv", "nowhere/out.tsv"],
        &[
            "preprocess",
            "demultiplex",
            "reads.fq",
            "indices.tsv",
            "nowhere/out.tsv",
        ],
    ] {
        let said = refused(dir.path(), 1, arguments);
        assert_says(
            &said,
            &["nowhere/out.tsv (output): the folder nowhere does not exist; create it first"],
        );
    }
    let said = refused(
        dir.path(),
        1,
        &["search", "exact", "reads.tsv", "alleles.fa", "reads.tsv"],
    );
    assert_says(&said, &["reads.tsv (output): this is also an input file"]);
    let said = refused(
        dir.path(),
        1,
        &["search", "exact", "reads.tsv", "alleles.fa", "a_folder"],
    );
    assert_says(&said, &["a_folder (output): this is a folder"]);
}

#[test]
fn option_values_that_make_no_sense_are_explained() {
    let dir = folder();
    let exact = ["search", "exact", "reads.tsv", "alleles.fa", "out.tsv"];
    let with = |extra: &[&'static str]| -> Vec<&'static str> {
        exact.iter().copied().chain(extra.iter().copied()).collect()
    };
    // (options, what must be said). All are refused by the option parser.
    let cases: Vec<(Vec<&str>, Vec<&str>)> = vec![
        (
            with(&["--min-ratio", "10"]),
            vec!["'--min-ratio <SHARE>'", "outside 0 to 1", "0.1 for 10 %"],
        ),
        (
            with(&["--min-ratio", "10%"]),
            vec!["write it as a share without the % sign: 0.1"],
        ),
        (with(&["--min-ratio", "half"]), vec!["this is not a number"]),
        (
            with(&["--read-border", "-1"]),
            vec!["'--read-border <BASES>'", "it must not be negative"],
        ),
        (
            with(&["--min-count", "2.5"]),
            vec!["a whole number is needed here (no decimals)"],
        ),
        (
            with(&["--min-count", "0"]),
            vec!["the smallest allowed value is 1"],
        ),
        (
            with(&["--min-count", "many"]),
            vec!["this is not a whole number"],
        ),
        (with(&["--adjust-share", "0"]), vec!["larger than 0"]),
        (with(&["--gene", "X"]), vec!["the gene type is V, D or J"]),
        (
            with(&["--min-cuont", "3"]),
            vec!["unexpected argument '--min-cuont'", "'--min-count'"],
        ),
        (
            vec!["serach", "exact"],
            vec!["unrecognized subcommand 'serach'", "'search'"],
        ),
        (
            vec!["search", "exact", "reads.tsv"],
            vec![
                "required arguments were not provided",
                "<ALLELES>",
                "<OUTPUT>",
            ],
        ),
        (
            vec!["search", "heptamer", "a", "b", "c", "d", "--chain", "IGHJ"],
            vec!["possible values: IGKV, IGLV, IGHV"],
        ),
        (
            vec!["discover", "alleles", "a", "b", "c", "--min-count", "-3"],
            vec!["'--min-count <N>'", "the smallest allowed value is 1"],
        ),
        // A sequence is in the table with at least one read, in every
        // command: a smallest count of 0 would be the same as 1.
        (
            vec!["discover", "alleles", "a", "b", "c", "--min-count", "0"],
            vec!["'--min-count <N>'", "the smallest allowed value is 1"],
        ),
        (
            vec![
                "discover",
                "alleles",
                "a",
                "b",
                "c",
                "--min-full-count",
                "0",
            ],
            vec!["'--min-full-count <N>'", "the smallest allowed value is 1"],
        ),
        (
            vec!["discover", "alleles", "a", "b", "c", "--gene", "x"],
            vec!["'--gene <V|D|J>'", "the gene type is V, D or J"],
        ),
        (
            vec!["discover", "alleles", "a", "b", "c", "--assign-with", "bwa"],
            vec!["possible values: builtin, blast"],
        ),
        (
            vec!["search", "nearest", "a", "b", "c", "--match", "0"],
            vec!["the smallest allowed value is 1"],
        ),
        (
            vec!["table", "filter", "other.tsv", "out.tsv", "-c", "a"],
            vec!["--pattern <PATTERN>"],
        ),
        (
            vec![
                "table",
                "filter",
                "other.tsv",
                "out.tsv",
                "-c",
                "a",
                "--operator",
                ">",
            ],
            vec!["--threshold <NUMBER>"],
        ),
        (
            vec![
                "table",
                "filter",
                "other.tsv",
                "out.tsv",
                "-c",
                "a",
                "--operator",
                "=",
                "--threshold",
                "1",
            ],
            vec!["is not a comparison; use one of <, <=, >=, >"],
        ),
        (
            vec!["fasta", "diff", "alleles.fa"],
            vec!["2 values required"],
        ),
        // A number that is none, in an option that takes any number.
        (
            vec![
                "table",
                "filter",
                "other.tsv",
                "out.tsv",
                "-c",
                "a",
                "--operator",
                ">",
                "--threshold",
                "NaN",
            ],
            vec!["'--threshold <NUMBER>'", "this is not a number"],
        ),
        (
            vec![
                "table",
                "filter",
                "other.tsv",
                "out.tsv",
                "-c",
                "a",
                "--operator",
                ">",
                "--threshold",
                "1e400",
            ],
            vec!["'--threshold <NUMBER>'", "this number is too large"],
        ),
        (
            vec!["analyze", "chimera", "a", "b", "--min-overlap", "-1"],
            vec!["'--min-overlap <BASES>'", "the smallest allowed value is 1"],
        ),
        (
            vec!["serve", "--port", "70000"],
            vec![
                "'--port <PORT>'",
                "a port is a whole number between 0 and 65535",
            ],
        ),
        // Text that a command reads by a rule of its own.
        (
            with(&["--rss", "banana"]),
            vec![
                "'--rss <PARTS>'",
                "'banana' is no part of the recombination signal",
                "heptamer, spacer and nonamer",
            ],
        ),
        (
            vec![
                "search",
                "genome",
                "candidates.tsv",
                "out.tsv",
                "genome.fa",
                "--region",
                "chr2",
            ],
            vec![
                "'chr2' is not a region",
                "for example chr2:88000000-90500000",
            ],
        ),
        (
            vec![
                "preprocess",
                "demultiplex",
                "reads.fq",
                "indices.tsv",
                "out.tsv",
                "--forward-array-index",
                "GGAT|CC",
            ],
            vec!["'--forward-array-index [<SEQUENCE>]': this is no array index, because '|' is no base"],
        ),
        // An option that is given has a value.
        (
            vec![
                "search",
                "genome",
                "candidates.tsv",
                "out.tsv",
                "genome.fa",
                "-s",
            ],
            vec!["a value is required for '--sequence-column <COLUMNS>'"],
        ),
        (
            with(&["--reference-genes"]),
            vec!["a value is required for '--reference-genes <GENE>...'"],
        ),
        // A short letter stands for one option in its group of commands.
        (
            vec![
                "search",
                "genome",
                "candidates.tsv",
                "out.tsv",
                "genome.fa",
                "-c",
                "14",
            ],
            vec!["unexpected argument '-c'"],
        ),
        (
            vec![
                "table",
                "count",
                "other.tsv",
                "out.tsv",
                "-g",
                "a",
                "-c",
                "rows",
            ],
            vec!["unexpected argument '-c'"],
        ),
        (
            vec![
                "table",
                "count",
                "other.tsv",
                "out.tsv",
                "-g",
                "a",
                "-k",
                "b",
            ],
            vec!["unexpected argument '-k'"],
        ),
        (
            vec!["table", "to-fasta", "other.tsv", "out.fa", "-d", "b"],
            vec!["unexpected argument '-d'"],
        ),
    ];
    for (arguments, expected) in cases {
        let said = refused(dir.path(), 2, &arguments);
        assert_says(&said, &expected);
    }
    assert_nothing_was_written(dir.path());
}

/// A pattern is checked where the command line is read, in every command
/// that takes one: the files named here do not even exist.
#[test]
fn a_pattern_that_is_none_is_refused_before_any_file_is_opened() {
    let dir = folder();
    let commands: [&[&str]; 8] = [
        &[
            "preprocess",
            "demultiplex",
            "no.fq",
            "no.tsv",
            "out.tsv",
            "--donor-pattern",
        ],
        &[
            "search",
            "genome",
            "no.tsv",
            "out.tsv",
            "no.fa",
            "--header-pattern",
        ],
        &[
            "table",
            "transform",
            "no.tsv",
            "out.tsv",
            "-c",
            "a",
            "-r",
            "x",
            "-p",
        ],
        &["table", "filter", "no.tsv", "out.tsv", "-c", "a", "-p"],
        &["table", "to-fasta", "no.tsv", "out.fa", "--name-pattern"],
        &["table", "to-fasta", "no.tsv", "out.fa", "--strip-pattern"],
        &[
            "table",
            "to-fasta",
            "no.tsv",
            "out.fa",
            "--description-pattern",
        ],
        &["fasta", "merge", "out.fa", "no.fa", "--strip-pattern"],
    ];
    for command in commands {
        let arguments: Vec<&str> = command.iter().copied().chain(["(["]).collect();
        let said = refused(dir.path(), 2, &arguments);
        let option = command[command.len() - 1];
        let long = if option == "-p" { "--pattern" } else { option };
        assert_says(
            &said,
            &[
                &format!("invalid value '([' for '{long} <PATTERN>'"),
                "'([' is not a valid pattern (regular expression)",
            ],
        );
        assert!(!said.contains("no such file"), "{said}");
    }
    assert_nothing_was_written(dir.path());
}

/// Settings that are each allowed but cannot be meant together need no
/// file to be found. They are a wrong command line: status 2, the pointer
/// to the help of the command, and no result.
#[test]
fn settings_that_contradict_each_other_are_a_wrong_command_line() {
    let dir = folder();
    let exact = ["search", "exact", "reads.tsv", "alleles.fa", "out.tsv"];
    let alleles = ["discover", "alleles", "reads.tsv", "alleles.fa", "out.tsv"];
    let with = |command: &[&'static str], extra: &[&'static str]| -> Vec<&'static str> {
        command.iter().chain(extra).copied().collect()
    };
    // (the command line, what must be said)
    let cases: Vec<(Vec<&str>, Vec<&str>)> = vec![
        (
            vec![
                "discover",
                "dgenes",
                "reads.tsv",
                "alleles.fa",
                "out.tsv",
                "--min-gene-length",
                "80",
                "--max-gene-length",
                "20",
            ],
            vec!["--min-gene-length (80) is larger than --max-gene-length (20)"],
        ),
        // A threshold that could never take effect: the reads with the
        // same flanks are a part of all reads of a sequence.
        (
            with(&exact, &["--min-count", "5", "--min-full-count", "8"]),
            vec![
                "--min-full-count (8) is larger than --min-count (5)",
                "raise --min-count to at least 8",
            ],
        ),
        (
            with(&alleles, &["--min-count", "5", "--min-full-count", "8"]),
            vec![
                "--min-full-count (8) is larger than --min-count (5)",
                "raise --min-count to at least 8",
            ],
        ),
        // An option of a way of working that was not chosen.
        (
            with(
                &alleles,
                &["--assign-with", "builtin", "--blast-args", "-task blastn"],
            ),
            vec!["--blast-args sets options of blastn"],
        ),
        (
            with(&alleles, &["--assign-with", "blast", "--min-identity", "0.9"]),
            vec!["--min-identity is an option of the built-in aligner"],
        ),
        (
            with(
                &alleles,
                &["--assign-with", "builtin", "--absorb-max-share", "0.1"],
            ),
            vec!["--absorb-max-share has no effect without --absorb-errors"],
        ),
        (
            with(&exact, &["--adjust-rss-side"]),
            vec![
                "--adjust-rss-side shortens the bases of --rss-side-bases",
                "--rss-side-bases and --read-border are not given",
            ],
        ),
        (
            with(&exact, &["--reference-genes", "IGHV1-1", "IGHV1-1*01"]),
            vec![
                "--reference-genes names IGHV1-1 and IGHV1-1*01, which both stand for the gene IGHV1-1",
            ],
        ),
        (
            vec![
                "preprocess",
                "merge-pairs",
                "reads.fq",
                "reads2.fq",
                "out.fastq",
                "--min-merged-length",
                "300",
                "--max-merged-length",
                "200",
            ],
            vec!["--min-merged-length (300) is larger than --max-merged-length (200)"],
        ),
        (
            vec![
                "search",
                "nearest",
                "reads.tsv",
                "alleles.fa",
                "out.tsv",
                "--format",
                "blast",
                "--match",
                "3",
            ],
            vec!["The BLAST format holds bit scores and E-values"],
        ),
        // A command that was told nothing to do, and a file pattern that
        // is none.
        (
            vec!["table", "exclude", "found.tsv", "out.tsv"],
            vec!["Nothing to exclude: name donors with --donors"],
        ),
        (
            vec!["table", "collect", "[", "out.tsv"],
            vec!["'[' is not a valid file pattern"],
        ),
    ];
    for (arguments, expected) in cases {
        let said = refused(dir.path(), 2, &arguments);
        assert_says(&said, &expected);
        assert!(said.starts_with("error: "), "{said}");
        let help = format!(
            "For more information, try 'immunediscover {} {} --help'.",
            arguments[0], arguments[1]
        );
        assert_says(&said, &[&help]);
    }
    assert_nothing_was_written(dir.path());
}

/// An option that takes several values takes every word up to the next
/// option. When it has taken the files of the command, the answer says so
/// and names the two ways out, and both work.
#[test]
fn files_taken_by_an_option_with_several_values_are_pointed_out() {
    let dir = folder();
    let said = refused(
        dir.path(),
        2,
        &[
            "preprocess",
            "demultiplex",
            "--more-reads",
            "reads2.fq",
            "reads.fq",
            "indices.tsv",
            "out.tsv",
        ],
    );
    assert_says(
        &said,
        &[
            "the following required arguments were not provided",
            "tip: '--more-reads' takes every word that follows it, up to the next option: \
             reads2.fq reads.fq indices.tsv out.tsv. Give the files of the command before \
             '--more-reads', or write '--' after its last value",
        ],
    );
    assert_nothing_was_written(dir.path());
    for arguments in [
        &[
            "preprocess",
            "demultiplex",
            "--more-reads",
            "reads2.fq",
            "--",
            "reads.fq",
            "indices.tsv",
            "out_marked.tsv",
        ][..],
        &[
            "preprocess",
            "demultiplex",
            "reads.fq",
            "indices.tsv",
            "out_before.tsv",
            "--more-reads",
            "reads2.fq",
        ],
    ] {
        let arguments: Vec<String> = arguments.iter().map(|a| a.to_string()).collect();
        let output = run(dir.path(), &arguments);
        let said = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{said}");
        assert_says(&said, &["2 files of reads with one index sheet"]);
    }
}

#[test]
fn faults_inside_a_file_are_reported_with_their_place() {
    let dir = folder();
    let write = |name: &str, content: &str| {
        std::fs::write(dir.path().join(name), content).expect("the file is written")
    };

    // A read without a sequence.
    write(
        "gap.tsv",
        "well\tdonor\tname\tgenomic_sequence\nA1\tD1\tr1\tACGT\nA1\tD1\tr2\t\n",
    );
    let said = refused(
        dir.path(),
        1,
        &["search", "exact", "gap.tsv", "alleles.fa", "out.tsv"],
    );
    assert_says(
        &said,
        &["gap.tsv: line 3 has no sequence in the column genomic_sequence"],
    );

    // A FASTQ file that breaks off.
    write("cut.fq", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nII\n");
    let said = refused(
        dir.path(),
        1,
        &[
            "preprocess",
            "demultiplex",
            "cut.fq",
            "indices.tsv",
            "out.tsv",
        ],
    );
    assert_says(
        &said,
        &[
            "cut.fq: read 2: sequence and qualities are of different length",
            "incomplete or damaged",
        ],
    );

    // A column that does not exist, close to one that does.
    let said = refused(
        dir.path(),
        1,
        &[
            "table",
            "select",
            "found.tsv",
            "out.tsv",
            "-c",
            "allele_nmae",
        ],
    );
    assert_says(
        &said,
        &[
            "found.tsv: there is no column 'allele_nmae'. Did you mean 'allele_name'?",
            "The table has the columns: donor, allele_name, gene, count",
        ],
    );

    // Text compared with a number.
    write("text.tsv", "a\tb\n1\tx\n2\ty\n");
    let said = refused(
        dir.path(),
        1,
        &[
            "table",
            "filter",
            "text.tsv",
            "out.tsv",
            "-c",
            "b",
            "--operator",
            ">",
            "--threshold",
            "1",
        ],
    );
    assert_says(&said, &["the column 'b' holds text", "use --pattern"]);

    // Tables that do not belong together, and a pattern matching nothing.
    let said = refused(dir.path(), 1, &["table", "collect", "*e*.tsv", "out.tsv"]);
    assert_says(&said, &["the columns differ from those of the first file"]);
    let said = refused(dir.path(), 1, &["table", "collect", "none*.tsv", "out.tsv"]);
    assert_says(&said, &["no file matches 'none*.tsv'"]);

    // A list of heptamers that is none, and a chain it does not have.
    write("broken.json", "{\"IGHV\": [\"CACAGTG\"");
    write("kappa.json", "{\"IGKV\": [\"CACAGTG\"]}");
    let heptamer = |json: &'static str| {
        refused(
            dir.path(),
            1,
            &[
                "search",
                "heptamer",
                "reads.tsv",
                "alleles.fa",
                "out.tsv",
                "s.tsv",
                "-j",
                json,
            ],
        )
    };
    assert_says(
        &heptamer("broken.json"),
        &[
            "broken.json: this is not a list of heptamers",
            "Expected JSON like",
        ],
    );
    assert_says(
        &heptamer("kappa.json"),
        &["kappa.json lists no heptamers for the chain IGHV; it has: IGKV"],
    );

    // A genome that is neither a file nor a known name, and one that is
    // no FASTA file.
    let genome = |genome: &'static str| {
        refused(
            dir.path(),
            1,
            &["search", "genome", "candidates.tsv", "out.tsv", genome],
        )
    };
    assert_says(
        &genome("hg99"),
        &[
            "there is no file 'hg99'",
            "known genomes (grch38, t2t, grch37)",
        ],
    );
    assert_says(
        &genome("other.tsv"),
        &["other.tsv", "this is not a FASTA file"],
    );
    let said = refused(
        dir.path(),
        1,
        &[
            "search",
            "genome",
            "candidates.tsv",
            "out.tsv",
            "genome.fa",
            "--chromosome",
            "2",
        ],
    );
    assert_says(
        &said,
        &[
            "No record of the genome belongs to chromosome 2",
            "Check --chromosome",
        ],
    );

    // A row of another length than the first line is refused with its line.
    write("uneven.tsv", "a\tb\n1\t2\n3\n4\t5\t6\n");
    let said = refused(
        dir.path(),
        1,
        &["table", "select", "uneven.tsv", "picked.tsv", "-c", "a"],
    );
    assert_says(
        &said,
        &["uneven.tsv: line 3 has 1 cell, but the first line names 2 columns"],
    );
}

#[test]
fn a_missing_blast_is_reported_at_the_start_with_the_way_out() {
    let dir = folder();
    let arguments = [
        "discover",
        "alleles",
        "reads.tsv",
        "alleles.fa",
        "out.tsv",
        "--assign-with",
        "blast",
    ];
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir.path())
        // A folder without programs.
        .env("PATH", dir.path().join("a_folder"))
        .output()
        .expect("the program starts");
    let said = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{said}");
    assert!(
        said.starts_with("error: blastn: the program was not found."),
        "{said}"
    );
    assert_says(
        &said,
        &["leave out `--assign-with blast`: the built-in aligner then assigns the reads and needs no other program"],
    );
    assert!(
        !dir.path().join(".immunediscover").exists(),
        "no work folder is made"
    );
}

/// Tables and command lines of version 0.17.0 or before: a column or an
/// option under its old name is refused with the name it has now, and
/// with how to go on. Nothing is read as if it had the new name.
#[test]
fn names_of_an_earlier_version_are_refused_with_the_names_of_now() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let write = |name: &str, content: &str| std::fs::write(at.join(name), content).unwrap();
    write(
        "reads.tsv",
        "well\tcase\tname\tgenomic_sequence\n1\tD1\tr1\tACGTACGTACGTACGTACGT\n",
    );
    write(
        "found.tsv",
        "well\tcase\tgene\tallele_name\tsequence\tcount\n1\tD1\tIGHV1-1\tIGHV1-1*01\tACGT\t30\n",
    );
    write(
        "indices.tsv",
        "forward_index\treverse_index\tcase\nACGT\tTTGG\tD1\n",
    );
    write("db.fasta", ">IGHV1-1*01\nACGTACGTACGTACGTACGT\n");
    write(
        "R1.fastq",
        "@r1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n",
    );
    let note = "The column 'case' is called 'donor' since immunediscover 0.18.0, and the table is of an earlier version. Make it again with this version, or rename the column in the first line of the file";
    for arguments in [
        &["search", "exact", "reads.tsv", "db.fasta", "out.tsv"][..],
        &["search", "nearest", "reads.tsv", "db.fasta", "out.tsv"],
        &["analyze", "genotype", "found.tsv", "out.tsv"],
        &[
            "table",
            "to-fasta",
            "found.tsv",
            "out.fasta",
            "--min-donors",
            "2",
        ],
        &["table", "exclude", "found.tsv", "out.tsv", "--donors", "D1"],
        &[
            "preprocess",
            "demultiplex",
            "R1.fastq",
            "indices.tsv",
            "out.tsv",
        ],
    ] {
        let said = refused(at, 1, arguments);
        assert_says(&said, &[note]);
    }
    for (arguments, old, new) in [
        (
            &[
                "analyze",
                "genotype",
                "found.tsv",
                "out.tsv",
                "--case-column",
                "case",
            ][..],
            "--case-column",
            "--donor-column",
        ),
        (
            &[
                "preprocess",
                "demultiplex",
                "R1.fastq",
                "indices.tsv",
                "out.tsv",
                "--case-pattern=D",
            ],
            "--case-pattern",
            "--donor-pattern",
        ),
        (
            &[
                "table",
                "to-fasta",
                "found.tsv",
                "out.fasta",
                "--min-cases",
                "2",
            ],
            "--min-cases",
            "--min-donors",
        ),
        (
            &[
                "search",
                "exact",
                "reads.tsv",
                "db.fasta",
                "out.tsv",
                "--min-case-median-ratio",
                "0",
            ],
            "--min-case-median-ratio",
            "--min-donor-median-ratio",
        ),
        (&["serve", "--workdir", "kept"], "--workdir", "--work-dir"),
    ] {
        let said = refused(at, 2, arguments);
        assert_says(
            &said,
            &[&format!(
                "tip: '{old}' is called '{new}' since immunediscover 0.18.0"
            )],
        );
    }
}
