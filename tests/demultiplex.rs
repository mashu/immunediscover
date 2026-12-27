//! `preprocess demultiplex` from the command line: what it writes, under
//! which names, and what it refuses before a plate is read for nothing.
//! The rule that gives a read to a well is tested in the unit tests of
//! `src/commands/preprocess/demultiplex/fate.rs`.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use common::*;
use immunediscover::commands::preprocess::demultiplex::WELL_COLUMNS;

/// Two wells: D1 and D3.
const TWO_WELLS: &str = "AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n";
const INSERT: &str = "GATTACAGATTACAGATTACAGATTACAGATTACA";

/// A read of the well D1 or D3 of [`TWO_WELLS`], with `insert` between
/// its indices.
fn of_d1(insert: &str) -> String {
    format!("AACCGGTT{insert}TTGGCCAA")
}

fn of_d3(insert: &str) -> String {
    format!("CCCCAAAA{insert}GGGGTTTT")
}

/// The files of a folder whose names begin with `start`.
fn files_starting(dir: &Path, start: &str) -> BTreeSet<String> {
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
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    let short = "ACGT";
    write(
        at,
        "library1.fastq",
        fastq(&[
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
        fastq(&[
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
    assert_eq!(files_starting(at, "demux.tsv"), BTreeSet::new());

    // Two reads of one name in one file, the first or the second read of
    // it, and one that lies the other way.
    let turned = reverse_complement(&of_d3(INSERT));
    for (repeated, first) in [("r1", 1), ("r2", 2), ("r3", 3)] {
        write(
            at,
            "twice.fastq",
            fastq(&[
                ("r1", of_d1(INSERT)),
                ("r2", of_d3(INSERT)),
                ("r3", turned.clone()),
                (repeated, of_d3(INSERT)),
            ]),
        );
        let arguments = demultiplex("twice.fastq", &[]);
        let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
        let said = refused_with(1, at, &arguments);
        assert!(
            said.contains(&format!(
                "twice.fastq: read 4 has the name {repeated}, and so has read {first} of this file."
            )),
            "{said}"
        );
        assert_eq!(files_starting(at, "demux.tsv"), BTreeSet::new());
    }
    // And one that a read of the second of three files has.
    let last = fastq(&[("own", of_d1(INSERT)), ("read4", of_d1(INSERT))]);
    write(at, "library3.fastq", last);
    write(
        at,
        "library2.fastq",
        fastq(&[("other", of_d1(INSERT)), ("read4", of_d3(INSERT))]),
    );
    let more = ["--more-reads", "library2.fastq", "library3.fastq"];
    let arguments = demultiplex("library1.fastq", &more);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    let said = refused_with(1, at, &arguments);
    assert!(
        said.contains(
            "library3.fastq: read 2 has the name read4, and so has read 2 of library2.fastq."
        ),
        "{said}"
    );

    // The second library under names of its own. Its read3 and read4
    // share their names with reads of the first library that are not in
    // the table.
    write(
        at,
        "library2.fastq",
        fastq(&[
            ("read3", of_d1(INSERT)),
            ("read4", of_d3(INSERT)),
            ("library2_read1", of_d3(INSERT)),
        ]),
    );
    let arguments = demultiplex("library1.fastq", &["--more-reads", "library2.fastq"]);
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    quiet(at, &arguments);
    let reads = table(at.join("demux.tsv.gz"));
    assert_eq!(
        column(&reads, "name"),
        ["read1", "read2", "read3", "read4", "library2_read1"]
    );
    assert_eq!(column(&reads, "donor"), ["D1", "D3", "D1", "D3", "D3"]);

    // A read without a name cannot be told apart from any other.
    write(at, "nameless.fastq", fastq(&[("", of_d1(INSERT))]));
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
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    write(at, "none.fastq", fastq(&[("stray", INSERT.to_string())]));
    quiet(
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
    // Every well of the sheet has its row, with nothing in it but its
    // number of reads.
    let none = rows(&text(at, "none.tsv.wells.tsv"));
    assert_eq!(none.len(), 3);
    assert_eq!(none[0], WELL_COLUMNS);
    let empty = |well: &str, donor: &str, forward: &str, reverse: &str| -> Vec<String> {
        [well, donor, forward, reverse, "0", "", "", "", "", "", ""]
            .map(str::to_string)
            .to_vec()
    };
    assert_eq!(none[1], empty("1", "D1", "AACCGGTT", "TTGGCCAA"));
    assert_eq!(none[2], empty("2", "D3", "CCCCAAAA", "GGGGTTTT"));

    // Well 1 has one read of 51 bases, well 2 two reads of 51 and 55.
    // Every base is of quality 40: an error in 10,000 bases, so 0.0051
    // and 0.0055 expected errors.
    write(
        at,
        "some.fastq",
        fastq(&[
            ("a", of_d1(INSERT)),
            ("b", of_d3(INSERT)),
            ("c", of_d3(&format!("{INSERT}ACGT"))),
        ]),
    );
    quiet(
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
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    write(
        at,
        "first.fastq",
        fastq(&[
            ("a", of_d1(INSERT)),
            ("b", of_d3(INSERT)),
            ("stray", INSERT.to_string()),
        ]),
    );
    write(at, "second.fastq", fastq(&[("c", of_d1(INSERT))]));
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
        quiet(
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
            files_starting(at, "demux"),
            all.iter().map(|name| name.to_string()).collect(),
            "{output}"
        );
    }
    // Another run under the other name: one well, no read without
    // indices.
    quiet(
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
    assert_eq!(files_starting(at, "demux"), left);
    let wells = rows(&text(at, "demux.tsv.wells.tsv"));
    assert_eq!(wells.len(), 3);
    assert_eq!(wells[1][..5], ["1", "D1", "AACCGGTT", "TTGGCCAA", "1"]);
    assert_eq!(wells[2][..5], ["2", "D3", "CCCCAAAA", "GGGGTTTT", "0"]);
}

/// A well that no read was given to has no row in the table of the
/// reads, nor in any table made from it. The log names it by its number,
/// and its row of the table of the wells says that it has no read; a
/// well that --donor-pattern leaves out was not asked for.
#[test]
fn a_well_without_a_read_is_named_and_has_its_row() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let sheet = format!("{SHEET}{TWO_WELLS}\t\t\nGGAAGGAA\tCCTTCTTC\tD4\nTTTTCCCC\tACACACAC\tE5\n");
    write(at, "indices.tsv", sheet);
    write(
        at,
        "reads.fastq",
        fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
    );
    let demultiplex = |output: &str, more: &[&str]| -> String {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            "reads.fastq",
            "indices.tsv",
            output,
            "-l",
            "0",
        ];
        arguments.extend(more);
        quiet(at, &arguments)
    };
    let said = demultiplex("all.tsv", &[]);
    assert!(
        said.contains("2 wells of the index sheet got no read: 4, 5."),
        "{said}"
    );
    assert!(!said.contains("D4") && !said.contains("E5"), "{said}");
    let counts: Vec<[String; 3]> = rows(&text(at, "all.tsv.wells.tsv"))[1..]
        .iter()
        .map(|row| [row[0].clone(), row[1].clone(), row[4].clone()])
        .collect();
    assert_eq!(
        counts,
        [
            ["1", "D1", "1"],
            ["2", "D3", "1"],
            ["4", "D4", "0"],
            ["5", "E5", "0"]
        ]
        .map(|row| row.map(str::to_string))
    );
    let said = demultiplex("some.tsv", &["--donor-pattern", "^D"]);
    assert!(
        said.contains("1 well of the index sheet got no read: 4."),
        "{said}"
    );
    assert_eq!(rows(&text(at, "some.tsv.wells.tsv")).len(), 4);
    // Nothing to say when every well has reads.
    let said = demultiplex("full.tsv", &["--donor-pattern", "^D[13]$"]);
    assert!(!said.contains("got no read"), "{said}");
}

/// The guide lets the index sheet be saved with commas, as a spreadsheet
/// program does: the result is that of the sheet with tabs.
#[test]
fn an_index_sheet_with_commas_gives_the_result_of_one_with_tabs() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let tabs = format!("{SHEET}{TWO_WELLS}");
    write(at, "indices.tsv", &tabs);
    write(
        at,
        "indices.csv",
        tabs.replace('\t', ",").replace("D3", "\"D3\""),
    );
    write(
        at,
        "reads.fastq",
        fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
    );
    for (sheet, output) in [("indices.tsv", "tabs.tsv"), ("indices.csv", "commas.tsv")] {
        quiet(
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
    }
    assert_eq!(unpacked(at, "commas.tsv.gz"), unpacked(at, "tabs.tsv.gz"));
    assert_eq!(
        text(at, "commas.tsv.wells.tsv"),
        text(at, "tabs.tsv.wells.tsv")
    );
}

/// The reverse index of well 1 is its forward index read from the other
/// end. A read of it that lies the other way carries the pair as well,
/// and is given to the donor turned, so that no later step finds an
/// allele in it. The run says so, by the number of the row, and only
/// then.
#[test]
fn a_row_that_is_itself_turned_round_is_warned_of() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "own.tsv",
        format!("{SHEET}CCCCAAAA\tGGGGTTTA\tD1\nAACCGGTG\tCACCGGTT\tD3\n"),
    );
    write(
        at,
        "other.tsv",
        format!("{SHEET}{TWO_WELLS}CCCCAAAG\tGGGGTTTG\tD4\n"),
    );
    write(
        at,
        "reads.fastq",
        fastq(&[("a", format!("AACCGGTG{INSERT}CACCGGTT"))]),
    );
    let demultiplex = |sheet: &str, output: &str| {
        quiet(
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
        )
    };
    let said = demultiplex("own.tsv", "own-turn.tsv");
    assert!(
        said.contains("forward index read from its other end (rows 2)"),
        "{said}"
    );
    let said = demultiplex("other.tsv", "other-turn.tsv");
    assert!(!said.contains("read from its other end"), "{said}");
}

/// bcl2fastq writes blocked gzip without the empty block that other
/// programs put at the end. Such a file of reads is read whole, with a
/// warning, because a file that was cut off can look the same; a table
/// of this program that lacks the block was cut off, and is refused.
#[test]
fn reads_in_blocked_gzip_without_its_last_block_are_read_whole() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    let reads: Vec<(String, String)> = (0..2000)
        .map(|n| {
            (
                format!("r{n}"),
                if n % 2 == 0 {
                    of_d1(INSERT)
                } else {
                    of_d3(INSERT)
                },
            )
        })
        .collect();
    let plain: Vec<(&str, String)> = reads
        .iter()
        .map(|(name, read)| (name.as_str(), read.clone()))
        .collect();
    write(at, "whole.fastq", fastq(&plain));
    // The program writes blocked gzip itself.
    let mut blocks = immunediscover::io::bgzf::BgzfWriter::new(Vec::new());
    std::io::Write::write_all(&mut blocks, fastq(&plain).as_bytes()).unwrap();
    let (mut packed, _) = blocks.finish().unwrap();
    packed.truncate(packed.len() - immunediscover::io::bgzf::END_LENGTH);
    std::fs::write(at.join("run.fastq.gz"), &packed).unwrap();
    let demultiplex = |reads: &str, output: &str| {
        quiet(
            at,
            &[
                "preprocess",
                "demultiplex",
                reads,
                "indices.tsv",
                output,
                "-l",
                "0",
            ],
        )
    };
    let said = demultiplex("whole.fastq", "whole.tsv");
    assert!(!said.contains("lacks the block"), "{said}");
    let said = demultiplex("run.fastq.gz", "run.tsv");
    assert!(
        said.contains("run.fastq.gz (reads of the sequencing run) lacks the block"),
        "{said}"
    );
    assert_eq!(unpacked(at, "run.tsv.gz"), unpacked(at, "whole.tsv.gz"));
}

/// The table of the wells is a result of the run, named like one: the
/// record of the run lists it, and a run whose table of wells is gone is
/// not taken for done.
#[test]
fn the_table_of_the_wells_is_a_result_of_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    write(
        at,
        "reads.fastq",
        fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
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
    let said = quiet(at, &demultiplex);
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
    let said = quiet(at, &demultiplex);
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
    write(at, "indices.tsv", format!("\n\n{SHEET}{TWO_WELLS}"));
    write(
        at,
        "indices.csv",
        format!("\r\n{}", format!("{SHEET}{TWO_WELLS}").replace('\t', ",")),
    );
    write(
        at,
        "reads.fastq",
        fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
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
        assert!(files_starting(at, output).is_empty(), "{sheet}");
    }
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
        format!(
            "{SHEET}CCCCAAAA\tGGGGTTTT\tD0\n{forward}\t{reverse}\tdonor-A\n{}\t{}\tdonor-B\n",
            reverse_complement(reverse),
            reverse_complement(forward)
        ),
    );
    let read = format!("{forward}{INSERT}{reverse}");
    // The read of donor-A as it lies the other way carries the indices
    // of donor-B.
    assert!(
        reverse_complement(&read).starts_with(&reverse_complement(reverse))
            && reverse_complement(&read).ends_with(&reverse_complement(forward))
    );
    write(
        at,
        "reads.fastq",
        fastq(&[("a", read.clone()), ("a_turned", reverse_complement(&read))]),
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
        assert_eq!(
            files_starting(at, "demux.tsv"),
            BTreeSet::new(),
            "{array:?}"
        );
    }

    // With an array index: the read starts with 2 bases, the array
    // index, 24 bases and then the forward index of its well.
    let lead = "GTTTGACCAACGTTGCAAGGCTTAACCGGTACC";
    write(
        at,
        "array.fastq",
        fastq(&[
            ("a", format!("{lead}{read}")),
            ("a_turned", format!("{lead}{}", reverse_complement(&read))),
        ]),
    );
    quiet(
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
    assert_eq!(column(&reads, "donor"), ["donor-A", "donor-B"]);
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
        format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\n"),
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
            let reverse = reverse_complement(&fragment);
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
        quiet(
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
        quiet(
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
/// a folder named after the result. A run that stops while it writes
/// leaves neither these files nor the folder it made, and a folder that
/// was there keeps what it held. A file of reads that has the name of a
/// file per donor is refused before anything is written.
#[test]
fn a_run_with_split_that_stops_leaves_no_folder_and_no_file_of_reads_is_written_over() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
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
    assert!(!at.join("out.tsv.split").exists());
    assert!(files_starting(at, "out.tsv").is_empty());

    // A folder that was there stays, with what it held.
    std::fs::create_dir(at.join("out.tsv.split")).unwrap();
    write(at, "out.tsv.split/notes.txt", "mine\n");
    refused_with(1, at, &arguments);
    assert_eq!(text(at, "out.tsv.split/notes.txt"), "mine\n");
    assert_eq!(
        files_starting(&at.join("out.tsv.split"), ""),
        BTreeSet::from(["notes.txt".to_string()])
    );

    // The reads of a second library lie where the reads of D1 would go.
    write(at, "plate.fastq", &reads);
    std::fs::create_dir(at.join("two.tsv.split")).unwrap();
    write(at, "two.tsv.split/D1.fastq", &reads);
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "two.tsv",
        "--more-reads",
        "two.tsv.split/D1.fastq",
    ];
    arguments.extend(split);
    let said = refused_with(1, at, &arguments);
    assert!(said.contains("two.tsv.split/D1.fastq"), "{said}");
    assert_eq!(text(at, "two.tsv.split/D1.fastq"), reads);
    assert_eq!(
        files_starting(at, "two.tsv"),
        BTreeSet::from(["two.tsv.split".to_string()])
    );

    // A file where the folder of the result would be is refused before
    // anything is written, and stays.
    write(at, "three.tsv.split", "mine\n");
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "three.tsv",
    ];
    arguments.extend(split);
    let said = refused_with(1, at, &arguments);
    assert!(
        said.contains("three.tsv.split (output): with --split the reads of every donor are written into a folder of this name, and a file lies there"),
        "{said}"
    );
    assert_eq!(text(at, "three.tsv.split"), "mine\n");
    assert_eq!(
        files_starting(at, "three.tsv"),
        BTreeSet::from(["three.tsv.split".to_string()])
    );

    // A run that ends well writes a file per donor.
    let mut arguments = vec![
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "one.tsv",
    ];
    arguments.extend(split);
    quiet(at, &arguments);
    assert_eq!(
        files_starting(&at.join("one.tsv.split"), ""),
        BTreeSet::from(["D1.fastq".to_string(), "D3.fastq".to_string()])
    );
}

/// Two results of one plate keep their files per donor apart: each has
/// a folder of its own. A second result does not replace the files of
/// the first, and a run of one result that writes fewer donors removes
/// the file of the donor it no longer writes from its own folder only,
/// never the file another result lists in its record.
#[test]
fn every_result_with_split_has_a_folder_of_its_own() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    // The same wells under other names: a corrected sheet.
    let renamed = format!("{SHEET}{TWO_WELLS}")
        .replace("\tD1", "\tDX")
        .replace("\tD3", "\tD1")
        .replace("\tDX", "\tD3");
    write(at, "renamed.tsv", &renamed);
    let one_donor: String = format!("{SHEET}{TWO_WELLS}")
        .lines()
        .filter(|line| !line.ends_with("\tD3"))
        .map(|line| format!("{line}\n"))
        .collect();
    write(at, "one-donor.tsv", &one_donor);
    let d1 = fastq(&[("a", of_d1(INSERT))]);
    let d3 = fastq(&[("b", of_d3(INSERT))]);
    write(
        at,
        "plate.fastq",
        fastq(&[("a", of_d1(INSERT)), ("b", of_d3(INSERT))]),
    );
    let demultiplex = |sheet: &str, result: &str| {
        quiet(
            at,
            &[
                "preprocess",
                "demultiplex",
                "plate.fastq",
                sheet,
                result,
                "--split",
                "-l",
                "0",
            ],
        )
    };
    demultiplex("indices.tsv", "a.tsv");
    demultiplex("renamed.tsv", "b.tsv");
    // Each result has its own folder, with the reads its sheet gives
    // each donor.
    assert_eq!(text(at, "a.tsv.split/D1.fastq"), d1);
    assert_eq!(text(at, "a.tsv.split/D3.fastq"), d3);
    assert_eq!(text(at, "b.tsv.split/D1.fastq"), d3);
    assert_eq!(text(at, "b.tsv.split/D3.fastq"), d1);
    for result in ["a.tsv", "b.tsv"] {
        let record = text(at, &format!("{result}.run.tsv"));
        for donor in ["D1", "D3"] {
            assert!(
                record.contains(&format!("wrote\t{result}.split/{donor}.fastq\t")),
                "{record}"
            );
        }
    }
    let b = files_starting(&at.join("b.tsv.split"), "");
    // A run of `a.tsv` with a sheet that lacks D3 removes D3 of `a.tsv`,
    // and nothing of `b.tsv`.
    let said = demultiplex("one-donor.tsv", "a.tsv");
    assert!(said.contains("a.tsv.split/D3.fastq"), "{said}");
    assert_eq!(
        files_starting(&at.join("a.tsv.split"), ""),
        BTreeSet::from(["D1.fastq".to_string()])
    );
    assert_eq!(files_starting(&at.join("b.tsv.split"), ""), b);
    assert_eq!(text(at, "b.tsv.split/D1.fastq"), d3);
    assert_eq!(text(at, "b.tsv.split/D3.fastq"), d1);
}

/// `well` and `donor` of every read of a demultiplexed table, as
/// `well:donor`.
fn wells_of(dir: &Path, name: &str) -> Vec<String> {
    let reads = table(dir.join(name));
    column(&reads, "well")
        .into_iter()
        .zip(column(&reads, "donor"))
        .map(|(well, donor)| format!("{well}:{donor}"))
        .collect()
}

/// The well of a read is the row of its donor in the index sheet. A
/// blank line is a well that is not used, like a row of empty cells: the
/// rows after it keep their numbers. (A blank line was passed over, so
/// that every well after it had the number of the well before.)
#[test]
fn a_blank_line_in_the_index_sheet_is_a_well_that_is_not_used() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    two_reads(at);
    for (name, unused) in [("blank", "\n"), ("windows", "\r\n"), ("tabs", "\t\t\n")] {
        std::fs::write(
            at.join(format!("{name}.sheet.tsv")),
            format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\n{unused}CCCCAAAA\tGGGGTTTT\tD3\n\n"),
        )
        .unwrap();
        let said = quiet(
            at,
            &[
                "preprocess",
                "demultiplex",
                "tiny.fastq",
                &format!("{name}.sheet.tsv"),
                &format!("{name}.tsv"),
                "-l",
                "0",
            ],
        );
        assert_eq!(
            wells_of(at, &format!("{name}.tsv.gz")),
            ["1:D1", "3:D3"],
            "{name}"
        );
        // The blank line at the end of the sheet is no well.
        assert!(said.contains("has 3 rows, one for every well"), "{said}");
        assert!(
            said.contains("1 row of the index sheet lacks an index"),
            "{said}"
        );
    }
}

/// An index is bases. Written as a pattern it is refused, in the sheet
/// and in `--forward-array-index`: `AAAAAAAA|CCCCCCCC` was taken as a
/// pattern, and its second half matched reads at their very start,
/// outside the layout with an array index.
#[test]
fn an_index_is_bases_and_its_text_is_never_a_pattern() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let spacer = "ACGTACGTACGTACGTACGTACGT";
    std::fs::write(
        at.join("alt.fastq"),
        fastq(&[
            (
                "x2_array_layout",
                format!("TTGGATCCGA{spacer}CCCCCCCC{SHORT_INSERT}TTGGCCAA"),
            ),
            ("x3_no_array", format!("CCCCCCCC{SHORT_INSERT}TTGGCCAA")),
        ]),
    )
    .unwrap();
    std::fs::write(
        at.join("alt.sheet.tsv"),
        format!("{SHEET}AAAAAAAA|CCCCCCCC\tTTGGCCAA\tD1\n"),
    )
    .unwrap();
    let demultiplex = |sheet: &'static str, output: &'static str, array: &'static str| {
        vec![
            "preprocess",
            "demultiplex",
            "alt.fastq",
            sheet,
            output,
            "-l",
            "0",
            "--forward-array-index",
            array,
        ]
    };
    let said = refused(at, &demultiplex("alt.sheet.tsv", "alt.tsv", "GGATCCGA"));
    assert!(
        said.contains("alt.sheet.tsv")
            && said.contains(
                "row 1 of the index sheet has the forward index 'AAAAAAAA|CCCCCCCC', and '|' is no base"
            ),
        "{said}"
    );
    assert!(!at.join("alt.tsv.gz").exists());

    // The index as bases: only the read of the layout is given to the well.
    std::fs::write(
        at.join("plain.sheet.tsv"),
        format!("{SHEET}cccccccc\tTTGGCCAA\tD1\n"),
    )
    .unwrap();
    quiet(at, &demultiplex("plain.sheet.tsv", "plain.tsv", "ggatccga"));
    assert_eq!(
        column(&table(at.join("plain.tsv.gz")), "name"),
        ["x2_array_layout"]
    );

    // The array index is bases as well.
    let said = refused(
        at,
        &demultiplex("plain.sheet.tsv", "never.tsv", "GGATCCGA|TTGGATCC"),
    );
    assert!(
        said.contains(
            "'--forward-array-index [<SEQUENCE>]': this is no array index, because '|' is no base"
        ),
        "{said}"
    );
    assert!(!at.join("never.tsv.gz").exists());

    // A place that may hold one of several bases is written with its
    // letter: S is C or G, N is any base.
    std::fs::write(
        at.join("codes.sheet.tsv"),
        format!("{SHEET}CCCCSCCN\tTTGGCCAA\tD1\n"),
    )
    .unwrap();
    std::fs::write(
        at.join("codes.fastq"),
        fastq(&[
            ("c", format!("CCCCCCCA{SHORT_INSERT}TTGGCCAA")),
            ("g", format!("CCCCGCCT{SHORT_INSERT}TTGGCCAA")),
            ("t", format!("CCCCTCCA{SHORT_INSERT}TTGGCCAA")),
        ]),
    )
    .unwrap();
    quiet(
        at,
        &[
            "preprocess",
            "demultiplex",
            "codes.fastq",
            "codes.sheet.tsv",
            "codes.tsv",
            "-l",
            "0",
        ],
    );
    assert_eq!(column(&table(at.join("codes.tsv.gz")), "name"), ["c", "g"]);
}

/// Two rows of the sheet that one read could be given to are refused
/// with both rows named, and no donor. (The first row took every read,
/// and the second donor had none, without a word.)
#[test]
fn rows_of_the_index_sheet_that_cannot_be_told_apart_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    two_reads(at);
    let demultiplex = |sheet: &str| {
        std::fs::write(at.join("sheet.tsv"), format!("{SHEET}{sheet}")).unwrap();
        refused(
            at,
            &[
                "preprocess",
                "demultiplex",
                "tiny.fastq",
                "sheet.tsv",
                "out.tsv",
                "-l",
                "0",
            ],
        )
    };
    let said = demultiplex(
        "AACCGGTT\tTTGGCCAA\tfirst-donor\n\t\tA2\n\t\tA3\nCCCCAAAA\tGGGGTTTT\tD3\naaccggtt\tTTGGCCAA\tother-donor\n",
    );
    assert!(
        said.contains("rows 1 and 5 of the index sheet have the same pair of indices"),
        "{said}"
    );
    assert!(
        !said.contains("first-donor") && !said.contains("other-donor"),
        "{said}"
    );
    // An index that is the start of another one.
    let said = demultiplex("AACCGGTT\tTTGGCCAA\tD1\nAACCGGTTA\tTTGGCCAA\tD2\n");
    assert!(
        said.contains("rows 1 and 2 of the index sheet cannot be told apart"),
        "{said}"
    );
    // Half a pair of indices, and a well without a donor.
    let said = demultiplex("AACCGGTT\t\tD1\n");
    assert!(
        said.contains("row 1 of the index sheet has a forward index but no reverse index"),
        "{said}"
    );
    let said = demultiplex("AACCGGTT\tTTGGCCAA\t\n");
    assert!(
        said.contains("row 1 of the index sheet has indices but no donor"),
        "{said}"
    );
    assert_eq!(
        files(at),
        BTreeSet::from(["sheet.tsv".to_string(), "tiny.fastq".to_string()])
    );
}

/// The pattern of `--donor-pattern` is looked for anywhere in the name of
/// a donor, as the help says. (It was held to the start of the name:
/// `1$` kept no donor at all, and the table of outcomes still counted
/// every read as given to a donor.)
#[test]
fn the_donor_pattern_is_looked_for_anywhere_in_the_name() {
    let (dir, _) = plate_folder();
    let at = dir.path();
    let said = quiet(
        at,
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "ones.tsv",
            "--donor-pattern",
            "1$",
            "--split",
        ],
    );
    let reads = table(at.join("ones.tsv.gz"));
    let donors: BTreeSet<String> = column(&reads, "donor").into_iter().collect();
    assert_eq!(
        donors,
        BTreeSet::from(["D01".to_string(), "D11".to_string()])
    );
    assert!(
        said.contains("--donor-pattern '1$': 2 of the 12 donors of the index sheet are kept"),
        "{said}"
    );

    // What the table of outcomes calls given to a donor is in the table.
    let outcomes = table(at.join("ones.tsv.reads.tsv"));
    let count = |outcome: &str| -> usize {
        let at = column(&outcomes, "outcome")
            .iter()
            .position(|found| found == outcome)
            .unwrap_or_else(|| panic!("no outcome {outcome}"));
        column(&outcomes, "reads")[at].parse().unwrap()
    };
    assert_eq!(count("given to a donor"), reads.nrows());
    assert_eq!(count("donor left out"), 5 * reads.nrows());
    assert_eq!(
        column(&outcomes, "reads")
            .iter()
            .map(|n| n.parse::<usize>().unwrap())
            .sum::<usize>(),
        3840
    );
    // So are the wells, and the files per donor.
    let wells = table(at.join("ones.tsv.wells.tsv"));
    assert_eq!(column(&wells, "donor"), ["D01", "D11"]);
    assert_eq!(
        files(&at.join("ones.tsv.split")),
        BTreeSet::from(["D01.fastq".to_string(), "D11.fastq".to_string()])
    );

    // A pattern that is found in no donor would give an empty table.
    let said = refused(
        at,
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "none.tsv",
            "--donor-pattern",
            "^1",
        ],
    );
    assert!(
        said.contains(
            "--donor-pattern: the pattern '^1' is found in the name of none of the 12 donors"
        ),
        "{said}"
    );
    assert!(!at.join("none.tsv.gz").exists());
}

/// With `--no-unassigned` no file of reads without indices stands beside
/// the result. (The file of an earlier run stayed, and the record of the
/// run listed it as written by this run.)
#[test]
fn no_unassigned_leaves_no_file_of_an_earlier_run() {
    let (dir, _) = plate_folder();
    let at = dir.path();
    // A read without indices of the sheet.
    let mut reads = text(at, "plate.fastq");
    reads.push_str(&fastq(&[("stray", "ACGT".repeat(80))]));
    std::fs::write(at.join("plate.fastq"), reads).unwrap();
    let demultiplex = [
        "preprocess",
        "demultiplex",
        "plate.fastq",
        "indices.tsv",
        "st.tsv",
    ];
    run(at, &[&demultiplex[..], &["--no-plot"]].concat());
    assert!(at.join("st.tsv.unassigned.fastq.gz").exists());
    assert!(text(at, "st.tsv.run.tsv").contains("st.tsv.unassigned.fastq.gz"));

    run(
        at,
        &[&demultiplex[..], &["--no-unassigned", "--no-plot"]].concat(),
    );
    assert!(!at.join("st.tsv.unassigned.fastq.gz").exists());
    assert!(!text(at, "st.tsv.run.tsv").contains("unassigned.fastq.gz"));
}

/// A file of reads that is given twice is refused: every read of it
/// would be counted twice. (It was read twice without a word.)
#[test]
fn a_file_of_reads_given_twice_is_refused() {
    let (dir, _) = plate_folder();
    let at = dir.path();
    std::fs::copy(at.join("plate.fastq"), at.join("second.fastq")).unwrap();
    for more in [
        vec!["plate.fastq"],
        vec!["./plate.fastq"],
        vec!["second.fastq", "second.fastq"],
    ] {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "twice.tsv",
            "--more-reads",
        ];
        arguments.extend(&more);
        let said = refused(at, &arguments);
        assert!(
            said.contains("this file of reads is given more than once"),
            "{more:?}: {said}"
        );
        assert!(!at.join("twice.tsv.gz").exists(), "{more:?}");
    }
    // Two files with the same reads under two names are two files, but
    // their reads have the same names: the table would give every name
    // to two reads, so the run is refused and leaves no table.
    let said = refused(
        at,
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "both.tsv",
            "--more-reads",
            "second.fastq",
        ],
    );
    assert!(
        said.contains("second.fastq: read 1 has the name read0, and so has read 1 of plate.fastq"),
        "{said}"
    );
    assert!(!at.join("both.tsv.gz").exists());
}

/// A warning that something is wrong with the sheet or the order of the
/// files is given from a share of the reads on: more than half without
/// indices, and more than nine in ten that lie the other way.
#[test]
fn the_warnings_about_the_reads_begin_where_they_are_said_to() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "indices.tsv", format!("{SHEET}{TWO_WELLS}"));
    // So many reads of a donor, so many that lie the other way, and so many
    // without indices.
    let said = |straight: usize, turned: usize, without: usize| {
        let straight = std::iter::repeat_n(of_d1(INSERT), straight);
        let turned = std::iter::repeat_n(reverse_complement(&of_d3(INSERT)), turned);
        let without = std::iter::repeat_n(INSERT.to_string(), without);
        let names: Vec<String> = (0..).map(|n| format!("r{n}")).take(100).collect();
        let reads: Vec<(&str, String)> = (names.iter().map(String::as_str))
            .zip(straight.chain(turned).chain(without))
            .collect();
        write(at, "reads.fastq", fastq(&reads));
        let command = ["preprocess", "demultiplex", "reads.fastq", "indices.tsv"];
        quiet(at, &[&command[..], &["demux.tsv", "-l", "30"]].concat())
    };
    let no_indices = "More than half of the reads carry no pair of indices";
    assert!(!said(5, 0, 5).contains(no_indices));
    assert!(said(4, 0, 6).contains(no_indices));
    let other_way = "Nearly all reads of the run lay the other way";
    let nine_in_ten = said(1, 9, 0);
    assert!(
        nine_in_ten.contains("9 of these (90.0 %) carry their indices")
            && !nine_in_ten.contains(other_way),
        "{nine_in_ten}"
    );
    assert!(said(0, 10, 0).contains(other_way));
}
