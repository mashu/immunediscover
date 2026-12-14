//! Faults that were found in `preprocess`, `table` and `fasta` and are
//! held shut here: every test fails on the program as it was before the
//! fault was corrected.

mod common;

use std::collections::BTreeSet;
use std::path::Path;

use common::{column, failed, printed, run, table, Plate};

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// Run `immunediscover <arguments>` without a log and without charts.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    printed(&run(dir, &all))
}

/// Run a command that has to fail, without a log and without charts.
fn refused(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    failed(dir, &all)
}

fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name))
        .unwrap_or_else(|e| panic!("{}: {e}", dir.join(name).display()))
}

/// The names of the files of a folder.
fn files(dir: &Path) -> BTreeSet<String> {
    std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect()
}

/// A folder with the made-up plate of `tests/common`.
fn plate() -> (tempfile::TempDir, Plate) {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    (dir, plate)
}

const SHEET: &str = "forward_index\treverse_index\tcase\n";
const INSERT: &str = "GATTACAGATTACAGATTACAGATTACA";

/// A FASTQ of the reads `(name, sequence)`.
fn fastq(reads: &[(&str, String)]) -> String {
    reads
        .iter()
        .map(|(name, sequence)| format!("@{name}\n{sequence}\n+\n{}\n", "I".repeat(sequence.len())))
        .collect()
}

/// Two reads, of the wells with the indices AACCGGTT/TTGGCCAA and
/// CCCCAAAA/GGGGTTTT.
fn two_reads(dir: &Path) {
    std::fs::write(
        dir.join("tiny.fastq"),
        fastq(&[
            ("r1", format!("AACCGGTT{INSERT}TTGGCCAA")),
            ("r3", format!("CCCCAAAA{INSERT}GGGGTTTT")),
        ]),
    )
    .unwrap();
}

/// `well` and `case` of every read of a demultiplexed table, as
/// `well:case`.
fn wells_of(dir: &Path, name: &str) -> Vec<String> {
    let reads = table(dir.join(name));
    column(&reads, "well")
        .into_iter()
        .zip(column(&reads, "case"))
        .map(|(well, case)| format!("{well}:{case}"))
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
        assert!(said.contains("Loaded 3 indices"), "{said}");
        assert!(
            said.contains("1 row(s) of the index sheet lack an index"),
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
                format!("TTGGATCCGA{spacer}CCCCCCCC{INSERT}TTGGCCAA"),
            ),
            ("x3_no_array", format!("CCCCCCCC{INSERT}TTGGCCAA")),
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
            "--forward-array-index: 'GGATCCGA|TTGGATCC' is no array index, because '|' is no base"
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
            ("c", format!("CCCCCCCA{INSERT}TTGGCCAA")),
            ("g", format!("CCCCGCCT{INSERT}TTGGCCAA")),
            ("t", format!("CCCCTCCA{INSERT}TTGGCCAA")),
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

/// The pattern of `--case-pattern` is looked for anywhere in the name of
/// a donor, as the help says. (It was held to the start of the name:
/// `1$` kept no donor at all, and the table of outcomes still counted
/// every read as given to a donor.)
#[test]
fn the_case_pattern_is_looked_for_anywhere_in_the_name() {
    let (dir, _) = plate();
    let at = dir.path();
    let said = quiet(
        at,
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "ones.tsv",
            "--case-pattern",
            "1$",
            "--split",
        ],
    );
    let reads = table(at.join("ones.tsv.gz"));
    let donors: BTreeSet<String> = column(&reads, "case").into_iter().collect();
    assert_eq!(
        donors,
        BTreeSet::from(["D01".to_string(), "D11".to_string()])
    );
    assert!(
        said.contains("--case-pattern '1$': 2 of the 12 donors of the index sheet are kept"),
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
    let wells = table(at.join("ones.tsv.log"));
    assert_eq!(column(&wells, "case"), ["D01", "D11"]);
    assert_eq!(
        files(&at.join("plate.fastq_split")),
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
            "--case-pattern",
            "^1",
        ],
    );
    assert!(
        said.contains(
            "--case-pattern: the pattern '^1' is found in the name of none of the 12 donors"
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
    let (dir, _) = plate();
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
    let (dir, _) = plate();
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
    // Two files with the same reads under two names are two files.
    quiet(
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
    assert_eq!(table(at.join("both.tsv.gz")).nrows(), 2 * 3840);
}

/// A run that fails leaves nothing under the name of its result: no
/// table, no index of its blocks, no record of the run.
#[test]
fn a_run_that_fails_leaves_nothing_under_the_name_of_its_result() {
    let (dir, _) = plate();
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

/// A table of reads that was cut off between two of its blocks is still
/// gzip, and is refused: it lacks the block that ends every such file.
#[test]
fn a_table_cut_off_between_two_blocks_is_refused() {
    let (dir, _) = common::demultiplexed();
    let at = dir.path();
    // Where the blocks start, from the index beside the table.
    let index = std::fs::read(at.join("demux.tsv.gz.gzi")).unwrap();
    let number = |from: usize| u64::from_le_bytes(index[from..from + 8].try_into().unwrap());
    let blocks = number(0) as usize;
    assert!(blocks >= 3, "the table has {blocks} blocks");
    let start_of_third = number(8 + 16) as usize;
    let whole = std::fs::read(at.join("demux.tsv.gz")).unwrap();
    std::fs::write(at.join("cut.tsv.gz"), &whole[..start_of_third]).unwrap();
    let said = refused(
        at,
        &[
            "search",
            "exact",
            "cut.tsv.gz",
            "db.fasta",
            "cut-exact.tsv",
            "-g",
            "V",
        ],
    );
    assert!(
        said.contains("cut.tsv.gz") && said.contains("the file is not complete blocked gzip"),
        "{said}"
    );
    assert!(!at.join("cut-exact.tsv.gz").exists());
}
