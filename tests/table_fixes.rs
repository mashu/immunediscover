//! Faults that were found in `preprocess`, `table` and `fasta` and are
//! held shut here. Every test fails on the program as it was before the
//! fault was corrected, with two exceptions: a run that fails leaves
//! nothing under the name of its result, and a table cut off between two
//! blocks is refused. Those two faults were corrected one commit earlier
//! and are held shut here as well.

mod common;

use std::collections::BTreeSet;
use std::path::Path;

use common::{column, failed, printed, run, table, Generator, Plate};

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
    let wells = table(at.join("ones.tsv.wells.tsv"));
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

// ---------------------------------------------------------------------
// table and fasta
// ---------------------------------------------------------------------

fn write(dir: &Path, name: &str, content: &str) {
    std::fs::write(dir.join(name), content).unwrap_or_else(|e| panic!("{name}: {e}"));
}

fn write_gz(dir: &Path, name: &str, content: &str) {
    use std::io::Write as _;
    let file = std::fs::File::create(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
    let mut out = flate2::write::GzEncoder::new(file, flate2::Compression::default());
    out.write_all(content.as_bytes()).unwrap();
    out.finish().unwrap();
}

/// The lines of a table, gzipped or not, as they stand in the file.
fn lines(dir: &Path, name: &str) -> Vec<String> {
    use std::io::Read as _;
    let bytes = std::fs::read(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
    let mut content = String::new();
    if bytes.starts_with(&[0x1f, 0x8b]) {
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut content)
            .unwrap();
    } else {
        content = String::from_utf8(bytes).unwrap();
    }
    content.lines().map(str::to_string).collect()
}

/// The cells of one column of a table, as they stand in the file.
fn cells(dir: &Path, name: &str, column: &str) -> Vec<String> {
    let lines = lines(dir, name);
    let at = lines[0]
        .split('\t')
        .position(|name| name == column)
        .unwrap_or_else(|| panic!("{name} has no column {column}: {}", lines[0]));
    lines[1..]
        .iter()
        .map(|line| line.split('\t').nth(at).unwrap_or("").to_string())
        .collect()
}

/// The records of a FASTA file: the line of the name without `>`, and
/// the sequence.
fn records(dir: &Path, name: &str) -> Vec<(String, String)> {
    let mut records: Vec<(String, String)> = Vec::new();
    for line in text(dir, name).lines() {
        match line.strip_prefix('>') {
            Some(header) => records.push((header.to_string(), String::new())),
            None => records.last_mut().expect("a name first").1.push_str(line),
        }
    }
    records
}

/// The first word of every name of a FASTA file.
fn names(dir: &Path, name: &str) -> Vec<String> {
    records(dir, name)
        .into_iter()
        .map(|(header, _)| header.split_whitespace().next().unwrap_or("").to_string())
        .collect()
}

const PLATE_1: &str = "case\tallele_name\tcount\n1\tA*01\t5\n2\tA*01\t7\n";
const PLATE_2: &str = "case\tallele_name\tcount\nP2-01\tB*01\t1\n010\tB*02\t3\n";

/// `table collect` never reads its own earlier result. Run twice with a
/// pattern that also names the result, it gives the same table twice.
/// (The second run read the result of the first: every row stood in the
/// table twice.)
#[test]
fn collecting_twice_gives_the_same_table() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_gz(at, "p1.tsv.gz", PLATE_1);
    write_gz(at, "p2.tsv.gz", PLATE_2);
    let collect: [&str; 4] = ["table", "collect", "*.tsv.gz", "all.tsv"];
    let said = quiet(at, &collect);
    assert!(said.contains("Collected 4 rows"), "{said}");
    let first = lines(at, "all.tsv.gz");
    assert_eq!(first.len(), 5);
    assert_eq!(
        cells(at, "all.tsv.gz", "file"),
        ["p1.tsv.gz", "p1.tsv.gz", "p2.tsv.gz", "p2.tsv.gz"]
    );

    // The same command again: nothing has changed, nothing is computed.
    let said = quiet(at, &collect);
    assert!(said.contains("all.tsv.gz is already there"), "{said}");
    assert_eq!(lines(at, "all.tsv.gz"), first);

    // Computed anew, the earlier result is left out and said to be.
    let again: Vec<&str> = collect.iter().copied().chain(["--again"]).collect();
    let said = quiet(at, &again);
    assert!(
        said.contains("Left out all.tsv.gz: this is the result of an earlier run"),
        "{said}"
    );
    assert!(said.contains("Collected 4 rows"), "{said}");
    assert_eq!(lines(at, "all.tsv.gz"), first);

    // A third table: the result is computed anew without being asked.
    write_gz(at, "p3.tsv.gz", "case\tallele_name\tcount\n7\tC*01\t2\n");
    let said = quiet(at, &collect);
    assert!(said.contains("Collected 5 rows"), "{said}");

    // What a run leaves beside its result is no table: the record of the
    // run, and a file that is still being written.
    write(at, "other.tsv.gz.part", "half a table");
    let said = quiet(at, &["table", "collect", "*.tsv*", "all.tsv"]);
    assert!(said.contains("Left out all.tsv.run.tsv"), "{said}");
    assert!(said.contains("Left out other.tsv.gz.part"), "{said}");
    assert!(said.contains("Collected 5 rows"), "{said}");
}

/// A pattern that names the result is no licence to write over a table:
/// a file that `table collect` did not write is not written over, and a
/// table that was collected before is not collected a second time.
#[test]
fn collect_writes_over_no_table_and_collects_none_twice() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_gz(at, "p1.tsv.gz", PLATE_1);
    write_gz(at, "p2.tsv.gz", PLATE_2);
    let before = std::fs::read(at.join("p1.tsv.gz")).unwrap();
    let said = refused(at, &["table", "collect", "*.tsv.gz", "p1.tsv"]);
    assert!(
        said.contains("p1.tsv.gz (output): the pattern '*.tsv.gz' also names this file")
            && said.contains("not a table written by `table collect`"),
        "{said}"
    );
    assert_eq!(std::fs::read(at.join("p1.tsv.gz")).unwrap(), before);

    // A collected table among the tables of another folder.
    quiet(at, &["table", "collect", "*.tsv.gz", "all.tsv"]);
    std::fs::create_dir(at.join("more")).unwrap();
    std::fs::copy(at.join("all.tsv.gz"), at.join("more/all.tsv.gz")).unwrap();
    std::fs::copy(at.join("p1.tsv.gz"), at.join("more/p1.tsv.gz")).unwrap();
    let said = refused(at, &["table", "collect", "more/*.tsv.gz", "twice.tsv"]);
    assert!(
        said.contains("more/all.tsv.gz: the table already has a column 'file'"),
        "{said}"
    );
    assert!(!at.join("twice.tsv.gz").exists());
}

/// The table of the tests below: cells that look like numbers and are
/// names, as donors, batches and plates are.
const CELLS: &str = "case\tbatch\tvalue\tnote\n\
10\t1.50\t1e400\tb\n\
2\t1.5\t007\ta\n\
1\t12.10\t+3.5\t\n\
2\t1.50\t7\ta\n";

/// No table command writes over a table it reads. The file that would be
/// written counts: `t.tsv` names the result `t.tsv.gz`. (The name as it
/// was typed was compared, so `table sort t.tsv.gz t.tsv` wrote over the
/// table it read.)
#[test]
fn no_table_command_writes_over_the_table_it_reads() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_gz(at, "t.tsv.gz", CELLS);
    write(at, "other.tsv", CELLS);
    let before = std::fs::read(at.join("t.tsv.gz")).unwrap();
    let commands: [&[&str]; 10] = [
        &["select", "t.tsv.gz", "t.tsv", "-c", "case"],
        &["sort", "t.tsv.gz", "t.tsv", "-c", "case"],
        &["unique", "t.tsv.gz", "t.tsv", "-c", "case"],
        &[
            "filter",
            "t.tsv.gz",
            "t.tsv",
            "-c",
            "case",
            "--pattern",
            ".",
        ],
        &["count", "t.tsv.gz", "t.tsv", "-g", "case"],
        &[
            "transform",
            "t.tsv.gz",
            "t.tsv",
            "-c",
            "note",
            "-p",
            "a",
            "-r",
            "b",
        ],
        &["left-join", "t.tsv.gz", "other.tsv", "t.tsv", "-k", "case"],
        &["outer-join", "other.tsv", "t.tsv.gz", "t.tsv", "-k", "case"],
        &["exclude", "t.tsv.gz", "t.tsv", "--donors", "1"],
        &[
            "exclude",
            "t.tsv.gz",
            "kept.tsv",
            "--excluded",
            "t.tsv",
            "--donors",
            "1",
        ],
    ];
    for command in commands {
        let arguments: Vec<&str> = ["table"]
            .into_iter()
            .chain(command.iter().copied())
            .collect();
        let said = refused(at, &arguments);
        assert!(
            said.contains("t.tsv.gz (output): this is also an input file"),
            "{arguments:?}: {said}"
        );
        assert_eq!(
            std::fs::read(at.join("t.tsv.gz")).unwrap(),
            before,
            "{arguments:?} changed the table it read"
        );
    }
    // The two tables of `table exclude` are two files.
    let said = refused(
        at,
        &[
            "table",
            "exclude",
            "other.tsv",
            "kept.tsv",
            "--excluded",
            "kept.tsv.gz",
            "--donors",
            "1",
        ],
    );
    assert!(
        said.contains(
            "kept.tsv.gz (--excluded): this is also the file the rows that stay are written to"
        ),
        "{said}"
    );
    assert!(!at.join("kept.tsv.gz").exists());
}

/// `table sort` and `table filter` read a cell as the same number: `07`
/// is seven and `+3` three for both. (A column that held such a cell
/// was put in the order of its text by `table sort`, `07` before `1`
/// and `10` before `2`, while `table filter` compared the same cells as
/// numbers.)
#[test]
fn sort_orders_the_numbers_that_filter_compares() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "t.tsv",
        "id\tn\na\t2\nb\t10\nc\t07\nd\t1\ne\t+3\nf\t-5\ng\t\nh\t2.5\n",
    );
    quiet(at, &["table", "sort", "t.tsv", "up.tsv", "-c", "n"]);
    assert_eq!(
        cells(at, "up.tsv.gz", "n"),
        ["-5", "1", "2", "2.5", "+3", "07", "10", ""]
    );
    quiet(at, &["table", "sort", "t.tsv", "down.tsv", "-c", "n", "-d"]);
    assert_eq!(
        cells(at, "down.tsv.gz", "n"),
        ["", "10", "07", "+3", "2.5", "2", "1", "-5"]
    );
    // The rows the comparison keeps are those the order puts last.
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "big.tsv",
            "-c",
            "n",
            "--operator",
            ">",
            "--threshold",
            "2.5",
        ],
    );
    assert_eq!(cells(at, "big.tsv.gz", "n"), ["10", "07", "+3"]);

    // One cell that is no number makes the column text for both.
    write(at, "u.tsv", "n\n2\n10\nx7\n1\n");
    quiet(at, &["table", "sort", "u.tsv", "text.tsv", "-c", "n"]);
    assert_eq!(cells(at, "text.tsv.gz", "n"), ["1", "10", "2", "x7"]);
    let said = refused(
        at,
        &[
            "table",
            "filter",
            "u.tsv",
            "no.tsv",
            "-c",
            "n",
            "--operator",
            ">",
            "--threshold",
            "1",
        ],
    );
    assert!(said.contains("holds text"), "{said}");

    // Whole numbers that a float cannot tell apart are still in order.
    write(at, "w.tsv", "n\n9007199254740993\n9007199254740992\n");
    quiet(at, &["table", "sort", "w.tsv", "whole.tsv", "-c", "n"]);
    assert_eq!(
        cells(at, "whole.tsv.gz", "n"),
        ["9007199254740992", "9007199254740993"]
    );
}

/// A table command writes every cell as it stands in the table it read:
/// `1.50` is no number to be written as `1.5`, and `1e400` is not `Inf`.
/// (Columns that looked like numbers were read as numbers and written
/// anew, by every command that only passes them on.)
#[test]
fn a_table_command_writes_every_cell_as_it_reads_it() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "t.tsv", CELLS);
    write(
        at,
        "plates.tsv",
        "batch\tplate\n1.50\t7.0\n1.5\tP2\n12.1\tP3\n",
    );
    let batch = ["1.50", "1.5", "12.10", "1.50"];
    let value = ["1e400", "007", "+3.5", "7"];

    quiet(
        at,
        &[
            "table",
            "select",
            "t.tsv",
            "selected.tsv",
            "-c",
            "batch,value",
        ],
    );
    assert_eq!(cells(at, "selected.tsv.gz", "batch"), batch);
    assert_eq!(cells(at, "selected.tsv.gz", "value"), value);

    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "filtered.tsv",
            "-c",
            "note",
            "--pattern",
            "^[ab]?$",
        ],
    );
    assert_eq!(cells(at, "filtered.tsv.gz", "batch"), batch);
    assert_eq!(cells(at, "filtered.tsv.gz", "value"), value);

    quiet(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "rewritten.tsv",
            "-c",
            "note",
            "-p",
            "a",
            "-r",
            "c",
        ],
    );
    assert_eq!(cells(at, "rewritten.tsv.gz", "batch"), batch);
    assert_eq!(cells(at, "rewritten.tsv.gz", "value"), value);
    assert_eq!(cells(at, "rewritten.tsv.gz", "note"), ["b", "c", "", "c"]);

    // The order of numbers is that of numbers, the cells stay text.
    quiet(at, &["table", "sort", "t.tsv", "sorted.tsv", "-c", "case"]);
    assert_eq!(cells(at, "sorted.tsv.gz", "case"), ["1", "2", "2", "10"]);
    assert_eq!(
        cells(at, "sorted.tsv.gz", "batch"),
        ["12.10", "1.5", "1.50", "1.50"]
    );
    assert_eq!(
        cells(at, "sorted.tsv.gz", "value"),
        ["+3.5", "007", "7", "1e400"]
    );
    quiet(
        at,
        &["table", "sort", "t.tsv", "down.tsv", "-c", "case", "-d"],
    );
    assert_eq!(cells(at, "down.tsv.gz", "case"), ["10", "2", "2", "1"]);

    // Two cells are the same when their text is the same.
    quiet(
        at,
        &["table", "unique", "t.tsv", "unique.tsv", "-c", "batch"],
    );
    assert_eq!(
        cells(at, "unique.tsv.gz", "batch"),
        ["1.50", "1.5", "12.10"]
    );
    quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "counted.tsv",
            "-g",
            "batch",
            "--keep-columns",
            "value",
            "--count-column",
            "rows",
        ],
    );
    assert_eq!(
        cells(at, "counted.tsv.gz", "batch"),
        ["1.50", "1.5", "12.10"]
    );
    assert_eq!(cells(at, "counted.tsv.gz", "rows"), ["2", "1", "1"]);
    assert_eq!(
        cells(at, "counted.tsv.gz", "value"),
        ["1e400", "007", "+3.5"]
    );

    // Joined by the text of the keys; the cells of both tables stay.
    let said = quiet(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "plates.tsv",
            "joined.tsv",
            "-k",
            "batch",
        ],
    );
    assert_eq!(cells(at, "joined.tsv.gz", "batch"), batch);
    assert_eq!(cells(at, "joined.tsv.gz", "value"), value);
    assert_eq!(
        cells(at, "joined.tsv.gz", "plate"),
        ["7.0", "P2", "", "7.0"]
    );
    assert!(
        said.contains("1 of 4 rows of the left table have no row with the same keys in the right table; 1 of 3 rows of the right table have none in the left table and are left out"),
        "{said}"
    );
    quiet(
        at,
        &[
            "table",
            "outer-join",
            "t.tsv",
            "plates.tsv",
            "outer.tsv",
            "-k",
            "batch",
        ],
    );
    assert_eq!(
        cells(at, "outer.tsv.gz", "batch"),
        ["1.50", "1.5", "12.10", "1.50", "12.1"]
    );
    assert_eq!(
        cells(at, "outer.tsv.gz", "plate"),
        ["7.0", "P2", "", "7.0", "P3"]
    );
}

/// Donors that look like numbers stay what they are when the tables of
/// two plates are put together, and are found again by a join. A column
/// that holds numbers in one table and names in the other loses nothing.
/// (The donors of two plates came out as `1`, `2`, `P2-01` and `010`
/// only by luck of their spelling; a plate `7.50` beside a plate `P2`
/// came out as `7.5`.)
#[test]
fn donors_and_plates_keep_their_names_through_collect_and_join() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "plate1.tsv",
        "case\tplate\tcount\n1\t7.50\t5\n2\t7.50\t7\n",
    );
    write(
        at,
        "plate2.tsv",
        "case\tplate\tcount\nP2-01\tP2\t1\n010\tP2\t3\n",
    );
    quiet(at, &["table", "collect", "plate?.tsv", "both.tsv"]);
    assert_eq!(cells(at, "both.tsv.gz", "case"), ["1", "2", "P2-01", "010"]);
    assert_eq!(
        cells(at, "both.tsv.gz", "plate"),
        ["7.50", "7.50", "P2", "P2"]
    );

    write(
        at,
        "donors.tsv",
        "case\tage\n010\t40\n1\t31\n2\t32\nP2-01\t33\n",
    );
    let said = quiet(
        at,
        &[
            "table",
            "left-join",
            "both.tsv.gz",
            "donors.tsv",
            "joined.tsv",
            "-k",
            "case",
        ],
    );
    assert_eq!(cells(at, "joined.tsv.gz", "age"), ["31", "32", "33", "40"]);
    assert!(
        said.contains("0 of 4 rows of the left table have no row"),
        "{said}"
    );

    // Donors written in another way find no partner, and the command
    // says so instead of leaving empty cells without a word.
    write(at, "others.tsv", "case\tage\n10\t40\n01\t31\n");
    let said = quiet(
        at,
        &[
            "table",
            "left-join",
            "both.tsv.gz",
            "others.tsv",
            "alone.tsv",
            "-k",
            "case",
        ],
    );
    assert_eq!(cells(at, "alone.tsv.gz", "age"), ["", "", "", ""]);
    assert!(
        said.contains("4 of 4 rows of the left table have no row"),
        "{said}"
    );
    assert!(
        said.contains(
            "warning: No row of the left table has a row with the same keys in the right table"
        ),
        "{said}"
    );
}

/// A pattern sees a cell as it stands in the table, and an empty cell is
/// the empty text. A comparison reads numbers, and stops at a cell that
/// is none. (A pattern saw `1.5` where the table has `1.50`, and no
/// pattern found an empty cell.)
#[test]
fn a_filter_looks_at_the_cell_as_it_stands() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "t.tsv", CELLS);
    let filter = |name: &str, column: &str, condition: &[&str]| -> Vec<String> {
        let output = format!("{name}.tsv");
        let mut arguments = vec!["table", "filter", "t.tsv", output.as_str(), "-c", column];
        arguments.extend(condition);
        quiet(at, &arguments);
        cells(at, &format!("{name}.tsv.gz"), "case")
    };
    assert_eq!(
        filter("exact", "batch", &["--pattern", r"^1\.50$"]),
        ["10", "2"]
    );
    assert_eq!(filter("empty", "note", &["--pattern", "^$"]), ["1"]);
    assert_eq!(
        filter("filled", "note", &["--pattern", "."]),
        ["10", "2", "2"]
    );
    // Numbers: 1.50 and 1.5 are both below 2, and donors can be compared.
    assert_eq!(
        filter("small", "batch", &["--operator", "<", "--threshold", "2"]),
        ["10", "2", "2"]
    );
    assert_eq!(
        filter("donors", "case", &["--operator", ">=", "--threshold", "2"]),
        ["10", "2", "2"]
    );
    let said = refused(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "no.tsv",
            "-c",
            "note",
            "--operator",
            ">",
            "--threshold",
            "1",
        ],
    );
    assert!(
        said.contains(
            "the column 'note' holds text (t.tsv: line 2 holds \"b\", which is no number)"
        ),
        "{said}"
    );
}

/// The number of rows of a group never takes the place of a column of
/// the table, and a new column never the name of one. (`table count`
/// wrote the number of rows under `count` where the reads had been, and
/// `table transform --new-column` wrote over a column of that name.)
#[test]
fn a_new_column_takes_the_place_of_no_other() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "t.tsv",
        "case\tallele_name\tcount\nD1\tA*01\t5\nD2\tA*01\t7\nD2\tB*01\t1\n",
    );
    let said = refused(
        at,
        &["table", "count", "t.tsv", "groups.tsv", "-g", "allele_name"],
    );
    assert!(
        said.contains("the table already has a column 'count'") && said.contains("--count-column"),
        "{said}"
    );
    assert!(!at.join("groups.tsv.gz").exists());
    // Without the column of the table, the default name is free.
    quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "groups.tsv",
            "-g",
            "allele_name",
            "--keep-columns",
            "case",
        ],
    );
    assert_eq!(
        lines(at, "groups.tsv.gz"),
        ["allele_name\tcount\tcase", "A*01\t2\tD1", "B*01\t1\tD2"]
    );
    quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "donors.tsv",
            "-g",
            "allele_name",
            "--count-column",
            "donors",
        ],
    );
    assert_eq!(
        lines(at, "donors.tsv.gz"),
        [
            "allele_name\tdonors\tcase\tcount",
            "A*01\t2\tD1\t5",
            "B*01\t1\tD2\t1"
        ]
    );

    let said = refused(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "genes.tsv",
            "-c",
            "allele_name",
            "-p",
            r"^(\w+)\*",
            "-r",
            r"\1*",
            "--new-column",
            "count",
        ],
    );
    assert!(
        said.contains("--new-column: the table already has a column 'count'"),
        "{said}"
    );
    assert!(!at.join("genes.tsv.gz").exists());
}

/// The replacement of `table transform` is read once: the text of a
/// bracketed part is put in as it is, also when it looks like `\1`.
/// (Part after part was replaced in the whole text, so a `\1` inside the
/// text of the second part was replaced as well.)
#[test]
fn the_text_of_a_bracketed_part_is_no_reference() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "t.tsv", "id\tnote\n1\tA B\\1C\n2\tplain\n3\t\n");
    quiet(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "out.tsv",
            "-c",
            "note",
            "-p",
            r"(\w+) (.+)",
            "-r",
            r"\2-\1",
            "--new-column",
            "parts",
        ],
    );
    assert_eq!(cells(at, "out.tsv.gz", "note"), [r"B\1C-A", "plain", ""]);
    assert_eq!(cells(at, "out.tsv.gz", "parts"), [r"AB\1C", "", ""]);
    // An empty cell is the empty text, which a pattern can find.
    quiet(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "filled.tsv",
            "-c",
            "note",
            "-p",
            "^$",
            "-r",
            "none",
        ],
    );
    assert_eq!(
        cells(at, "filled.tsv.gz", "note"),
        [r"A B\1C", "plain", "none"]
    );
}

const DATABASE: &str = ">IGHV1-18*01_S0050 a known allele\nCAGGTTCAGCTGGTG\n\
>IGHV3-15*01\nGAGGTGCAGCTGGTGA\n\
>IGHV1-2*02\nCAGGTGCAGCTGGTG\n";

/// What `discover alleles` may report: two alleles of the database (one
/// of them with `_S` in its name), a new sequence in two donors, a new
/// sequence that lacks the last base of a known allele and has its name,
/// a new sequence in one donor, a new sequence under two names in two
/// donors, a row without a sequence and one with an `N`.
const FOUND: [&str; 12] = [
    "D1\tIGHV1-18*01_S0050\tCAGGTTCAGCTGGTG\t0\t12.1",
    "D2\tIGHV1-18*01_S0050\tcaggttcagctggtg\t0\t12.10",
    "D1\tIGHV1-2*02_S1111\tCAGGTGCAGCTGGTC\t1\t12.1",
    "D2\tIGHV1-2*02_S1111\tCAGGTGCAGCTGGTC\t1\t12.10",
    "D1\tIGHV3-15*01\tGAGGTGCAGCTGGTG\t1\t12.1",
    "D3\tIGHV3-15*01\tGAGGTGCAGCTGGTG\t1\t12.10",
    "D1\tIGHV3-15*01\tGAGGTGCAGCTGGTGA\t0\t12.1",
    "D3\tIGHV4-4*01_S2222\tCAGGTGCAGCTGCAG\t2\t12.1",
    "D1\tIGHV5-51*01_S3333\tGAGGTGCAGCTGGTC\t1\t12.1",
    "D2\tIGHV5-51*03_S3333\tGAGGTGCAGCTGGTC\t1\t12.10",
    "D1\tIGHV6-1*01\t\t0\t12.1",
    "D2\tIGHV7-4*01_S4444\tCAGGTNCAGCTGGTG\t1\t12.1",
];

fn found(rows: impl Iterator<Item = &'static str>) -> String {
    let mut table = String::from("case\tallele_name\tsequence\tdb_distance\tdonor\n");
    for row in rows {
        table.push_str(row);
        table.push('\n');
    }
    table
}

/// The FASTA file of a table can be used as a database: every sequence
/// stands in it once, every name stands for one sequence, and nothing
/// but bases is a sequence. (One name was written for two sequences, a
/// sequence under each of its names, and rows without a sequence or with
/// an `N` were written as records.)
#[test]
fn the_fasta_file_of_a_table_has_one_name_for_one_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "found.tsv", &found(FOUND.iter().copied()));
    let said = quiet(at, &["table", "to-fasta", "found.tsv", "all.fasta"]);
    let written = records(at, "all.fasta");
    let sequences: BTreeSet<&str> = written
        .iter()
        .map(|(_, sequence)| sequence.as_str())
        .collect();
    let distinct: BTreeSet<String> = names(at, "all.fasta").into_iter().collect();
    assert_eq!(written.len(), 6, "{written:?}");
    assert_eq!(
        sequences.len(),
        6,
        "a sequence is written twice: {written:?}"
    );
    assert_eq!(distinct.len(), 6, "a name is written twice: {written:?}");
    assert!(
        written.iter().all(|(_, sequence)| !sequence.is_empty()
            && sequence.bytes().all(|base| b"ACGT".contains(&base))),
        "{written:?}"
    );
    assert!(
        said.contains("2 rows are not written: 1 without a sequence, 1 with a sequence that holds letters other than A, C, G and T"),
        "{said}"
    );
    // The name of two sequences is written for neither; the sequence of
    // two names is written under the first of them.
    assert!(!distinct.contains("IGHV3-15*01"), "{distinct:?}");
    assert_eq!(
        distinct
            .iter()
            .filter(|name| name.starts_with("IGHV3-15*01_S"))
            .count(),
        2
    );
    assert!(distinct.contains("IGHV5-51*01_S3333") && !distinct.contains("IGHV5-51*03_S3333"));
    assert!(
        said.contains("IGHV5-51*01_S3333 (also named IGHV5-51*03_S3333)"),
        "{said}"
    );
    assert!(
        said.contains("warning: 2 sequences had a name that stands for another sequence"),
        "{said}"
    );

    // The order of the rows decides nothing.
    write(at, "turned.tsv", &found(FOUND.iter().rev().copied()));
    quiet(at, &["table", "to-fasta", "turned.tsv", "turned.fasta"]);
    assert_eq!(text(at, "turned.fasta"), text(at, "all.fasta"));

    // The file is read as a database by the commands that need one.
    write(
        at,
        "reads.tsv",
        "well\tcase\tname\tgenomic_sequence\n1\tD1\tr1\tTTTTCAGGTGCAGCTGGTCTTTT\n",
    );
    quiet(
        at,
        &[
            "search",
            "exact",
            "reads.tsv",
            "all.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--min-count",
            "1",
            "--min-ratio",
            "0",
        ],
    );
}

/// The sequences that are not in the database are exported by comparing
/// sequences: a name says nothing about a sequence being new. Donors are
/// counted per sequence, whatever its name in a row. (The recipe of the
/// guide, `--name-pattern _S --min-cases 2`, wrote the known allele that
/// has `_S` in its name, left out the new sequence that has the name of
/// a known allele, and lost the sequence that two donors have under two
/// names.)
#[test]
fn the_sequences_that_are_not_in_the_database_are_exported() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "found.tsv", &found(FOUND.iter().copied()));
    write(at, "db.fasta", DATABASE);
    let said = quiet(
        at,
        &[
            "table",
            "to-fasta",
            "found.tsv",
            "new.fasta",
            "--not-in",
            "db.fasta",
            "--min-cases",
            "2",
        ],
    );
    let written = records(at, "new.fasta");
    let sequences: Vec<&str> = written
        .iter()
        .map(|(_, sequence)| sequence.as_str())
        .collect();
    assert_eq!(
        sequences,
        ["CAGGTGCAGCTGGTC", "GAGGTGCAGCTGGTG", "GAGGTGCAGCTGGTC"],
        "{said}"
    );
    let new = names(at, "new.fasta");
    assert_eq!(new[0], "IGHV1-2*02_S1111");
    // The name of a known allele is left to that allele.
    assert!(new[1].starts_with("IGHV3-15*01_S"), "{new:?}");
    assert_eq!(new[2], "IGHV5-51*01_S3333");
    assert!(
        said.contains(
            "2 of 6 sequences are in db.fasta and are not written (--not-in); 4 are not in it"
        ),
        "{said}"
    );
    assert!(said.contains("IGHV3-15*01 as IGHV3-15*01_S"), "{said}");

    // Added to the database, the file gives a database.
    quiet(
        at,
        &["fasta", "merge", "db.fasta", "new.fasta", "plus.fasta"],
    );
    assert_eq!(records(at, "plus.fasta").len(), 6);
    let all: BTreeSet<String> = names(at, "plus.fasta").into_iter().collect();
    assert_eq!(all.len(), 6);

    // Without the database, the donors of a sequence are still counted
    // over all its names.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "found.tsv",
            "two.fasta",
            "--min-cases",
            "2",
        ],
    );
    assert!(names(at, "two.fasta").contains(&"IGHV5-51*01_S3333".to_string()));
}

/// The column that names the donors is text, whichever column it is:
/// the donors `12.1` and `12.10` are two donors. (Read as numbers they
/// were one donor, and no sequence was found in two.)
#[test]
fn donors_are_counted_as_the_text_of_their_column() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "found.tsv",
        "donor\tallele_name\tsequence\n\
         12.1\tA*01_S0001\tACGTAC\n\
         12.10\tA*01_S0001\tACGTAC\n\
         12.1\tB*01_S0002\tGGGTTT\n\
         12.1\tB*01_S0002\tGGGTTT\n",
    );
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "found.tsv",
            "two.fasta",
            "--min-cases",
            "2",
            "--case-column",
            "donor",
        ],
    );
    assert_eq!(text(at, "two.fasta"), ">A*01_S0001\nACGTAC\n");
    // The column is read only where donors are counted. Named without
    // --min-cases it is the same run as without it: every sequence has
    // a donor, so both are written.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "found.tsv",
            "x.fasta",
            "--case-column",
            "donor",
        ],
    );
    assert_eq!(
        text(at, "x.fasta"),
        ">A*01_S0001\nACGTAC\n>B*01_S0002\nGGGTTT\n"
    );
}

/// `fasta merge` writes a file that can be used as a database. A name is
/// the first word of its line, and a name that stands for different
/// sequences stops the command, or is settled as asked. Small and
/// capital letters are the same sequence. (Two records `IGHV1-2*02` with
/// different sequences were written without a word.)
#[test]
fn a_merged_fasta_file_has_one_sequence_for_every_name() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "a.fasta", ">IGHV1-2*02 first\nACGT\n>B*01\nGGGG\n");
    write(at, "b.fasta", ">IGHV1-2*02 second\nACGA\n>b_small\ngggg\n");
    let said = refused(at, &["fasta", "merge", "a.fasta", "b.fasta", "out.fasta"]);
    assert!(
        said.contains("1 name stands for different sequences"),
        "{said}"
    );
    assert!(
        said.contains("  - IGHV1-2*02: in a.fasta and b.fasta"),
        "{said}"
    );
    assert!(
        said.contains("--prefer-last") && said.contains("--add-source-prefix"),
        "{said}"
    );
    assert!(!at.join("out.fasta").exists());

    let said = quiet(
        at,
        &[
            "fasta",
            "merge",
            "a.fasta",
            "b.fasta",
            "last.fasta",
            "--prefer-last",
        ],
    );
    assert_eq!(
        text(at, "last.fasta"),
        ">IGHV1-2*02 second\nACGA\n>b_small\nGGGG\n"
    );
    assert!(
        said.contains("The name IGHV1-2*02 stands for different sequences: the one of b.fasta is kept, the one of a.fasta is left out"),
        "{said}"
    );
    assert!(
        said.contains("1 record repeats the sequence of an earlier record"),
        "{said}"
    );

    quiet(
        at,
        &[
            "fasta",
            "merge",
            "a.fasta",
            "b.fasta",
            "both.fasta",
            "--add-source-prefix",
        ],
    );
    assert_eq!(
        text(at, "both.fasta"),
        ">a_B*01\nGGGG\n>a_IGHV1-2*02 first\nACGT\n>b_IGHV1-2*02 second\nACGA\n"
    );

    // The same record in two files is one record.
    write(at, "c.fasta", ">IGHV1-2*02 again\nacgt\n>C*01\nTTTT\n");
    quiet(at, &["fasta", "merge", "a.fasta", "c.fasta", "same.fasta"]);
    assert_eq!(
        text(at, "same.fasta"),
        ">B*01\nGGGG\n>C*01\nTTTT\n>IGHV1-2*02 first\nACGT\n"
    );
}

/// Two different sequences whose names after `name` are the same: their
/// four digits agree.
fn two_sequences_with_the_same_digits(name: &str) -> (String, String) {
    let mut seen: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    for number in 0..200_000u32 {
        let sequence: String = (0..12)
            .map(|at| ['A', 'C', 'G', 'T'][((number >> (2 * at)) & 3) as usize])
            .collect();
        let named = immunediscover::seq::unique_name(name, &sequence);
        if let Some(other) = seen.get(&named) {
            return (other.clone(), sequence);
        }
        seen.insert(named, sequence);
    }
    unreachable!("200 000 sequences share 10 000 names");
}

/// `fasta add-hash` names every record after its sequence: the name is
/// the first word of the line and keeps what follows it, an underscore
/// in the name of a gene is no start of a suffix, two sequences never
/// get one name, and a record that has its name keeps it. (What followed
/// the name was dropped, and two sequences of one name whose four digits
/// agree were given the same name.)
#[test]
fn every_record_is_named_after_its_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let (first, second) = two_sequences_with_the_same_digits("IGHV1-2*02");
    write(
        at,
        "plain.fasta",
        &format!(
            ">IGHV1-NL_1*01 some words\nACGT\n>IGHV3_OR16-9*01_S0042\nGATTACA\n>IGHV1-2*02\n{first}\n>IGHV1-2*02\n{second}\n"
        ),
    );
    let output = run(at, &["fasta", "add-hash", "plain.fasta", "--no-log"]);
    let named = String::from_utf8(output.stdout).unwrap();
    write(at, "named.fasta", &named);
    let written = records(at, "named.fasta");
    assert_eq!(written[0].0, "IGHV1-NL_1*01_S1086 some words");
    assert_eq!(written[1].0, "IGHV3_OR16-9*01_S5291");
    assert_eq!(written[2].1, first);
    assert_eq!(written[3].1, second);
    assert!(written[2].0.starts_with("IGHV1-2*02_S") && written[3].0.starts_with("IGHV1-2*02_S"));
    assert_ne!(written[2].0, written[3].0, "two sequences under one name");

    // Named again, every record keeps its name; and the names are the
    // same in whatever order the records stand.
    let again = run(at, &["fasta", "add-hash", "named.fasta", "--no-log"]);
    assert_eq!(String::from_utf8(again.stdout).unwrap(), named);
    write(
        at,
        "turned.fasta",
        &format!(">IGHV1-2*02\n{second}\n>IGHV1-2*02\n{first}\n"),
    );
    let turned = run(at, &["fasta", "add-hash", "turned.fasta", "--no-log"]);
    write(
        at,
        "turned.named.fasta",
        &String::from_utf8(turned.stdout).unwrap(),
    );
    let turned = records(at, "turned.named.fasta");
    assert_eq!(turned[0].0, written[3].0);
    assert_eq!(turned[1].0, written[2].0);

    // The file can be merged into a database: no name stands for two.
    quiet(at, &["fasta", "merge", "named.fasta", "db.fasta"]);
    assert_eq!(records(at, "db.fasta").len(), 4);
}

/// A sequence read from the other strand.
fn turned(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// The two reads of `length` bases from the ends of every fragment, as
/// `pairs_R1.fastq` and `pairs_R2.fastq`, all of quality 40.
fn write_pairs(dir: &Path, length: usize, fragments: &[(&str, &str)]) {
    let first: Vec<(&str, String)> = fragments
        .iter()
        .map(|(name, fragment)| (*name, fragment[..length].to_string()))
        .collect();
    let second: Vec<(&str, String)> = fragments
        .iter()
        .map(|(name, fragment)| (*name, turned(&fragment[fragment.len() - length..])))
        .collect();
    write(dir, "pairs_R1.fastq", &fastq(&first));
    write(dir, "pairs_R2.fastq", &fastq(&second));
}

/// Merge the pairs of `write_pairs` into `merged.fastq`; what was printed.
fn merge_pairs(dir: &Path, options: &[&str]) -> String {
    let mut arguments = vec![
        "preprocess",
        "merge-pairs",
        "pairs_R1.fastq",
        "pairs_R2.fastq",
        "merged.fastq",
    ];
    arguments.extend_from_slice(options);
    quiet(dir, &arguments)
}

/// The fragment holds the same 30 bases twice, each copy where one read
/// alone reaches; the reads share 18 other bases. The copies are the
/// longest stretch on which the reads agree, and the pair was laid
/// there and left out for its differences.
#[test]
fn a_pair_is_merged_where_its_reads_overlap_whatever_the_fragment_repeats() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(7);
    let fragment = bases.sequence(182);
    let fragment = format!(
        "{}{}{}",
        &fragment[..130],
        &fragment[20..50],
        &fragment[160..]
    );
    write_pairs(at, 100, &[("pair", &fragment)]);

    merge_pairs(at, &[]);
    assert_eq!(
        text(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t1.0\n"
    );
    let merged = text(at, "merged.fastq");
    let lines: Vec<&str> = merged.lines().collect();
    assert!(lines[0].ends_with(";overlap=18;differences=0;"), "{merged}");
    assert_eq!(lines[1], fragment);
}

/// Both reads end inside a run of the same two bases. They fit on each
/// other in several ways, two bases apart, and each way gives a merged
/// read of another length that both reads confirm. The pair was merged
/// at the longest, ten bases short of its fragment.
#[test]
fn a_pair_that_fits_in_more_than_one_way_is_left_out_and_counted() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(11);
    let repeat = format!(
        "{}{}{}",
        bases.sequence(70),
        "AC".repeat(20),
        bases.sequence(70)
    );
    let plain = bases.sequence(180);
    write_pairs(at, 100, &[("plain", &plain), ("repeat", &repeat)]);

    merge_pairs(at, &[]);
    assert_eq!(
        text(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t0.5\nmore than one overlap\t1\t0.5\n"
    );
    let merged = text(at, "merged.fastq");
    let lines: Vec<&str> = merged.lines().collect();
    assert_eq!(lines.len(), 4, "{merged}");
    assert_eq!(lines[1], plain);
    // No limit on the differences merges it either; the pair is in none
    // of the tables of the pairs that overlap.
    let would_merge: Vec<String> = text(at, "merged.fastq.identities.tsv")
        .lines()
        .skip(1)
        .map(|row| row.split('\t').nth(3).unwrap().to_string())
        .collect();
    // One row for every share from 1.00 down to 0.69, the lowest that
    // the shortest overlap of 16 bases accepts.
    assert_eq!(would_merge.len(), 32);
    assert!(
        would_merge.iter().all(|pairs| pairs == "1"),
        "{would_merge:?}"
    );
    assert_eq!(
        text(at, "merged.fastq.overlaps.tsv"),
        "overlap\tmerged\tnot_merged_for_differences\n20\t1\t0\n"
    );
}

/// The tables of the two reads count the pairs that overlap: the merged
/// ones and those left out for their differences. A pair left out by a
/// limit on the merged read was counted in one of them and not in the
/// others.
#[test]
fn the_table_of_the_two_reads_counts_the_pairs_the_other_tables_count() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(13);
    // Read twice from end to end, every base of the merged read is
    // surer than 40; with 50 bases that one read alone covers, it is not.
    let (whole, half) = (bases.sequence(100), bases.sequence(150));
    write_pairs(at, 100, &[("whole", &whole), ("half", &half)]);

    merge_pairs(at, &["--min-quality", "41"]);
    assert_eq!(
        text(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t0.5\nbase of low quality\t1\t0.5\n"
    );
    let two_reads = text(at, "merged.fastq.two-reads.tsv");
    let mut rows = two_reads.lines();
    let names: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let first: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let cell = |name: &str| first[names.iter().position(|n| *n == name).unwrap()];
    assert_eq!(
        (
            cell("read_position"),
            cell("forward_reads"),
            cell("reverse_reads")
        ),
        ("1", "1", "1")
    );
    assert_eq!(
        text(at, "merged.fastq.overlaps.tsv"),
        "overlap\tmerged\tnot_merged_for_differences\n100\t1\t0\n"
    );
}

/// Two tables written one after another, as `cat` writes them, have the
/// names of the columns twice. The second line of names is no row: it
/// is left out and the command says so. (It was a row like any other: a
/// read of a donor called `case`, and a column of numbers became a
/// column of names, sorted as text.)
#[test]
fn a_line_that_repeats_the_names_of_the_columns_is_left_out() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Two gzipped tables behind each other are one gzipped file.
    write_gz(at, "a.tsv.gz", "case\tcount\nD1\t10\nD2\t2\n");
    write_gz(at, "b.tsv.gz", "case\tcount\nD3\t30\nD4\t5\n");
    let mut both = std::fs::read(at.join("a.tsv.gz")).unwrap();
    both.extend(std::fs::read(at.join("b.tsv.gz")).unwrap());
    std::fs::write(at.join("both.tsv.gz"), both).unwrap();

    let said = quiet(
        at,
        &["table", "sort", "both.tsv.gz", "sorted.tsv", "-c", "count"],
    );
    assert!(
        said.contains(
            "both.tsv.gz: 1 line repeats the first line, which names the columns (first: line 4)"
        ),
        "{said}"
    );
    assert_eq!(cells(at, "sorted.tsv.gz", "count"), ["2", "5", "10", "30"]);
    assert_eq!(cells(at, "sorted.tsv.gz", "case"), ["D2", "D4", "D1", "D3"]);

    // A table without such a line is read without a word about it.
    let said = quiet(at, &["table", "sort", "a.tsv.gz", "one.tsv", "-c", "count"]);
    assert!(!said.contains("repeat"), "{said}");
}

/// When both tables of a join have a column of the same name, the one
/// of the second table gets another name, and the command says which.
/// (It was renamed without a word.)
#[test]
fn a_join_says_which_column_it_gave_another_name() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "left.tsv", "case\tcount\tgene\nD1\t10\tIGHV1-2\n");
    write(at, "right.tsv", "case\tcount\tage\nD1\t7\t40\n");
    let join = |more: &[&str]| {
        let arguments = [
            &[
                "table",
                "left-join",
                "left.tsv",
                "right.tsv",
                "out.tsv",
                "-k",
                "case",
            ],
            more,
        ]
        .concat();
        quiet(at, &arguments)
    };
    let said = join(&[]);
    assert!(
        said.contains("the column of the right table has another name (count is count_1)"),
        "{said}"
    );
    assert_eq!(
        lines(at, "out.tsv.gz")[0],
        "case\tcount\tgene\tcount_1\tage"
    );
    // With names of one's own there is nothing to say.
    let said = join(&["--right-prefix", "donor", "--again"]);
    assert!(!said.contains("another name"), "{said}");
    assert_eq!(
        lines(at, "out.tsv.gz")[0],
        "case\tcount\tgene\tdonor_count\tdonor_age"
    );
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
        &format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n"),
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
    assert!(!said.contains("Loaded 2 indices"), "{said}");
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
    reads.push_str(&fastq(&[("r9", format!("TTTTTTTT{INSERT}TTTTTTTT"))]));
    write(at, "good.fastq", &reads);
    // The same reads with a last read that is cut off in its qualities.
    write(
        at,
        "bad.fastq",
        &format!("{reads}@r10\nAACCGGTT{INSERT}TTGGCCAA\n+\nIII\n"),
    );
    write(
        at,
        "sheet.tsv",
        &format!("{SHEET}AACCGGTT\tTTGGCCAA\tD1\nCCCCAAAA\tGGGGTTTT\tD3\n"),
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
            &["--case-pattern", "nobody"],
        ]
        .concat(),
    );
    assert!(said.contains("--case-pattern"), "{said}");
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
