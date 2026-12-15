//! The commands that work on tables and FASTA files (`table`, `fasta`),
//! run as a user runs them, on a small made-up table.

mod common;

use std::collections::BTreeSet;
use std::path::Path;

use common::{column, failed, printed, run, table};

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// The made-up table: two donors, three sequences, one of them in both.
const ROWS: &str = "case\tallele_name\tsequence\tcount\n\
D1\tIGHV1-2*01\tACGTAA\t5\n\
D1\tIGHV1-3*01_S1234\tACGTCC\t2\n\
D2\tIGHV1-2*01\tACGTAA\t7\n\
D2\tIGHV2-5*02\tGGGTTT\t1\n";

fn folder() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("t.tsv"), ROWS).unwrap();
    std::fs::write(
        dir.path().join("donors.tsv"),
        "case\tplate\nD1\tP1\nD3\tP2\n",
    )
    .unwrap();
    std::fs::write(dir.path().join("a.fasta"), ">x1\nACGT\n>x2\nGGGG\n").unwrap();
    std::fs::write(dir.path().join("b.fasta"), ">y1 Novel\nACGT\n>x3\nTTTT\n").unwrap();
    dir
}

/// Run `immunediscover <arguments>` without a log and without charts.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    printed(&run(dir, &all))
}

fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap()
}

#[test]
fn columns_are_selected_and_rows_filtered_sorted_and_made_unique() {
    let dir = folder();
    let at = dir.path();

    quiet(
        at,
        &["table", "select", "t.tsv", "short.tsv", "-c", "case,count"],
    );
    let short = table(at.join("short.tsv.gz"));
    assert_eq!(short.names(), ["case", "count"]);
    assert_eq!(column(&short, "count"), ["5", "2", "7", "1"]);

    // By a pattern for text, by a comparison for numbers.
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "new.tsv",
            "-c",
            "allele_name",
            "--pattern",
            "_S",
        ],
    );
    assert_eq!(
        column(&table(at.join("new.tsv.gz")), "allele_name"),
        ["IGHV1-3*01_S1234"]
    );
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "many.tsv",
            "-c",
            "count",
            "--operator",
            ">=",
            "--threshold",
            "5",
        ],
    );
    assert_eq!(column(&table(at.join("many.tsv.gz")), "count"), ["5", "7"]);
    quiet(
        at,
        &[
            "table",
            "filter",
            "t.tsv",
            "few.tsv",
            "-c",
            "count",
            "--operator",
            "<",
            "--threshold",
            "5",
        ],
    );
    assert_eq!(column(&table(at.join("few.tsv.gz")), "count"), ["2", "1"]);

    quiet(
        at,
        &["table", "sort", "t.tsv", "sorted.tsv", "-c", "count", "-d"],
    );
    assert_eq!(
        column(&table(at.join("sorted.tsv.gz")), "count"),
        ["7", "5", "2", "1"]
    );
    quiet(
        at,
        &[
            "table",
            "sort",
            "t.tsv",
            "up.tsv",
            "-c",
            "allele_name,count",
        ],
    );
    assert_eq!(
        column(&table(at.join("up.tsv.gz")), "count"),
        ["5", "7", "2", "1"]
    );

    quiet(
        at,
        &["table", "unique", "t.tsv", "once.tsv", "-c", "allele_name"],
    );
    assert_eq!(
        column(&table(at.join("once.tsv.gz")), "allele_name"),
        ["IGHV1-2*01", "IGHV1-3*01_S1234", "IGHV2-5*02"]
    );
}

#[test]
fn a_filter_needs_a_pattern_or_a_comparison() {
    let dir = folder();
    let output = common::failed(
        dir.path(),
        &[
            "table", "filter", "t.tsv", "o.tsv", "-c", "count", "--no-log",
        ],
    );
    assert!(output.contains("--pattern"), "{output}");
    // A comparison of text with a number is refused, with the column named.
    let output = common::failed(
        dir.path(),
        &[
            "table",
            "filter",
            "t.tsv",
            "o.tsv",
            "-c",
            "case",
            "--operator",
            ">",
            "--threshold",
            "1",
            "--no-log",
        ],
    );
    assert!(output.contains("case"), "{output}");
}

#[test]
fn the_rows_of_a_group_are_counted() {
    let dir = folder();
    let at = dir.path();
    // The table has a column `count` of its own, which is kept: the
    // number of rows gets a name the table does not have.
    let said = quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "groups.tsv",
            "-g",
            "allele_name",
            "--count-column",
            "rows",
        ],
    );
    assert!(
        said.contains("4 rows in 3 groups by allele_name: groups.tsv.gz"),
        "{said}"
    );
    let groups = table(at.join("groups.tsv.gz"));
    // The other columns are kept, with the value of the first row of a group.
    assert_eq!(
        groups.names(),
        ["allele_name", "rows", "case", "sequence", "count"]
    );
    assert_eq!(column(&groups, "rows"), ["2", "1", "1"]);
    assert_eq!(column(&groups, "count"), ["5", "2", "1"]);
    assert_eq!(column(&groups, "case"), ["D1", "D1", "D2"]);

    quiet(
        at,
        &[
            "table",
            "count",
            "t.tsv",
            "donors.tsv",
            "-g",
            "case",
            "--keep-columns",
            "sequence",
            "--count-column",
            "sequences",
        ],
    );
    let donors = table(at.join("donors.tsv.gz"));
    assert_eq!(donors.names(), ["case", "sequences", "sequence"]);
    assert_eq!(column(&donors, "sequences"), ["2", "2"]);
}

#[test]
fn the_text_of_a_column_is_rewritten() {
    let dir = folder();
    let at = dir.path();
    quiet(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "genes.tsv",
            "-c",
            "allele_name",
            "-p",
            r"(IGHV[0-9-]+)\*(\d+).*",
            "-r",
            r"\1",
            "--new-column",
            "parts",
        ],
    );
    let genes = table(at.join("genes.tsv.gz"));
    assert_eq!(
        column(&genes, "allele_name"),
        ["IGHV1-2", "IGHV1-3", "IGHV1-2", "IGHV2-5"]
    );
    // The bracketed parts, one after the other.
    assert_eq!(
        column(&genes, "parts"),
        ["IGHV1-201", "IGHV1-301", "IGHV1-201", "IGHV2-502"]
    );
    // A pattern that is no regular expression is refused.
    let output = common::failed(
        at,
        &[
            "table",
            "transform",
            "t.tsv",
            "o.tsv",
            "-c",
            "allele_name",
            "-p",
            "(",
            "-r",
            "x",
            "--no-log",
        ],
    );
    assert!(output.contains('('), "{output}");
}

#[test]
fn two_tables_are_joined_on_their_keys() {
    let dir = folder();
    let at = dir.path();
    quiet(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "donors.tsv",
            "left.tsv",
            "-k",
            "case",
        ],
    );
    let left = table(at.join("left.tsv.gz"));
    assert_eq!(
        left.names(),
        ["case", "allele_name", "sequence", "count", "plate"]
    );
    assert_eq!(column(&left, "case"), ["D1", "D1", "D2", "D2"]);
    assert_eq!(column(&left, "plate"), ["P1", "P1", "", ""]);

    // The rows of both: the donor that only the right table knows comes last.
    quiet(
        at,
        &[
            "table",
            "outer-join",
            "t.tsv",
            "donors.tsv",
            "both.tsv",
            "-k",
            "case",
        ],
    );
    let both = table(at.join("both.tsv.gz"));
    assert_eq!(column(&both, "case"), ["D1", "D1", "D2", "D2", "D3"]);
    assert_eq!(column(&both, "plate"), ["P1", "P1", "", "", "P2"]);

    // Keys of different names, and prefixes for the other columns, with an
    // underscore between prefix and name.
    std::fs::write(at.join("named.tsv"), "donor\tplate\nD2\tP9\n").unwrap();
    quiet(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "named.tsv",
            "named-join.tsv",
            "--left-keys",
            "case",
            "--right-keys",
            "donor",
            "--left-prefix",
            "l",
            "--right-prefix",
            "r",
        ],
    );
    let named = table(at.join("named-join.tsv.gz"));
    assert_eq!(
        named.names(),
        ["case", "l_allele_name", "l_sequence", "l_count", "r_plate"]
    );
    // The rows of the left table stay in their order.
    assert_eq!(column(&named, "case"), ["D1", "D1", "D2", "D2"]);
    assert_eq!(column(&named, "r_plate"), ["", "", "P9", "P9"]);

    // A key that a table lacks is named.
    let output = common::failed(
        at,
        &[
            "table",
            "left-join",
            "t.tsv",
            "donors.tsv",
            "o.tsv",
            "-k",
            "well",
            "--no-log",
        ],
    );
    assert!(output.contains("well"), "{output}");
}

#[test]
fn tables_with_the_same_columns_are_put_one_under_the_other() {
    let dir = folder();
    let at = dir.path();
    std::fs::create_dir(at.join("plates")).unwrap();
    std::fs::write(at.join("plates/p1.tsv"), ROWS).unwrap();
    std::fs::write(at.join("plates/p2.tsv"), ROWS).unwrap();
    quiet(at, &["table", "collect", "plates/*.tsv", "all.tsv"]);
    let all = table(at.join("all.tsv.gz"));
    assert_eq!(all.nrows(), 8);
    assert_eq!(
        &all.names()[..4],
        ["case", "allele_name", "sequence", "count"]
    );

    // No file: said, not an empty table.
    let output = common::failed(
        at,
        &["table", "collect", "nothing/*.tsv", "o.tsv", "--no-log"],
    );
    assert!(output.contains("nothing/*.tsv"), "{output}");
    // Other columns in one of the files: refused.
    std::fs::write(at.join("plates/p3.tsv"), "case\tother\nD1\tx\n").unwrap();
    common::failed(
        at,
        &["table", "collect", "plates/*.tsv", "o.tsv", "--no-log"],
    );
}

#[test]
fn sequences_of_a_table_are_written_as_fasta_and_taken_out_by_fasta() {
    let dir = folder();
    let at = dir.path();
    let said = quiet(at, &["table", "to-fasta", "t.tsv", "all.fasta"]);
    assert!(said.contains("3 unique sequences"), "{said}");
    assert_eq!(
        text(at, "all.fasta"),
        ">IGHV1-2*01\nACGTAA\n>IGHV1-3*01_S1234\nACGTCC\n>IGHV2-5*02\nGGGTTT\n"
    );

    // Only the new ones, with the donor after the name.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "t.tsv",
            "new.fasta",
            "--name-pattern",
            "_S",
            "--description-column",
            "case",
        ],
    );
    assert_eq!(text(at, "new.fasta"), ">IGHV1-3*01_S1234 D1\nACGTCC\n");

    // What matches is cut from the names.
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "t.tsv",
            "cut.fasta",
            "--strip-pattern",
            r"_S\d+",
        ],
    );
    assert!(text(at, "cut.fasta").contains(">IGHV1-3*01\nACGTCC\n"));

    // A column that is not there is named.
    let output = common::failed(
        at,
        &[
            "table", "to-fasta", "t.tsv", "o.fasta", "-n", "name", "--no-log",
        ],
    );
    assert!(output.contains("name"), "{output}");

    // Rows are dropped by their sequence: one that stands in the FASTA file,
    // and one that is part of a longer sequence there. The names decide
    // nothing, and the messages say where they agree.
    std::fs::write(
        at.join("known.fasta"),
        ">IGHV1-2*01\nAAAA\n>other\nACGTCC\n>IGHV2-5*02 x\nTTGGGTTTAA\n",
    )
    .unwrap();
    let said = quiet(
        at,
        &[
            "table",
            "exclude",
            "t.tsv",
            "rest.tsv",
            "--fasta",
            "known.fasta",
        ],
    );
    let rest = table(at.join("rest.tsv.gz"));
    assert_eq!(column(&rest, "allele_name"), ["IGHV1-2*01", "IGHV1-2*01"]);
    for line in [
        "Kept IGHV1-2*01: the FASTA file has this name, but with another sequence",
        "Removed IGHV1-3*01_S1234: its sequence is the same as other (the names differ)",
        "Removed IGHV2-5*02: its sequence is part of IGHV2-5*02 (the names agree)",
        "2 of 4 rows removed: 2 sequences found in the FASTA file, 1 under the same name and 1 under another name",
        "with another sequence: 1",
    ] {
        assert!(said.contains(line), "expected \"{line}\" in:\n{said}");
    }
}

#[test]
fn fasta_files_are_merged_compared_and_named() {
    let dir = folder();
    let at = dir.path();

    // Every distinct sequence once, sorted by name; the first name is kept.
    quiet(
        at,
        &["fasta", "merge", "b.fasta", "a.fasta", "merged.fasta"],
    );
    assert_eq!(
        text(at, "merged.fasta"),
        ">x2\nGGGG\n>x3\nTTTT\n>y1 Novel\nACGT\n"
    );
    // The order of the files, the name of the last file, and a cut name.
    quiet(
        at,
        &[
            "fasta",
            "merge",
            "a.fasta",
            "b.fasta",
            "last.fasta",
            "--no-sort",
            "--prefer-last",
            "--strip-pattern",
            " Novel",
        ],
    );
    assert_eq!(text(at, "last.fasta"), ">y1\nACGT\n>x2\nGGGG\n>x3\nTTTT\n");
    // The file in front of every name.
    let said = quiet(
        at,
        &[
            "fasta",
            "merge",
            "a.fasta",
            "b.fasta",
            "from.fasta",
            "--add-source-prefix",
            "--strip-pattern",
            " Novel",
        ],
    );
    assert!(said.contains("a_x1 (from a.fasta)"), "{said}");
    assert_eq!(
        text(at, "from.fasta"),
        ">a_x1\nACGT\n>a_x2\nGGGG\n>b_x3\nTTTT\n"
    );

    // a.fasta holds ACGT and GGGG, b.fasta ACGT and TTTT: three different
    // sequences, ACGT in both, under x1 in a.fasta and y1 in b.fasta (a
    // name is the first word of its line, as for every command).
    let output = run(at, &["fasta", "diff", "a.fasta", "b.fasta", "--no-log"]);
    assert!(output.status.success(), "{}", printed(&output));
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "Comparing a.fasta and b.fasta by their sequences\n\
         \x20 3 different sequences in the two files together\n\
         \x20 1 sequence in both files\n\
         \x20 1 sequence only in a.fasta:\n\
         \x20   x2\n\
         \x20 1 sequence only in b.fasta:\n\
         \x20   x3\n\
         \x20 1 sequence of both files has two names:\n\
         \x20   x1 in a.fasta, y1 in b.fasta\n"
    );

    // The suffix stands for the sequence: the same sequence, the same digits.
    let named = quiet(at, &["fasta", "add-hash", "a.fasta"]);
    assert!(named.contains(">x1_S1086\nACGT\n"), "{named}");
    let again = quiet(at, &["fasta", "add-hash", "b.fasta"]);
    assert!(again.contains("_S1086"), "{again}");
}

/// The V alleles of the heavy chain that come with the page.
fn kiarva() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("web/db/kiarva/IGHV.fasta")
}

#[test]
fn the_regions_of_v_alleles_are_written_as_a_table() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::copy(kiarva(), at.join("IGHV.fasta")).unwrap();
    let said = quiet(at, &["fasta", "regions", "IGHV.fasta", "regions.tsv"]);
    assert!(
        said.contains("Regions found in 554 of 561 alleles"),
        "{said}"
    );
    let regions = common::table(at.join("regions.tsv"));
    assert_eq!(
        regions.names(),
        [
            "allele_name",
            "chain",
            "regions_found_in",
            "fr1_first",
            "fr1_last",
            "cdr1_first",
            "cdr1_last",
            "fr2_first",
            "fr2_last",
            "cdr2_first",
            "cdr2_last",
            "fr3_first",
            "fr3_last",
            "cdr3_first",
            "cdr3_last"
        ]
    );
    assert_eq!(regions.nrows(), 561);
    let names = column(&regions, "allele_name");
    let row_of = |name: &str| names.iter().position(|n| n == name).unwrap();
    let cell = |name: &str, column_name: &str| column(&regions, column_name)[row_of(name)].clone();
    let places = |name: &str| -> Vec<usize> {
        regions.names()[3..]
            .iter()
            .map(|column_name| cell(name, column_name).parse().unwrap())
            .collect()
    };
    assert_eq!(
        places("IGHV1-69*02"),
        [1, 66, 67, 105, 106, 147, 148, 177, 178, 288, 289, 296]
    );
    assert_eq!(cell("IGHV1-69*02", "regions_found_in"), "IGHV1-69*02");
    assert_eq!(cell("IGHV1-69*02", "chain"), "IGH");

    // A tryptophan inside CDR1 is not taken for the one that starts FR2:
    // CDR1 of IGHV4-34*01 is AVYGGSFSGYYWS, 13 residues.
    let four = places("IGHV4-34*01");
    assert_eq!(four[3] - four[2] + 1, 3 * 13);

    // Every allele placed by itself has loops of the lengths known for
    // heavy chains, and regions that follow each other without a gap.
    let found_in = column(&regions, "regions_found_in");
    let mut own = 0;
    for (name, found) in names.iter().zip(&found_in) {
        if found != name {
            continue;
        }
        own += 1;
        let p = places(name);
        assert!([13, 14, 15].contains(&((p[3] - p[2] + 1) / 3)), "{name}");
        assert_eq!(p[5] - p[4] + 1, 42, "{name}");
        assert!((9..=12).contains(&((p[7] - p[6] + 1) / 3)), "{name}");
        for region in 0..5 {
            assert_eq!(p[2 * region + 1] + 1, p[2 * region + 2], "{name}");
        }
    }
    assert!(own * 100 >= 97 * names.len(), "{own} of {}", names.len());

    // An allele whose second cysteine is changed takes the regions of a
    // sister allele of the same length; one with a shifted reading frame
    // is not marked at all.
    assert_eq!(cell("IGHV1-3*01_S8894", "regions_found_in"), "IGHV1-3*01");
    assert_eq!(places("IGHV1-3*01_S8894"), places("IGHV1-3*01"));
    assert_eq!(cell("IGHV3-20*04_S0679", "regions_found_in"), "");
    assert_eq!(cell("IGHV3-20*04_S0679", "fr1_first"), "");
    assert_eq!(cell("IGHV3-20*04_S0679", "chain"), "IGH");

    // Regions are known for V alleles of the heavy chain; others get a
    // row without a kind of chain.
    std::fs::write(
        at.join("other.fasta"),
        ">IGHD1-1*01\nGGTACAACTGGAACGAC\n>IGKV1-5*01\nGACATCCAG\n",
    )
    .unwrap();
    quiet(at, &["fasta", "regions", "other.fasta", "other.tsv"]);
    let other = common::table(at.join("other.tsv"));
    assert_eq!(column(&other, "chain"), ["", ""]);
    assert_eq!(column(&other, "regions_found_in"), ["", ""]);
}

/// A plate of 96 wells in which the wells of a column have the same
/// forward index and the wells of a row the same reverse index.
fn shared_index_sheet() -> String {
    let forward = [
        "AAAAAAAA", "CCCCCCCC", "GGGGGGGG", "TTTTTTTT", "ACACACAC", "CACACACA", "AGAGAGAG",
        "GAGAGAGA", "ATATATAT", "TATATATA", "CGCGCGCG", "GCGCGCGC",
    ];
    let reverse = [
        "AACCGGTT", "TTGGCCAA", "ACGTACGT", "TGCATGCA", "AAGGAAGG", "CCTTCCTT", "GGAAGGAA",
        "TTCCTTCC",
    ];
    let mut sheet = String::from("forward_index\treverse_index\tcase\n");
    for (row, reverse) in reverse.iter().enumerate() {
        for (column, forward) in forward.iter().enumerate() {
            sheet += &format!("{forward}\t{reverse}\tD{}\n", row * 12 + column + 1);
        }
    }
    sheet
}

#[test]
fn with_the_index_sheet_the_wells_the_reads_could_have_come_from_are_named() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("indices.tsv"), shared_index_sheet()).unwrap();
    // One sequence in six wells. Well 31 (third row, seventh column) has
    // most reads of it. Well 26 is in its row, well 91 in its column, well
    // 44 lies beside it, well 1 is none of these, and well 60 has a fifth
    // of its reads.
    let sequence = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let mut rows = String::from("well\tcase\tallele_name\tsequence\tcount\n");
    for (well, count) in [(31, 2000), (26, 12), (91, 9), (44, 7), (1, 5), (60, 400)] {
        rows += &format!("{well}\tD{well}\tA*01_S1\t{sequence}\t{count}\n");
    }
    rows += "26\tD26\tG*01\tTTTTACGTACGTACGTACGTACGTACGTCCCC\t300\n";
    std::fs::write(dir.path().join("alleles.tsv"), &rows).unwrap();

    let said = quiet(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "alleles.tsv",
            "judged.tsv",
            "--indices",
            "indices.tsv",
        ],
    );
    assert!(
        said.contains(
            "Reads from other wells: of 7 rows, 4 have a sequence of which another well has at least 10 times the reads; in 3 of them such a well shares an index with the well of the row or lies beside it"
        ),
        "{said}"
    );
    let judged = table(dir.path().join("judged.tsv.gz"));
    let wells = column(&judged, "well");
    let of = |name: &str, well: &str, allele: &str| -> String {
        let names = column(&judged, "allele_name");
        let row = (0..wells.len())
            .find(|&row| wells[row] == well && names[row] == allele)
            .unwrap();
        column(&judged, name)[row].clone()
    };
    let a = |name: &str, well: &str| of(name, well, "A*01_S1");
    for well in ["31", "26", "91", "44", "1", "60"] {
        assert_eq!(a("plate_wells", well), "6");
    }
    // The wells with most reads: no well has ten times theirs.
    for well in ["31", "60"] {
        assert_eq!(a("plate_wells_with_more", well), "0");
        assert_eq!(a("plate_reads_could_come_from", well), "");
        assert_eq!(a("plate_nearest_well_with_more", well), "");
    }
    // Wells 31 and 60 both have ten times the reads of the four others;
    // only well 31 is tied to them.
    assert_eq!(a("plate_wells_with_more", "26"), "2");
    assert_eq!(a("plate_reads_could_come_from", "26"), "31:reverse");
    assert_eq!(a("plate_reads_could_come_from", "91"), "31:forward");
    assert_eq!(a("plate_reads_could_come_from", "44"), "31:beside");
    assert_eq!(a("plate_nearest_well_with_more", "26"), "");
    // Well 1 shares nothing with either. Well 31 is the nearer by its
    // indices: 4 bases of the forward and 6 of the reverse index differ.
    assert_eq!(a("plate_wells_with_more", "1"), "2");
    assert_eq!(a("plate_reads_could_come_from", "1"), "");
    assert_eq!(a("plate_nearest_well_with_more", "1"), "31:4:6");
    // A sequence in one well only.
    assert_eq!(of("plate_wells", "26", "G*01"), "1");
    assert_eq!(of("plate_wells_with_more", "26", "G*01"), "0");

    // Without the sheet the table has none of these columns.
    quiet(
        dir.path(),
        &["analyze", "chimera", "alleles.tsv", "plain.tsv"],
    );
    let plain = table(dir.path().join("plain.tsv.gz"));
    assert!(plain.names().iter().all(|name| !name.starts_with("plate_")));
    assert_eq!(plain.ncols() + 4, judged.ncols());

    // The wells are needed to say where reads came from.
    let without: String = rows
        .lines()
        .map(|line| format!("{}\n", line.split_once('\t').unwrap().1))
        .collect();
    std::fs::write(dir.path().join("no-wells.tsv"), without).unwrap();
    let refused = common::failed(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "no-wells.tsv",
            "refused.tsv",
            "--indices",
            "indices.tsv",
            "--no-log",
        ],
    );
    assert!(refused.contains("well"), "{refused}");
    // A sheet that is no index sheet is refused before anything is read.
    let refused = common::failed(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "alleles.tsv",
            "refused.tsv",
            "--indices",
            "alleles.tsv",
            "--no-log",
        ],
    );
    assert!(refused.contains("forward_index"), "{refused}");
}

#[test]
fn donors_and_alleles_are_excluded_and_their_rows_kept_in_a_second_table() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Numbers written in ways the program would not write them: every
    // cell must come through as it is.
    let rows = "well\tcase\tallele_name\tsequence\tcount\tratio\n\
                1\tD1\tA*01\tACGT\t10\t0.50\n\
                1\tD1\tB*01\tACGA\t5\t1.0\n\
                2\tD2\tA*01\tACGT\t7\t\n\
                3\tD3\tC*01_S1\tAAAA\t3\t1e-3\n\
                3\tD3\tA*01\tACGT\t9\t0.9\n";
    std::fs::write(at.join("t.tsv"), rows).unwrap();
    let text = |name: &str| {
        let mut text = String::new();
        std::io::Read::read_to_string(
            &mut flate2::read::MultiGzDecoder::new(std::fs::File::open(at.join(name)).unwrap()),
            &mut text,
        )
        .unwrap();
        text
    };
    let lines = |wanted: &[usize]| -> String {
        rows.lines()
            .enumerate()
            .filter(|(at, _)| *at == 0 || wanted.contains(at))
            .map(|(_, line)| format!("{line}\n"))
            .collect()
    };

    let arguments = [
        "table",
        "exclude",
        "t.tsv",
        "kept.tsv",
        "--excluded",
        "excluded.tsv",
        "--donors",
        "D2",
        "D9",
        "--alleles",
        "C*01_S1",
    ];
    let said = quiet(at, &arguments);
    for line in [
        "Donor D2: 1 row excluded",
        "Donor D9 is not in the table",
        "Allele C*01_S1: 1 row excluded",
        "2 of 5 rows excluded, 3 kept: kept.tsv.gz",
        "The excluded rows: excluded.tsv.gz",
    ] {
        assert!(said.contains(line), "expected \"{line}\" in:\n{said}");
    }
    assert_eq!(text("kept.tsv.gz"), lines(&[1, 2, 5]));
    assert_eq!(text("excluded.tsv.gz"), lines(&[3, 4]));
    // The table that was read is as it was.
    assert_eq!(std::fs::read_to_string(at.join("t.tsv")).unwrap(), rows);

    // The same again computes nothing; with one name less, the donor is back.
    let again = quiet(at, &arguments);
    assert!(again.contains("Nothing was computed"), "{again}");
    quiet(
        at,
        &[
            "table",
            "exclude",
            "t.tsv",
            "kept.tsv",
            "--excluded",
            "excluded.tsv",
            "--alleles",
            "C*01_S1",
        ],
    );
    assert_eq!(text("kept.tsv.gz"), lines(&[1, 2, 3, 5]));
    assert_eq!(text("excluded.tsv.gz"), lines(&[4]));

    // An allele is excluded in every donor, and a row named twice is one
    // row. A name may hold a comma.
    let said = quiet(
        at,
        &[
            "table",
            "exclude",
            "t.tsv",
            "few.tsv",
            "--alleles",
            "A*01",
            "B*01",
            "A*01,B*01",
            "--donors",
            "D1",
        ],
    );
    assert!(said.contains("Allele A*01: 3 rows excluded"), "{said}");
    assert!(said.contains("4 of 5 rows excluded, 1 kept"), "{said}");
    assert_eq!(text("few.tsv.gz"), lines(&[4]));
    assert!(!at.join("few.excluded.tsv.gz").exists());

    // With a FASTA file as well: a row goes for any of the reasons.
    std::fs::write(at.join("known.fasta"), ">x\nGGACGAGG\n").unwrap();
    let said = quiet(
        at,
        &[
            "table",
            "exclude",
            "t.tsv",
            "new.tsv",
            "--fasta",
            "known.fasta",
            "--donors",
            "D2",
        ],
    );
    assert!(
        said.contains("Removed B*01: its sequence is part of x (the names differ)"),
        "{said}"
    );
    assert!(said.contains("2 of 5 rows excluded, 3 kept"), "{said}");
    assert_eq!(text("new.tsv.gz"), lines(&[1, 4, 5]));

    // Nothing named, a table without the column, a table without rows.
    let refused = common::failed(at, &["table", "exclude", "t.tsv", "no.tsv", "--no-log"]);
    assert!(refused.contains("Nothing to exclude"), "{refused}");
    std::fs::write(
        at.join("no-donors.tsv"),
        "allele_name\tsequence\nA*01\tACGT\n",
    )
    .unwrap();
    let refused = common::failed(
        at,
        &[
            "table",
            "exclude",
            "no-donors.tsv",
            "no.tsv",
            "--donors",
            "D1",
            "--no-log",
        ],
    );
    assert!(refused.contains("case"), "{refused}");
    std::fs::write(at.join("empty.tsv"), "case\tallele_name\n").unwrap();
    quiet(
        at,
        &[
            "table",
            "exclude",
            "empty.tsv",
            "empty-kept.tsv",
            "--excluded",
            "empty-out.tsv",
            "--donors",
            "D1",
        ],
    );
    assert_eq!(text("empty-kept.tsv.gz"), "case\tallele_name\n");
    assert_eq!(text("empty-out.tsv.gz"), "case\tallele_name\n");
}

#[test]
fn a_table_of_reads_stays_blocked_with_its_index_when_donors_are_excluded() {
    let (dir, plate) = common::demultiplexed();
    let at = dir.path();
    let reads = table(at.join("demux.tsv.gz"));
    let donors = column(&reads, "case");
    let out = &plate.indices[0].2;
    let rows_out = donors.iter().filter(|donor| *donor == out).count();
    assert!(rows_out > 0 && rows_out < donors.len());
    quiet(
        at,
        &[
            "table",
            "exclude",
            "demux.tsv.gz",
            "demux.kept.tsv",
            "--excluded",
            "demux.excluded.tsv",
            "--donors",
            out,
        ],
    );
    assert!(at.join("demux.tsv.gz.gzi").exists());
    for name in ["demux.kept.tsv.gz", "demux.excluded.tsv.gz"] {
        assert!(at.join(format!("{name}.gzi")).exists(), "{name}");
    }
    let kept = table(at.join("demux.kept.tsv.gz"));
    let excluded = table(at.join("demux.excluded.tsv.gz"));
    assert_eq!(kept.names(), reads.names());
    assert_eq!(kept.nrows(), donors.len() - rows_out);
    assert_eq!(excluded.nrows(), rows_out);
    assert!(column(&kept, "case").iter().all(|donor| donor != out));
    assert!(column(&excluded, "case").iter().all(|donor| donor == out));
    // The next step reads the table that was kept as it reads the whole one.
    let said = quiet(
        at,
        &[
            "search",
            "exact",
            "demux.kept.tsv.gz",
            "db.fasta",
            "exact.tsv",
        ],
    );
    assert!(!said.is_empty());
    let found = table(at.join("exact.tsv.gz"));
    assert!(found.nrows() > 0);
    assert!(column(&found, "case").iter().all(|donor| donor != out));
}

/// Run the program in `dir`, without a log, whatever the outcome.
fn launch(dir: &Path, arguments: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .args(QUIET)
        .current_dir(dir)
        .output()
        .expect("the program starts")
}

/// Run a command that has to stop with exit code 1, and return its
/// messages.
fn stopped(dir: &Path, arguments: &[&str]) -> String {
    let output = launch(dir, arguments);
    let said = printed(&output);
    assert_eq!(
        output.status.code(),
        Some(1),
        "immunediscover {}\n{said}",
        arguments.join(" ")
    );
    said
}

/// The text of a table a command wrote, compressed with gzip.
fn unpacked(dir: &Path, name: &str) -> String {
    let bytes = std::fs::read(dir.join(name)).unwrap();
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut flate2::read::MultiGzDecoder::new(&bytes[..]),
        &mut text,
    )
    .unwrap();
    text
}

/// A sequence in small letters is the same sequence: `table exclude
/// --fasta` takes both rows of ACGTACGTAA out, as `table to-fasta
/// --not-in` leaves both out. A row without a sequence stays.
#[test]
fn a_sequence_in_small_letters_is_the_same_sequence() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(
        at.join("cased.tsv"),
        "case\tallele_name\tsequence\n\
         D1\tA*01\tACGTACGTAA\n\
         D1\tB*01\tacgtacgtaa\n\
         D2\tC*01\tGGGGCCCCTT\n\
         D2\tD*01\t\n",
    )
    .unwrap();
    std::fs::write(at.join("known.fasta"), ">known\nacgtacgtaa\n").unwrap();
    let said = quiet(
        at,
        &[
            "table",
            "exclude",
            "cased.tsv",
            "kept.tsv",
            "--excluded",
            "out.tsv",
            "--fasta",
            "known.fasta",
        ],
    );
    assert!(said.contains("2 of 4 rows excluded, 2 kept"), "{said}");
    assert!(
        said.contains("1 row has nothing in the column 'sequence'"),
        "{said}"
    );
    assert_eq!(
        unpacked(at, "kept.tsv.gz"),
        "case\tallele_name\tsequence\nD2\tC*01\tGGGGCCCCTT\nD2\tD*01\t\n"
    );
    assert_eq!(
        unpacked(at, "out.tsv.gz"),
        "case\tallele_name\tsequence\nD1\tA*01\tACGTACGTAA\nD1\tB*01\tacgtacgtaa\n"
    );
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "cased.tsv",
            "new.fasta",
            "--not-in",
            "known.fasta",
        ],
    );
    assert_eq!(text(at, "new.fasta"), ">C*01\nGGGGCCCCTT\n");
}

/// The rows of a made-up table of four columns, `rows` of them, with
/// a fifth cell in the row of line `ragged` (counted from the first
/// line, 1).
fn wide_table(rows: usize, ragged: Option<usize>) -> String {
    let mut text = String::from("case\tallele_name\tsequence\tcount\n");
    for row in 0..rows {
        let line = row + 2;
        let bases = ["ACGT", "GGCA", "TTAC", "CAGT"][row % 4].repeat(15);
        text.push_str(&format!(
            "D{}\tIGHV1-{}*01\t{bases}\t{row}",
            row % 7,
            row % 50
        ));
        if ragged == Some(line) {
            text.push_str("\textra");
        }
        text.push('\n');
    }
    text
}

/// The table reader takes a table in blocks of 16 MiB. A row with a cell
/// too many is refused with its line wherever it stands, in the first
/// block or in a later one, and nothing is written; a table larger than
/// a block is read as a whole.
#[test]
fn a_row_with_a_cell_too_many_is_refused_wherever_it_stands() {
    let dir = folder();
    let at = dir.path();
    // About 83 bytes a row: 220,000 rows are more than 16 MiB.
    let rows = 220_000;
    let clean = wide_table(rows, None);
    assert!(clean.len() > 16 << 20);
    std::fs::write(at.join("big.tsv"), &clean).unwrap();
    let said = quiet(
        at,
        &["table", "exclude", "big.tsv", "kept.tsv", "--donors", "D0"],
    );
    // Rows 0, 7, 14, ... belong to D0: 31,429 of 220,000 (219,996 is
    // the last of them, 7 times 31,428).
    assert!(
        said.contains("31,429 of 220,000 rows excluded, 188,571 kept"),
        "{said}"
    );
    let kept = unpacked(at, "kept.tsv.gz");
    let mut lines = kept.lines();
    assert_eq!(lines.next(), Some("case\tallele_name\tsequence\tcount"));
    let mut count = 0;
    for line in lines {
        assert_eq!(line.split('\t').count(), 4, "{line}");
        assert!(!line.starts_with("D0\t"), "{line}");
        count += 1;
    }
    assert_eq!(count, 188_571);
    std::fs::remove_file(at.join("kept.tsv.gz")).unwrap();
    drop(clean);

    for (table_rows, line) in [(rows, 210_001), (rows, 3), (10, 7)] {
        std::fs::write(at.join("ragged.tsv"), wide_table(table_rows, Some(line))).unwrap();
        let said = stopped(
            at,
            &[
                "table",
                "exclude",
                "ragged.tsv",
                "kept.tsv",
                "--donors",
                "D0",
            ],
        );
        assert!(
            said.contains(&format!(
                "ragged.tsv: line {line} has 5 cells, but the first line names 4 columns"
            )),
            "{said}"
        );
        assert!(!at.join("kept.tsv.gz").exists());
    }
    std::fs::remove_file(at.join("ragged.tsv")).unwrap();
    std::fs::remove_file(at.join("big.tsv")).unwrap();
}

/// The groups of `table count` come in the order of their first row,
/// however often each row stands in the table.
#[test]
fn the_groups_of_a_count_come_in_the_order_of_their_first_row() {
    let dir = folder();
    let at = dir.path();
    let rows = "A\tx\nB\ty\nA\ty\nB\tx\n";
    std::fs::write(at.join("once.tsv"), format!("g\th\n{rows}")).unwrap();
    std::fs::write(at.join("five.tsv"), format!("g\th\n{}", rows.repeat(5))).unwrap();
    quiet(
        at,
        &[
            "table",
            "count",
            "once.tsv",
            "once_n.tsv",
            "-g",
            "g,h",
            "--count-column",
            "n",
        ],
    );
    quiet(
        at,
        &[
            "table",
            "count",
            "five.tsv",
            "five_n.tsv",
            "-g",
            "g,h",
            "--count-column",
            "n",
        ],
    );
    assert_eq!(
        unpacked(at, "once_n.tsv.gz"),
        "g\th\tn\nA\tx\t1\nB\ty\t1\nA\ty\t1\nB\tx\t1\n"
    );
    assert_eq!(
        unpacked(at, "five_n.tsv.gz"),
        "g\th\tn\nA\tx\t5\nB\ty\t5\nA\ty\t5\nB\tx\t5\n"
    );
}

/// In a table of one column, an empty line is a row with an empty cell:
/// it is written, read back and counted like any other row.
#[test]
fn an_empty_cell_of_a_table_with_one_column_is_a_row() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(at.join("notes.tsv"), "note\tother\nx\t1\n\t2\ny\t3\n\t4\n").unwrap();
    quiet(
        at,
        &["table", "select", "notes.tsv", "one.tsv", "-c", "note"],
    );
    assert_eq!(unpacked(at, "one.tsv.gz"), "note\nx\n\ny\n\n");
    quiet(
        at,
        &[
            "table",
            "count",
            "one.tsv.gz",
            "n.tsv",
            "-g",
            "note",
            "--count-column",
            "n",
        ],
    );
    assert_eq!(unpacked(at, "n.tsv.gz"), "note\tn\nx\t1\n\t2\ny\t1\n");
    quiet(
        at,
        &[
            "table",
            "filter",
            "one.tsv.gz",
            "empty.tsv",
            "-c",
            "note",
            "--pattern",
            "^$",
        ],
    );
    assert_eq!(unpacked(at, "empty.tsv.gz"), "note\n\n\n");
}

/// A cell is the text between two tabs: quotes are part of it, and a
/// cell `"dq"` is another cell than `dq`. A first line that names a
/// column twice, or a column without a name, is refused: no name is
/// made up.
#[test]
fn cells_and_names_are_written_as_they_were_read() {
    let dir = folder();
    let at = dir.path();
    let quoted = "id\tnote\n1\t5 \"prime\" end\n2\t\"abc\"def\n3\t\"dq\"\n4\tdq\n";
    std::fs::write(at.join("quoted.tsv"), quoted).unwrap();
    quiet(
        at,
        &["table", "sort", "quoted.tsv", "sorted.tsv", "-c", "id"],
    );
    assert_eq!(unpacked(at, "sorted.tsv.gz"), quoted);
    quiet(
        at,
        &[
            "table",
            "count",
            "quoted.tsv",
            "n.tsv",
            "-g",
            "note",
            "--count-column",
            "n",
        ],
    );
    assert_eq!(
        unpacked(at, "n.tsv.gz"),
        "note\tn\tid\n5 \"prime\" end\t1\t1\n\"abc\"def\t1\t2\n\"dq\"\t1\t3\ndq\t1\t4\n"
    );

    std::fs::write(at.join("twice.tsv"), "id\tnote\tid\n1\t2\t3\n").unwrap();
    let said = stopped(at, &["table", "sort", "twice.tsv", "out.tsv", "-c", "note"]);
    assert!(said.contains("twice.tsv"), "{said}");
    assert!(
        said.contains("the first line names two columns 'id' (columns 1 and 3)"),
        "{said}"
    );
    std::fs::write(at.join("nameless.tsv"), "id\tnote\t\n1\t2\t3\n").unwrap();
    let said = stopped(
        at,
        &["table", "sort", "nameless.tsv", "out.tsv", "-c", "note"],
    );
    assert!(said.contains("nameless.tsv"), "{said}");
    assert!(
        said.contains("the name of column 3 of 3 is empty"),
        "{said}"
    );
    assert!(!at.join("out.tsv.gz").exists());
}

/// When the engine gives up on a pattern for a cell, whether the pattern
/// is there is not known: the command stops and names the pattern and
/// the cell, instead of taking the cell for one without it.
#[test]
fn a_pattern_that_cannot_be_decided_stops_the_command() {
    let dir = folder();
    let at = dir.path();
    // The cell of line 2 matches a+b; the engine has to give up on the
    // first branch before it gets there.
    let long = format!("{}b", "a".repeat(40));
    std::fs::write(at.join("p.tsv"), format!("name\n{long}\nab\nzz\n")).unwrap();
    let pattern = r"^(?:(a+)+\1!|a+b)$";
    let said = stopped(
        at,
        &[
            "table",
            "filter",
            "p.tsv",
            "kept.tsv",
            "-c",
            "name",
            "--pattern",
            pattern,
        ],
    );
    assert!(
        said.contains(&format!(
            "p.tsv: line 2, column 'name': the pattern '{pattern}' cannot be decided"
        )),
        "{said}"
    );
    assert!(!at.join("kept.tsv.gz").exists());
    let said = stopped(
        at,
        &[
            "table",
            "transform",
            "p.tsv",
            "new.tsv",
            "-c",
            "name",
            "-p",
            pattern,
            "-r",
            "x",
        ],
    );
    assert!(said.contains("cannot be decided"), "{said}");
    assert!(!at.join("new.tsv.gz").exists());
}

/// `table transform` replaces every match in a cell, as a replace does.
#[test]
fn transform_replaces_every_match_of_the_pattern() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(at.join("d.tsv"), "case\nDonor_1_a\nD2\n").unwrap();
    quiet(
        at,
        &[
            "table",
            "transform",
            "d.tsv",
            "new.tsv",
            "-c",
            "case",
            "-p",
            "_",
            "-r",
            "-",
        ],
    );
    assert_eq!(unpacked(at, "new.tsv.gz"), "case\nDonor-1-a\nD2\n");
}

/// The place a message names is the line of the file, counted over every
/// line: here a line that repeats the first line stands before the row.
#[test]
fn a_place_in_a_message_counts_every_line_of_the_file() {
    let dir = folder();
    let at = dir.path();
    // Line 1 names the columns, line 2 is a row, line 3 repeats line 1,
    // line 4 is the row with the text.
    std::fs::write(at.join("n.tsv"), "name\tn\nA\t1\nname\tn\nB\tx\n").unwrap();
    let said = stopped(
        at,
        &[
            "table",
            "filter",
            "n.tsv",
            "out.tsv",
            "-c",
            "n",
            "--operator",
            ">=",
            "--threshold",
            "1",
        ],
    );
    assert!(
        said.contains("n.tsv: line 4 holds \"x\", which is no number"),
        "{said}"
    );
    assert!(
        said.contains("n.tsv: 1 line repeats the first line"),
        "{said}"
    );

    // A row without a key in a join: the file and its line.
    std::fs::write(at.join("left.tsv"), "case\tv\nD1\t1\ncase\tv\n\t2\n").unwrap();
    let said = stopped(
        at,
        &[
            "table",
            "left-join",
            "left.tsv",
            "donors.tsv",
            "joined.tsv",
            "-k",
            "case",
        ],
    );
    assert!(
        said.contains(
            "left.tsv: line 4 has nothing in the column 'case', which is a key of the join"
        ),
        "{said}"
    );
}

/// Line ends are a line feed, or a carriage return and a line feed; a
/// file with carriage returns alone is refused, not read as a table
/// without rows.
#[test]
fn a_table_with_carriage_returns_alone_is_refused() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(at.join("cr.tsv"), "case\tn\rD1\t1\rD2\t2\r").unwrap();
    let said = stopped(at, &["table", "select", "cr.tsv", "out.tsv", "-c", "case"]);
    assert!(
        said.contains("cr.tsv")
            && said.contains("holds a carriage return that no line feed follows"),
        "{said}"
    );
    assert!(!at.join("out.tsv.gz").exists());
    std::fs::write(at.join("crlf.tsv"), "case\tn\r\nD1\t1\r\nD2\t2\r\n").unwrap();
    quiet(
        at,
        &["table", "select", "crlf.tsv", "out.tsv", "-c", "case"],
    );
    assert_eq!(unpacked(at, "out.tsv.gz"), "case\nD1\nD2\n");
}

/// A table that is not what a command needs is named with what is
/// wrong and what to do: a comma-separated table, a line in another
/// character set than UTF-8.
#[test]
fn a_table_that_cannot_be_read_is_named_with_its_fault() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(at.join("commas.tsv"), "case,allele_name\nD1,A*01\n").unwrap();
    let said = stopped(
        at,
        &[
            "table",
            "exclude",
            "commas.tsv",
            "kept.tsv",
            "--donors",
            "D1",
        ],
    );
    assert!(said.contains("commas.tsv"), "{said}");
    assert!(
        said.contains("the file seems to be comma-separated"),
        "{said}"
    );
    assert!(!at.join("kept.tsv.gz").exists());

    std::fs::write(at.join("latin.tsv"), b"case\tn\nD1\t1\nM\xfcller\t2\n").unwrap();
    let said = stopped(
        at,
        &["table", "select", "latin.tsv", "out.tsv", "-c", "case"],
    );
    assert!(
        said.contains("latin.tsv") && said.contains("line 3 is not written in UTF-8"),
        "{said}"
    );
}

/// `--description-pattern` without brackets chooses the rows and writes
/// their whole description; with brackets, the part they enclose.
#[test]
fn a_description_pattern_without_brackets_keeps_the_description() {
    let dir = folder();
    let at = dir.path();
    std::fs::write(
        at.join("d.tsv"),
        "allele_name\tsequence\tnote\nA*01\tACGT\tnovel allele\nB*01\tGGCC\tknown\n",
    )
    .unwrap();
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "d.tsv",
            "whole.fasta",
            "--description-column",
            "note",
            "--description-pattern",
            "novel",
        ],
    );
    assert_eq!(text(at, "whole.fasta"), ">A*01 novel allele\nACGT\n");
    quiet(
        at,
        &[
            "table",
            "to-fasta",
            "d.tsv",
            "part.fasta",
            "--description-column",
            "note",
            "--description-pattern",
            "(novel)",
        ],
    );
    assert_eq!(text(at, "part.fasta"), ">A*01 novel\nACGT\n");
}

/// Run a command that has to fail, without a log and without charts.
fn refused(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    failed(dir, &all)
}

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
