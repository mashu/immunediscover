//! The `fasta` commands and the FASTA files of the workflow, run as a
//! user runs them: what a FASTA file without sequences is, how a record
//! is checked when it is read, and how a FASTA file is written.

mod common;

use std::path::Path;

use common::*;

/// A plate on which nothing new is found goes through the steps of the
/// guide: `table to-fasta --not-in` writes a FASTA file without
/// sequences, `fasta merge` takes it and writes the database as it is,
/// and `search exact` takes that database. Merging the database with
/// nothing gives the database: same names, same sequences, same order
/// (the names of `db.fasta` are already in the order of the alphabet),
/// and a search with it finds what a search with `db.fasta` finds.
#[test]
fn a_plate_without_new_alleles_passes_every_step_of_the_workflow() {
    let (dir, plate) = demultiplexed();
    let at = dir.path();
    // Two donors with the first allele of the first gene, one with the
    // second: every sequence is one of the database.
    let first = &plate.genes[0].alleles[0];
    let second = &plate.genes[0].alleles[1];
    write(
        at,
        "novel.tsv",
        format!(
            "donor\tallele_name\tsequence\n\
             D01\tIGHV1-1*01\t{first}\n\
             D02\tIGHV1-1*01\t{first}\n\
             D03\tIGHV1-1*02\t{second}\n"
        ),
    );

    let said = quiet(
        at,
        &[
            "table",
            "to-fasta",
            "novel.tsv",
            "novel.fasta",
            "--not-in",
            "db.fasta",
            "--min-donors",
            "2",
        ],
    );
    assert!(
        said.contains("novel.fasta is a FASTA file without sequences"),
        "{said}"
    );
    assert_eq!(text(at, "novel.fasta"), "");

    quiet(
        at,
        &["fasta", "merge", "db.fasta", "novel.fasta", "plus.fasta"],
    );
    assert_eq!(text(at, "plus.fasta"), text(at, "db.fasta"));

    quiet(
        at,
        &["search", "exact", "demux.tsv.gz", "db.fasta", "with_db.tsv"],
    );
    quiet(
        at,
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "plus.fasta",
            "with_plus.tsv",
        ],
    );
    let with_db = table(at.join("with_db.tsv.gz"));
    let with_plus = table(at.join("with_plus.tsv.gz"));
    assert!(with_db.nrows() > 0);
    assert_eq!(with_plus.names(), with_db.names());
    for name in with_db.names() {
        assert_eq!(column(&with_plus, name), column(&with_db, name), "{name}");
    }

    // The other commands of the workflow that read such a file take it.
    write(at, "empty.fasta", "");
    let said = quiet(at, &["fasta", "diff", "db.fasta", "empty.fasta"]);
    assert!(said.contains("0 sequences in both files"), "{said}");
    let said = quiet(
        at,
        &[
            "table",
            "exclude",
            "novel.tsv",
            "kept.tsv",
            "--fasta",
            "empty.fasta",
        ],
    );
    assert!(said.contains("0 of 3 rows excluded, 3 kept"), "{said}");
    let said = quiet(at, &["fasta", "add-hash", "empty.fasta"]);
    assert!(
        said.contains("empty.fasta is a FASTA file without sequences"),
        "{said}"
    );
}

/// `fasta diff` compares sequences: a sequence in small letters is the
/// same as in capitals, and a record without a sequence is refused, with
/// its number, instead of being counted as a sequence.
#[test]
fn fasta_diff_compares_sequences_and_refuses_a_record_without_one() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "a.fasta", ">E*01\nACGTAC\n>G*01\nTTTTGG\n");
    write(at, "b.fasta", ">F*09\nacgtac\n");
    // ACGTAC is in both files (as acgtac in b.fasta), TTTTGG in a.fasta
    // only: two different sequences.
    let output = launch(at, &["fasta", "diff", "a.fasta", "b.fasta"]);
    assert!(output.status.success(), "{}", printed(&output));
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "Comparing a.fasta and b.fasta by their sequences\n\
         \x20 2 different sequences in the two files together\n\
         \x20 1 sequence in both files\n\
         \x20 1 sequence only in a.fasta:\n\
         \x20   G*01\n\
         \x20 0 sequences only in b.fasta\n\
         \x20 1 sequence of both files has two names:\n\
         \x20   E*01 in a.fasta, F*09 in b.fasta\n"
    );

    write(at, "c.fasta", ">E*01\nACGTAC\n>F*09\n>G*01\nGG\n");
    let said = refused_with(1, at, &["fasta", "diff", "a.fasta", "c.fasta"]);
    assert!(
        said.contains("c.fasta: record 2 (F*09) has a name but no sequence"),
        "{said}"
    );
    write(at, "d.fasta", ">E*01\nACGTAC\n>\nGG\n");
    let said = refused_with(1, at, &["fasta", "diff", "a.fasta", "d.fasta"]);
    assert!(said.contains("d.fasta: record 2 has no name"), "{said}");
}

/// A byte order mark, which some editors put at the start of a text
/// file, is not part of the first name.
#[test]
fn a_byte_order_mark_before_the_first_record_is_no_part_of_it() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "bom.fasta", "\u{feff}>A*01\nACGT\n>B*01\nGGCC\n");
    quiet(at, &["fasta", "merge", "bom.fasta", "merged.fasta"]);
    assert_eq!(text(at, "merged.fasta"), ">A*01\nACGT\n>B*01\nGGCC\n");
    let output = launch(at, &["fasta", "add-hash", "bom.fasta"]);
    assert!(output.status.success(), "{}", printed(&output));
    assert!(
        String::from_utf8_lossy(&output.stdout).starts_with(">A*01_S"),
        "{}",
        printed(&output)
    );
}

/// A FASTA file is compressed with gzip when its name ends in `.gz`,
/// and plain text when it does not, whichever command writes it; so is
/// the table of `fasta regions`. One line holds a whole sequence.
#[test]
fn a_file_named_gz_is_written_compressed() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let long = "ACGT".repeat(30);
    write(at, "a.fasta", format!(">A*01\n{long}\n>B*01\nGGCC\n"));
    write(at, "t.tsv", "allele_name\tsequence\nC*01\tTTAA\n");
    let expected = format!(">A*01\n{long}\n>B*01\nGGCC\n");

    quiet(at, &["fasta", "merge", "a.fasta", "merged.fasta.gz"]);
    assert_eq!(unpacked(at, "merged.fasta.gz"), expected);
    quiet(at, &["fasta", "merge", "a.fasta", "merged.fasta"]);
    assert_eq!(text(at, "merged.fasta"), expected);

    quiet(at, &["table", "to-fasta", "t.tsv", "new.fasta.gz"]);
    assert_eq!(unpacked(at, "new.fasta.gz"), ">C*01\nTTAA\n");
    quiet(at, &["table", "to-fasta", "t.tsv", "new.fasta"]);
    assert_eq!(text(at, "new.fasta"), ">C*01\nTTAA\n");

    let kiarva = Path::new(env!("CARGO_MANIFEST_DIR")).join("web/db/kiarva/IGHV.fasta");
    let kiarva = kiarva.to_str().unwrap();
    quiet(at, &["fasta", "regions", kiarva, "regions.tsv.gz"]);
    let packed = unpacked(at, "regions.tsv.gz");
    quiet(at, &["fasta", "regions", kiarva, "regions.tsv"]);
    assert_eq!(packed, text(at, "regions.tsv"));
}

/// `fasta merge` writes a file that is used as a database, so what is no
/// base stops it, with the file, the record and the character: a blank
/// in a sequence line, the dots and dashes of an aligned file. N, a base
/// that is not known, is taken and said.
#[test]
fn fasta_merge_refuses_what_is_no_base() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "ok.fasta", ">A*01\nACGT\n");
    for (content, said) in [
        (
            ">B*01\nAC GT\n",
            "blank.fasta: record 1 (B*01) holds a blank at place 3",
        ),
        (
            ">B*01\nACGT\n>C*01\nAC.GT\n",
            "blank.fasta: record 2 (C*01) holds '.' at place 3",
        ),
        (
            ">B*01\nAC-GT\n",
            "blank.fasta: record 1 (B*01) holds '-' at place 3",
        ),
    ] {
        write(at, "blank.fasta", content);
        let output = refused_with(
            1,
            at,
            &["fasta", "merge", "ok.fasta", "blank.fasta", "out.fasta"],
        );
        assert!(output.contains(said), "{output}");
        assert!(!at.join("out.fasta").exists());
    }
    write(at, "n.fasta", ">B*01\nACNNGT\n");
    let said = quiet(at, &["fasta", "merge", "ok.fasta", "n.fasta", "out.fasta"]);
    assert!(said.contains("n.fasta: 1 of 1 record hold N"), "{said}");
    assert_eq!(text(at, "out.fasta"), ">A*01\nACGT\n>B*01\nACNNGT\n");
}

/// `--add-source-prefix` puts the name of the file, without `.gz` and
/// its ending, before every name. Two files that would give one prefix
/// stop the merge before anything is written.
#[test]
fn the_source_prefix_keeps_two_files_apart_or_the_merge_stops() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::create_dir(at.join("plate1")).unwrap();
    std::fs::create_dir(at.join("plate2")).unwrap();
    write(at, "plate1/novel.fasta", ">A*01\nACGT\n");
    write(at, "plate2/novel.fasta", ">A*01\nGGCC\n");
    let said = refused_with(
        1,
        at,
        &[
            "fasta",
            "merge",
            "plate1/novel.fasta",
            "plate2/novel.fasta",
            "out.fasta",
            "--add-source-prefix",
        ],
    );
    assert!(
        said.contains("plate1/novel.fasta and plate2/novel.fasta would both give their names the prefix novel_"),
        "{said}"
    );
    assert!(!at.join("out.fasta").exists());

    // A compressed file gives the prefix of the plain one.
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut packed, b">A*01\nGGCC\n").unwrap();
    std::fs::write(at.join("other.fasta.gz"), packed.finish().unwrap()).unwrap();
    quiet(
        at,
        &[
            "fasta",
            "merge",
            "plate1/novel.fasta",
            "other.fasta.gz",
            "out.fasta",
            "--add-source-prefix",
        ],
    );
    assert_eq!(
        text(at, "out.fasta"),
        ">novel_A*01\nACGT\n>other_A*01\nGGCC\n"
    );

    // Of one name in two folders, the files are named as they were given.
    let said = quiet(
        at,
        &[
            "fasta",
            "merge",
            "plate1/novel.fasta",
            "plate2/novel.fasta",
            "last.fasta",
            "--prefer-last",
        ],
    );
    assert!(said.contains("plate2/novel.fasta"), "{said}");
    assert_eq!(text(at, "last.fasta"), ">A*01\nGGCC\n");
}

/// The result of `fasta merge` is named last. A file named last that is
/// there already is written over only when it is an earlier result of
/// `fasta merge`: a command typed in the order of earlier versions, with
/// the result first, stops and changes nothing.
#[test]
fn the_result_of_fasta_merge_is_named_last() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "db.fasta", ">A*01\nACGT\n");
    write(at, "novel.fasta", ">B*01\nGGCC\n");

    let said = refused_with(
        1,
        at,
        &["fasta", "merge", "plus.fasta", "db.fasta", "novel.fasta"],
    );
    assert!(
        said.contains("novel.fasta (output): this file is there already, and it is no result of `fasta merge`"),
        "{said}"
    );
    assert_eq!(text(at, "novel.fasta"), ">B*01\nGGCC\n");
    assert!(!at.join("plus.fasta").exists());

    quiet(
        at,
        &["fasta", "merge", "db.fasta", "novel.fasta", "plus.fasta"],
    );
    assert_eq!(text(at, "plus.fasta"), ">A*01\nACGT\n>B*01\nGGCC\n");
    // Merged again with a changed file, the earlier result is replaced.
    write(at, "novel.fasta", ">C*01\nTTAA\n");
    quiet(
        at,
        &["fasta", "merge", "db.fasta", "novel.fasta", "plus.fasta"],
    );
    assert_eq!(text(at, "plus.fasta"), ">A*01\nACGT\n>C*01\nTTAA\n");
}

/// A run that finds two new sequences with the same four digits gives the
/// second six of them; a run that finds the second alone gives it the
/// four. The name with four digits is then one sequence in the first
/// file and another in the second, although the merged file would hold
/// every sequence under a name of its own.
#[test]
fn a_name_of_two_runs_for_two_sequences_stops_the_merge() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(
        at,
        "run1.fasta",
        ">IGHV1-2*02_S1234\nACGTACGTAA\n>IGHV1-2*02_S123456\nGGGGCCCCAA\n",
    );
    write(at, "run2.fasta", ">IGHV1-2*02_S1234\nGGGGCCCCAA\n");
    let merge = ["fasta", "merge", "run1.fasta", "run2.fasta", "both.fasta"];
    let said = refused_with(1, at, &merge);
    assert!(
        said.contains("1 name stands for different sequences"),
        "{said}"
    );
    assert!(
        said.contains("- IGHV1-2*02_S1234: in run1.fasta and run2.fasta"),
        "{said}"
    );
    assert!(!at.join("both.fasta").exists());
}

/// Two records of one sequence are one allele, whatever the case of
/// their letters: the first name is kept and the other is listed.
#[test]
fn fasta_merge_takes_small_letters_as_the_same_bases() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "a.fasta", ">A*01\nACGT\n");
    write(at, "b.fasta", ">B*01\nacgt\n>C*01\nggcc\n");
    quiet(at, &["fasta", "merge", "a.fasta", "b.fasta", "out.fasta"]);
    assert_eq!(text(at, "out.fasta"), ">A*01\nACGT\n>C*01\nGGCC\n");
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
        format!(
            ">IGHV1-NL_1*01 some words\nACGT\n>IGHV3_OR16-9*01_S0042\nGATTACA\n>IGHV1-2*02\n{first}\n>IGHV1-2*02\n{second}\n"
        ),
    );
    let output = run(at, &["fasta", "add-hash", "plain.fasta", "--no-log"]);
    let named = String::from_utf8(output.stdout).unwrap();
    write(at, "named.fasta", &named);
    let written = fasta_records(at, "named.fasta");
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
        format!(">IGHV1-2*02\n{second}\n>IGHV1-2*02\n{first}\n"),
    );
    let turned = run(at, &["fasta", "add-hash", "turned.fasta", "--no-log"]);
    write(
        at,
        "turned.named.fasta",
        String::from_utf8(turned.stdout).unwrap(),
    );
    let turned = fasta_records(at, "turned.named.fasta");
    assert_eq!(turned[0].0, written[3].0);
    assert_eq!(turned[1].0, written[2].0);

    // The file can be merged into a database: no name stands for two.
    quiet(at, &["fasta", "merge", "named.fasta", "db.fasta"]);
    assert_eq!(fasta_records(at, "db.fasta").len(), 4);
}

#[test]
fn new_sequences_that_are_not_carried_like_alleles_are_named_when_they_are_written() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("known.fasta"), ">G*01\nACGT\n").unwrap();
    // G*01_S1 is said to segregate in one donor of three, G*01_S2 in two;
    // of G*01_S3 nothing is said. That the known allele does not segregate
    // is no news: every donor can have a common allele.
    std::fs::write(
        at.join("found.tsv"),
        "donor\tallele_name\tsequence\tsegregates\n\
         D1\tG*01\tACGT\tfalse\nD2\tG*01\tACGT\tfalse\n\
         D1\tG*01_S1\tACGA\tfalse\nD2\tG*01_S1\tACGA\tfalse\nD3\tG*01_S1\tACGA\ttrue\n\
         D1\tG*01_S2\tACGC\tfalse\nD2\tG*01_S2\tACGC\ttrue\nD3\tG*01_S2\tACGC\ttrue\n\
         D1\tG*01_S3\tACGG\t\n",
    )
    .unwrap();
    let said = |more: &[&str]| {
        let command = ["table", "to-fasta", "found.tsv", "new.fasta"];
        printed(&run(at, &[&command, more].concat()))
    };
    let sign = "not carried the way an allele is";
    let new = said(&["--not-in", "known.fasta"]);
    assert!(
        new.contains(&format!("warning: 1 of the sequences written is {sign} (`segregates` is false): nearly every donor has it, or it goes with another sequence in a fixed share: G*01_S1. ")),
        "{new}"
    );
    // They are written all the same: what they are is for a person to say.
    let written = std::fs::read_to_string(at.join("new.fasta")).unwrap();
    assert_eq!(written.matches('>').count(), 3);
    // Not asked for new sequences, nothing is said of them.
    assert!(!said(&[]).contains(sign));
}

/// An allele that a single donor has is left out by `--min-donors 2`, and
/// that donor will look homozygous. The command says so where the file is to
/// be added to a database, and only when something is left out.
#[test]
fn what_leaving_out_the_allele_of_one_donor_means_is_said() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write(at, "db.fasta", ">G1*01\nACGTACGT\n");
    write(
        at,
        "novel.tsv",
        "donor\tallele_name\tsequence\nD1\tG1*02\tACGTACGG\nD2\tG1*02\tACGTACGG\nD2\tG1*03\tACGTACGC\n",
    );
    let said = |options: &[&str]| {
        let command = ["table", "to-fasta", "novel.tsv", "novel.fasta"];
        quiet(at, &[&command[..], options].concat())
    };
    let left_out = "analyze genotype` calls it homozygous, with `copies` near 1";
    let of_two = said(&["--not-in", "db.fasta", "--min-donors", "2"]);
    assert!(
        of_two.contains("1 of 2 sequences were found in at least 2 donors")
            && of_two.contains(left_out),
        "{of_two}"
    );
    assert!(!said(&["--min-donors", "2"]).contains(left_out));
    assert!(!said(&["--not-in", "db.fasta"]).contains(left_out));
    write(
        at,
        "novel.tsv",
        "donor\tallele_name\tsequence\nD1\tG1*02\tACGTACGG\nD2\tG1*02\tACGTACGG\n",
    );
    assert!(!said(&["--not-in", "db.fasta", "--min-donors", "2"]).contains(left_out));
}
