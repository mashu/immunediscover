//! Options of `search exact` that the other end-to-end tests leave at
//! their defaults, on the made-up plate, and an option that several
//! commands take, which means the same in each of them.

mod common;

use std::collections::BTreeMap;

use common::{column, demultiplexed, failed, printed, run, table, Generator};
use immunediscover::frame::Frame;

/// Reads per donor and allele.
fn counts(frame: &Frame) -> BTreeMap<(String, String), String> {
    column(frame, "donor")
        .into_iter()
        .zip(column(frame, "allele_name"))
        .zip(column(frame, "count"))
        .collect()
}

fn exact(dir: &std::path::Path, output: &str, more: &[&str]) -> String {
    let mut arguments = vec![
        "search",
        "exact",
        "demux.tsv.gz",
        "db.fasta",
        output,
        "-g",
        "V",
        "--no-plot",
        "--no-log",
    ];
    arguments.extend_from_slice(more);
    printed(&run(dir, &arguments))
}

#[test]
fn further_columns_of_the_exact_search_leave_its_counts_as_they_are() {
    let (dir, plate) = demultiplexed();
    let at = dir.path();
    exact(at, "plain.tsv", &[]);
    let plain = table(at.join("plain.tsv.gz"));

    // A second FASTA file with the first allele of the database and a
    // sequence no read holds.
    let first = &plate.genes[0];
    let database = std::fs::read_to_string(at.join("db.fasta")).unwrap();
    let first_sequence = database.lines().nth(1).unwrap();
    std::fs::write(
        at.join("other.fasta"),
        format!(">first\n{first_sequence}\n>absent\nACGTACGTACGTACGT\n"),
    )
    .unwrap();
    let said = exact(
        at,
        "more.tsv",
        &[
            "--reference-genes",
            &first.name,
            "--compare-fasta",
            "other.fasta",
            "--write-unfiltered",
            "--flank-variants",
            "2",
        ],
    );
    assert!(
        said.contains(&format!(
            "Reference {}: found in 12 of 12 donors",
            first.name
        )),
        "{said}"
    );
    let more = table(at.join("more.tsv.gz"));
    assert_eq!(counts(&more), counts(&plain));

    // Whether a sequence is in the second file: only the first allele is.
    let in_other: Vec<(String, String)> = column(&more, "allele_name")
        .into_iter()
        .zip(column(&more, "in_compared_fasta"))
        .collect();
    assert!(in_other.iter().any(|(_, is)| is == "true"));
    for (allele, is) in &in_other {
        assert_eq!(
            is == "true",
            *allele == format!("{}*01", first.name),
            "{allele}"
        );
    }

    // Counts relative to the reference gene: 1 for the gene itself.
    let ratio = format!("gene_count_{}_ratio", first.name);
    for (gene, value) in column(&more, "gene").into_iter().zip(column(&more, &ratio)) {
        if gene == first.name {
            assert_eq!(value, "1.0");
        }
    }
    assert!(more
        .names()
        .contains(&format!("count_{}_ratio", first.name)));

    // Every match before the thresholds: at least the rows that are left.
    let unfiltered = table(at.join("more.unfiltered.tsv.gz"));
    assert!(unfiltered.nrows() >= more.nrows());
}

#[test]
fn only_the_first_reads_are_used_when_asked_for() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    exact(at, "all.tsv", &[]);
    let said = exact(at, "few.tsv", &["--max-reads", "300", "-c", "1", "-r", "0"]);
    assert!(
        said.contains("Only the first 300 reads of the table are counted"),
        "{said}"
    );
    let total = |frame: &Frame| -> i64 {
        column(frame, "count")
            .iter()
            .map(|c| c.parse::<i64>().unwrap())
            .sum()
    };
    let few = total(&table(at.join("few.tsv.gz")));
    assert!(few > 0 && few <= 300, "{few}");
    assert!(few < total(&table(at.join("all.tsv.gz"))));
}

#[test]
fn bases_beside_an_allele_are_shortened_per_gene_to_stay_clear_of_the_border() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let fixed = [
        "--rss-side-bases",
        "10",
        "--far-side-bases",
        "4",
        "--read-border",
        "3",
    ];
    let said = exact(at, "fixed.tsv", &fixed);
    assert!(
        said.contains(
            "10 bases are reported beside every allele on the side of its recombination signal"
        ),
        "{said}"
    );
    assert!(!said.contains("Calibrating"), "{said}");
    // What the border took is written beside the table.
    assert!(at.join("fixed.tsv.border.tsv").is_file());

    let mut adjusted = fixed.to_vec();
    adjusted.extend_from_slice(&["--adjust-rss-side", "--adjust-share", "0.9"]);
    let said = exact(at, "adjusted.tsv", &adjusted);
    assert!(said.contains("targeting ≥ 90% safe reads"), "{said}");
    assert!(said.contains("calibrated for 5 genes"), "{said}");

    // Without the two options it works on, the adjustment is refused, and
    // the message names what is missing.
    for (given, missing) in [
        (&["--read-border", "3"][..], "--rss-side-bases is not given"),
        (
            &["--rss-side-bases", "10"][..],
            "--read-border is not given",
        ),
        (&[][..], "--rss-side-bases and --read-border are not given"),
    ] {
        let mut arguments = vec![
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "no.tsv",
            "-g",
            "V",
            "--no-log",
            "--adjust-rss-side",
        ];
        arguments.extend_from_slice(given);
        let refused = common::failed(at, &arguments);
        assert!(refused.contains(missing), "{refused}");
        assert!(!at.join("no.tsv.gz").exists());
    }

    // The reads of the plate lie well within the border: nothing changes.
    let fixed = table(at.join("fixed.tsv.gz"));
    let adjusted = table(at.join("adjusted.tsv.gz"));
    assert_eq!(counts(&adjusted), counts(&fixed));
    for name in ["prefix", "suffix"] {
        assert_eq!(column(&adjusted, name), column(&fixed, name), "{name}");
    }
    assert!(column(&fixed, "suffix").iter().all(|s| s.len() == 10));
    assert!(column(&fixed, "prefix").iter().all(|s| s.len() == 4));
}

/// `--sequence-column` names the column with the sequence. Several names,
/// separated by commas, are the parts of the sequence in their order, and
/// that is so in each of the three commands that take the option. (One
/// took a comma list, one several words and one a single column only.)
#[test]
fn the_parts_of_a_sequence_are_joined_alike_in_every_command() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Two candidates, each in three parts of twenty bases.
    let first = [
        "ACGTACGATCGGATTCAGCA",
        "GGCTAAGCTTGCATGCCTGA",
        "TTGACCGTAGGCTAACGTTC",
    ];
    let second = [
        "CCATGGTTAACCGGATATCG",
        "AGCTTCGAAGGTCCATTGAC",
        "GTGCACTTAGGACCTGATCA",
    ];
    let (whole_first, whole_second) = (first.concat(), second.concat());
    std::fs::write(
        at.join("parts.tsv"),
        format!(
            "donor\tallele_name\tleft\tsequence\tright\n\
             D1\tIGHV1-1*01_S1\t{}\n\
             D2\tIGHV1-2*01_S2\t{}\n",
            first.join("\t"),
            second.join("\t")
        ),
    )
    .unwrap();
    let parts = ["-s", "left,sequence,right", "--no-log"];
    let with_parts = |command: &[&'static str]| -> Vec<&'static str> {
        command.iter().chain(&parts).copied().collect()
    };

    // Written as FASTA, a sequence is its parts one after the other.
    run(
        at,
        &with_parts(&["table", "to-fasta", "parts.tsv", "joined.fasta"]),
    );
    assert_eq!(
        std::fs::read_to_string(at.join("joined.fasta")).unwrap(),
        format!(">IGHV1-1*01_S1\n{whole_first}\n>IGHV1-2*01_S2\n{whole_second}\n")
    );

    // Sixteen bases across the border of the first two parts of the first
    // candidate: they are in the whole sequence and in no part of it.
    let across = format!("{}{}", &first[0][12..], &first[1][..8]);
    assert!(whole_first.contains(&across) && !whole_second.contains(&across));
    assert!(first
        .iter()
        .chain(&second)
        .all(|part| !part.contains(&across) && !across.contains(part)));
    std::fs::write(at.join("across.fasta"), format!(">known\n{across}\n")).unwrap();
    run(
        at,
        &with_parts(&[
            "table",
            "exclude",
            "parts.tsv",
            "kept.tsv",
            "--fasta",
            "across.fasta",
            "--excluded",
            "taken.tsv",
        ]),
    );
    assert_eq!(
        column(&table(at.join("kept.tsv.gz")), "allele_name"),
        ["IGHV1-2*01_S2"]
    );
    assert_eq!(
        column(&table(at.join("taken.tsv.gz")), "allele_name"),
        ["IGHV1-1*01_S1"]
    );
    // The column `sequence` alone, which is the default, holds none of it.
    run(
        at,
        &[
            "table",
            "exclude",
            "parts.tsv",
            "all.tsv",
            "--fasta",
            "across.fasta",
            "--no-log",
        ],
    );
    assert_eq!(
        column(&table(at.join("all.tsv.gz")), "allele_name"),
        ["IGHV1-1*01_S1", "IGHV1-2*01_S2"]
    );

    // In a genome, the whole sequence is what is looked for: the first
    // candidate lies behind 200 bases of one record, the second behind
    // 100 bases of another.
    let mut rng = Generator(0x0005_E9C0_1005);
    let chr1 = format!("{}{whole_first}{}", rng.sequence(200), rng.sequence(200));
    let chr2 = format!("{}{whole_second}{}", rng.sequence(100), rng.sequence(300));
    assert_eq!(chr1.matches(&whole_first).count(), 1);
    assert_eq!(chr2.matches(&whole_second).count(), 1);
    std::fs::write(
        at.join("genome.fa"),
        format!(">chr1\n{chr1}\n>chr2\n{chr2}\n"),
    )
    .unwrap();
    run(
        at,
        &with_parts(&[
            "search",
            "genome",
            "parts.tsv",
            "found.tsv",
            "genome.fa",
            "--no-plot",
        ]),
    );
    let found = table(at.join("found.tsv.gz"));
    for (name, expected) in [
        ("allele_name", ["IGHV1-1*01_S1", "IGHV1-2*01_S2"]),
        ("genome_record", ["chr1", "chr2"]),
        ("genome_start", ["201", "101"]),
        ("genome_end", ["260", "160"]),
        ("genome_distance", ["0", "0"]),
        ("genome_cigar", ["60=", "60="]),
    ] {
        assert_eq!(column(&found, name), expected, "{name}");
    }

    // A name is taken as it is written: a space after the comma is part
    // of the name, and the table has no such column.
    for command in [
        &["table", "to-fasta", "parts.tsv", "no.fasta"][..],
        &[
            "table",
            "exclude",
            "parts.tsv",
            "no.tsv",
            "--fasta",
            "across.fasta",
        ],
        &["search", "genome", "parts.tsv", "no.tsv", "genome.fa"],
    ] {
        let mut arguments = command.to_vec();
        arguments.extend(["-s", "left, sequence", "--no-log"]);
        let said = failed(at, &arguments);
        assert!(
            said.contains("column") && said.contains(" sequence"),
            "{said}"
        );
    }
}
