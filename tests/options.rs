//! Options of `search exact` and `analyze cooccurrence` that the other
//! end-to-end tests leave at their defaults, on the made-up plate.

mod common;

use std::collections::BTreeMap;

use common::{column, demultiplexed, printed, run, table};
use immunediscover::frame::Frame;

/// Reads per donor and allele.
fn counts(frame: &Frame) -> BTreeMap<(String, String), String> {
    column(frame, "case")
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
    let ratio = format!("ref_gene_count_{}_ratio", first.name);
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
    assert!(said.contains("Limiting reads to 300"), "{said}");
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
        said.contains("Using extension mode with length 10"),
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

#[test]
fn alleles_carried_by_the_same_donors_are_grouped() {
    let (dir, plate) = demultiplexed();
    let at = dir.path();
    exact(at, "exact.tsv", &[]);
    let said = printed(&run(
        at,
        &[
            "analyze",
            "cooccurrence",
            "exact.tsv.gz",
            "pairs.tsv",
            "--show-pairs",
            "--groups-output",
            "groups.tsv",
            "--min-phi",
            "0.3",
            "-m",
            "2",
            "--no-plot",
            "--no-log",
        ],
    ));
    assert!(said.contains("Total edges above threshold 0.3"), "{said}");

    // Alleles of one group are carried by exactly the same donors here:
    // the plate has a few genotypes, each over all its genes.
    let groups = table(at.join("groups.tsv"));
    assert_eq!(
        groups.names(),
        ["group_id", "gene", "allele", "donors", "n_donors"]
    );
    // A group has one allele of a gene.
    let mut genes_of_group: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (group, gene) in column(&groups, "group_id")
        .into_iter()
        .zip(column(&groups, "gene"))
    {
        let genes = genes_of_group.entry(group.clone()).or_default();
        assert!(!genes.contains(&gene), "group {group} has {gene} twice");
        genes.push(gene);
    }
    let mut donors_of_group: BTreeMap<String, String> = BTreeMap::new();
    for (group, donors) in column(&groups, "group_id")
        .into_iter()
        .zip(column(&groups, "donors"))
    {
        let known = donors_of_group
            .entry(group.clone())
            .or_insert(donors.clone());
        assert_eq!(*known, donors, "group {group}");
    }
    assert!(donors_of_group.len() > 1);
    // Every allele of the database that a donor carries is in a group once.
    let alleles = column(&groups, "allele");
    let mut once = alleles.clone();
    once.sort();
    once.dedup();
    assert_eq!(once.len(), alleles.len());
    assert!(alleles.len() <= 2 * plate.genes.len());

    // The table of pairs describes the group of a pair: all its donors
    // carry all its alleles here.
    let pairs = table(at.join("pairs.tsv"));
    let grouped: Vec<usize> = (0..pairs.nrows())
        .filter(|&row| !column(&pairs, "group_id")[row].is_empty())
        .collect();
    assert!(!grouped.is_empty());
    for &row in &grouped {
        assert_eq!(
            column(&pairs, "group_donors_all")[row],
            column(&pairs, "group_donors_any")[row]
        );
        assert_eq!(column(&pairs, "same_gene")[row], "false");
    }
    assert!(
        said.contains("Every two alleles of a group go together"),
        "{said}"
    );

    // Groups of two alleles or more.
    run(
        at,
        &[
            "analyze",
            "cooccurrence",
            "exact.tsv.gz",
            "again.tsv",
            "--groups-output",
            "again-groups.tsv",
            "--min-group-size",
            "2",
            "--no-plot",
            "--no-log",
        ],
    );
    assert!(table(at.join("again-groups.tsv")).nrows() > 0);
}
