//! The evidence columns from the command line: which columns
//! `--no-evidence` leaves out, and what a plate too small to say how deep
//! a well is gets instead of `copies`.
//!
//! The plate is the synthetic one of the end-to-end tests: twelve donors,
//! five genes, thirty reads for every copy.

mod common;

use std::collections::BTreeSet;
use std::path::Path;

use common::*;

/// The names of the columns of a table.
fn names_of(dir: &Path, file: &str) -> BTreeSet<String> {
    table(dir.join(file))
        .names()
        .iter()
        .map(|name| name.to_string())
        .collect()
}

/// The text the help of `discover alleles` gives for an option, up to
/// the next option or heading.
fn help_of(option: &str) -> String {
    let dir = tempfile::tempdir().unwrap();
    let help = printed(&run(dir.path(), &["discover", "alleles", "--help"]));
    let mut lines = help.lines().skip_while(|line| line.trim() != option);
    lines.next();
    lines
        .take_while(|line| !line.trim().is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}

/// The help names the columns `--no-evidence` leaves out, all of them and
/// no other. (It named eight, among them `db_distance`, which stays, and
/// `donors`, which no table has.)
#[test]
fn the_help_names_the_columns_that_no_evidence_leaves_out() {
    let (dir, _) = demultiplexed();
    let discover = |output: &str, more: &[&str]| {
        let mut arguments = vec![
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            output,
            "-g",
            "V",
            "--no-log",
            "--no-plot",
        ];
        arguments.extend(more);
        run(dir.path(), &arguments);
    };
    discover("with.tsv", &[]);
    discover("without.tsv", &["--no-evidence"]);
    let with = names_of(dir.path(), "with.tsv.gz");
    let without = names_of(dir.path(), "without.tsv.gz");
    assert!(without.is_subset(&with), "{without:?} {with:?}");
    let left_out: BTreeSet<String> = with.difference(&without).cloned().collect();
    assert_eq!(left_out.len(), 7, "{left_out:?}");

    let help = help_of("--no-evidence");
    let named: BTreeSet<String> = help
        .split_once('(')
        .and_then(|(_, rest)| rest.split_once(')'))
        .map(|(list, _)| {
            list.split(',')
                .map(|name| name.trim().to_string())
                .collect()
        })
        .unwrap_or_default();
    assert_eq!(named, left_out, "{help}");
    assert!(help.contains("seven"), "{help}");
}

/// Reads of two genes do not say how deep a well is: one copy of the one
/// and two of the other would be 1.41 and 2.83 copies. `copies` is left
/// empty in every row, and the run says why, once. (Every donor holds
/// two copies of each gene; the copies written were 1.41 or 2.83 where a
/// donor held one allele of a gene twice and the other beside a second
/// allele.)
#[test]
fn a_plate_with_two_genes_has_no_copies_and_says_why_once() {
    let (dir, plate) = demultiplexed();
    let mut database = String::new();
    for gene in &plate.genes[..2] {
        for (i, allele) in gene.alleles.iter().enumerate() {
            database.push_str(&format!(">{}*0{}\n{allele}\n", gene.name, i + 1));
        }
    }
    std::fs::write(dir.path().join("two.fasta"), database).unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "two.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--no-log",
        ],
    ));
    let found = table(dir.path().join("exact.tsv.gz"));
    let genes: BTreeSet<String> = column(&found, "gene").into_iter().collect();
    assert_eq!(genes.len(), 2, "{genes:?}");
    let copies = column(&found, "copies");
    assert!(found.nrows() >= 24);
    assert!(copies.iter().all(|cell| cell.is_empty()), "{copies:?}");
    let why = "This run holds reads of 2 gene(s).";
    assert_eq!(said.matches(why).count(), 1, "{said}");
    assert!(
        said.contains("`copies`, `evidence` and `segregates` are left empty"),
        "{said}"
    );
}
