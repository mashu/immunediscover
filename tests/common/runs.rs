//! Runs of one command on the files of a test, which tests of several
//! subjects make.

use std::collections::BTreeMap;
use std::path::Path;

use immunediscover::frame::Frame;

use super::program::{printed, quiet, run};
use super::rows::{rows_of, table};

/// `search exact` of the V alleles of `db.fasta` in `reads.tsv`, into
/// `exact.tsv`: the table and what was printed.
pub fn exact(dir: &Path, more: &[&str]) -> (Frame, String) {
    let mut arguments = vec![
        "search",
        "exact",
        "reads.tsv",
        "db.fasta",
        "exact.tsv",
        "-g",
        "V",
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    let output = run(dir, &arguments);
    (table(dir.join("exact.tsv.gz")), printed(&output))
}

/// `search heptamer` of `db.fasta` in `reads.tsv`: the summary and what
/// was printed.
pub fn heptamer(dir: &Path, more: &[&str]) -> (Frame, String) {
    let mut arguments = vec![
        "search",
        "heptamer",
        "reads.tsv",
        "db.fasta",
        "hits.tsv",
        "summary.tsv",
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    let output = run(dir, &arguments);
    (table(dir.join("summary.tsv")), printed(&output))
}

/// Run `analyze genotype` on `rows`; the genotypes.
pub fn genotypes(dir: &Path, name: &str, rows: &str) -> Vec<BTreeMap<String, String>> {
    std::fs::write(dir.join(format!("{name}.tsv")), rows).unwrap();
    let (input, output) = (format!("{name}.tsv"), format!("{name}-genotypes.tsv"));
    quiet(dir, &["analyze", "genotype", &input, &output]);
    rows_of(&table(dir.join(output)))
}
