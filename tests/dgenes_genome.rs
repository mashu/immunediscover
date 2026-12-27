//! `discover dgenes` on real D genes with the signals they have in the
//! genome, each left out of the database in turn.
//!
//! `tests/data/dgenes/in-genomes.tsv` holds the D genes of the heavy
//! chain of human and mouse and of the human T cell receptor beta and
//! delta chains, with 100 bases on either side, cut from the reference
//! genomes GRCh38 (chromosomes 14 and 7) and mm10 (chromosome 12). The
//! signals of made-up genes are drawn one by one; those of real ones come
//! in families that share them, and that is what these tests are about.

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;

use common::*;

struct Gene {
    locus: String,
    name: String,
    sequence: String,
    /// The gene with 100 bases on either side.
    read: String,
}

fn genes_of(locus: &str) -> Vec<Gene> {
    let text = include_str!("data/dgenes/in-genomes.tsv");
    let genes: Vec<Gene> = (text.lines().skip(1))
        .map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let [locus, name, sequence, before, after] = cells[..] else {
                panic!("{line}")
            };
            Gene {
                locus: locus.to_string(),
                name: name.to_string(),
                sequence: sequence.to_string(),
                read: format!("{before}{sequence}{after}"),
            }
        })
        .filter(|gene| gene.locus == locus)
        .collect();
    assert!(genes.len() > 1, "{locus}");
    genes
}

/// The family in the name of a human gene of the heavy chain: `IGHD3`.
fn family(gene: &Gene) -> &str {
    gene.name.split('-').next().unwrap()
}

/// What the command reports, with its usual settings, for one donor with
/// ten reads of every gene and of every one of `others`, when the
/// database holds the genes that `is_known` keeps.
fn reported(genes: &[Gene], is_known: &dyn Fn(&Gene) -> bool, others: &[&str]) -> BTreeSet<String> {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut reads = String::from("well\tdonor\tname\tgenomic_sequence\n");
    let all = (genes.iter().map(|gene| gene.read.as_str())).chain(others.iter().copied());
    for (number, read) in all.enumerate() {
        for copy in 0..10 {
            let _ = writeln!(reads, "1\tD1\tr{number}_{copy}\t{read}");
        }
    }
    std::fs::write(at.join("reads.tsv"), reads).unwrap();
    let fasta: String = (genes.iter().filter(|gene| is_known(gene)))
        .map(|gene| format!(">{}*01\n{}\n", gene.name, gene.sequence))
        .collect();
    std::fs::write(at.join("known.fasta"), fasta).unwrap();
    quiet(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "known.fasta",
            "found.tsv.gz",
        ],
    );
    let found = table(at.join("found.tsv.gz"));
    column(&found, "sequence").into_iter().collect()
}

/// The genes that are not among `found`, and what of `found` is no gene.
fn faults(genes: &[Gene], found: &BTreeSet<String>) -> (Vec<String>, Vec<String>) {
    let missed = (genes.iter())
        .filter(|gene| !found.contains(&gene.sequence))
        .map(|gene| gene.name.clone())
        .collect();
    let wrong = (found.iter())
        .filter(|found| !genes.iter().any(|gene| gene.sequence == **found))
        .cloned()
        .collect();
    (missed, wrong)
}

#[test]
fn every_human_d_gene_is_found_that_is_not_in_the_database() {
    let genes = genes_of("human IGH");
    assert_eq!(genes.len(), 25);
    for new in &genes {
        let found = reported(&genes, &|gene| gene.name != new.name, &[]);
        assert_eq!(faults(&genes, &found), (vec![], vec![]), "{}", new.name);
    }
}

#[test]
fn a_family_of_human_d_genes_is_found_from_the_signals_of_the_others() {
    // Of the genes of the family, 0.15.0 rejected IGHD3-16 and IGHD3-22
    // and reported IGHD5-24 with twelve bases of its signal: every gene
    // counted as a witness of its own, and so did every base of a spacer.
    let genes = genes_of("human IGH");
    let families: BTreeSet<&str> = genes.iter().map(family).collect();
    assert_eq!(families.len(), 7);
    for left_out in families {
        let found = reported(&genes, &|gene| family(gene) != left_out, &[]);
        assert_eq!(faults(&genes, &found), (vec![], vec![]), "{left_out}");
    }
}

#[test]
fn one_gene_of_each_family_teaches_the_model_the_others() {
    let genes = genes_of("human IGH");
    let first_of_family = |gene: &Gene| {
        let first = genes.iter().find(|other| family(other) == family(gene));
        first.is_some_and(|first| first.name == gene.name)
    };
    let found = reported(&genes, &first_of_family, &[]);
    assert_eq!(faults(&genes, &found), (vec![], vec![]));
}

#[test]
fn d_genes_of_the_mouse_and_of_the_t_cell_receptor_are_found() {
    for (locus, count) in [("mouse IGH", 10), ("human TRB", 2)] {
        let genes = genes_of(locus);
        assert_eq!(genes.len(), count, "{locus}");
        for new in &genes {
            let found = reported(&genes, &|gene| gene.name != new.name, &[]);
            assert_eq!(faults(&genes, &found), (vec![], vec![]), "{}", new.name);
        }
    }
    // TRDD1 has eight bases: genes shorter than the shortest known one
    // and than ten bases are looked for only when that is asked.
    let genes = genes_of("human TRD");
    for new in ["TRDD2", "TRDD3"] {
        let found = reported(&genes, &|gene| gene.name != new, &[]);
        assert_eq!(faults(&genes, &found), (vec![], vec![]), "{new}");
    }
}

#[test]
fn no_v_gene_is_taken_for_a_d_gene() {
    // 0.15.0 cut GGACAACAGAATACGCCGCGTCTGTGAAAGGCAGATT out of a V gene in
    // 13 of 25 such databases, with a log-odds just above nought.
    let genes = genes_of("human IGH");
    let v_genes: Vec<&str> = include_str!("../web/db/kiarva/IGHV.fasta")
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect();
    assert!(v_genes.len() > 100);
    for new in ["IGHD1-7", "IGHD3-10", "IGHD5-24", "IGHD7-27"] {
        let found = reported(&genes, &|gene| gene.name != new, &v_genes);
        assert_eq!(faults(&genes, &found), (vec![], vec![]), "{new}");
    }
}
