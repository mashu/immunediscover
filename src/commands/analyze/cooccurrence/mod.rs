//! `analyze cooccurrence`: which alleles tend to occur in the same donors.

pub mod cluster;
pub mod stats;

use std::path::PathBuf;

pub use self::cluster::ClusterMethod;
pub use self::stats::{compute_full_stats, CooccurrenceStats};
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::tsv::{read_tsv, write_tsv};
use crate::stats::benjamini_hochberg;

#[derive(Debug, Clone)]
pub struct CooccurrenceParams {
    pub input: PathBuf,
    /// Where the table of pairs is written.
    pub output: PathBuf,
    pub case_column: String,
    pub allele_column: String,
    pub min_donors: usize,
    pub cluster_method: ClusterMethod,
    pub min_phi: f64,
    pub debug_triangles: bool,
    pub min_cluster_size: usize,
    /// Where to write clusters; no clustering when absent.
    pub clusters: Option<PathBuf>,
}

/// Table of every pair of alleles that share at least one donor.
///
/// `expected` is the number of donors that would carry both if the two
/// alleles had nothing to do with each other; `q_value` is the p-value
/// adjusted (Benjamini-Hochberg) for all pairs of alleles compared,
/// those without a shared donor included.
pub fn edges_frame(stats: &CooccurrenceStats) -> Result<Frame> {
    let n = stats.n();
    let all: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let p_of_all: Vec<f64> = all
        .iter()
        .map(|&(i, j)| stats.p_value[stats.at(i, j)])
        .collect();
    let q_of_all = benjamini_hochberg(&p_of_all);
    let shared: Vec<usize> = (0..all.len())
        .filter(|&pair| stats.donors_both[stats.at(all[pair].0, all[pair].1)] > 0)
        .collect();
    let pairs: Vec<(usize, usize)> = shared.iter().map(|&pair| all[pair]).collect();
    let index: Vec<usize> = pairs.iter().map(|&(i, j)| stats.at(i, j)).collect();
    let donors = |allele: usize| stats.donors_of[&stats.alleles[allele]].len();
    let expected = |&(a, b): &(usize, usize)| {
        if stats.n_donors == 0 {
            0.0
        } else {
            (donors(a) * donors(b)) as f64 / stats.n_donors as f64
        }
    };
    Frame::from_columns([
        (
            "allele_a",
            Column::from_strings(pairs.iter().map(|p| stats.alleles[p.0].as_str())),
        ),
        (
            "allele_b",
            Column::from_strings(pairs.iter().map(|p| stats.alleles[p.1].as_str())),
        ),
        (
            "donors_a",
            Column::from_ints(pairs.iter().map(|p| donors(p.0) as i64)),
        ),
        (
            "donors_b",
            Column::from_ints(pairs.iter().map(|p| donors(p.1) as i64)),
        ),
        (
            "donors_both",
            Column::from_ints(index.iter().map(|&k| stats.donors_both[k] as i64)),
        ),
        (
            "donors_both_expected",
            Column::from_floats(pairs.iter().map(expected)),
        ),
        (
            "phi",
            Column::from_floats(index.iter().map(|&k| stats.phi[k])),
        ),
        (
            "jaccard",
            Column::from_floats(index.iter().map(|&k| stats.jaccard[k])),
        ),
        (
            "p_value",
            Column::from_floats(index.iter().map(|&k| stats.p_value[k])),
        ),
        (
            "q_value",
            Column::from_floats(shared.iter().map(|&pair| q_of_all[pair])),
        ),
    ])
}

/// One row per allele of every cluster, with the donors carrying it.
pub fn clusters_frame(stats: &CooccurrenceStats, groups: &[Vec<String>]) -> Result<Frame> {
    let rows: Vec<(i64, &String)> = groups
        .iter()
        .enumerate()
        .flat_map(|(id, group)| group.iter().map(move |allele| (id as i64 + 1, allele)))
        .collect();
    let donors = |allele: &String| -> Vec<&str> {
        stats
            .donors_of
            .get(allele)
            .map(|set| set.iter().map(String::as_str).collect())
            .unwrap_or_default()
    };
    Frame::from_columns([
        ("group_id", Column::from_ints(rows.iter().map(|r| r.0))),
        (
            "allele",
            Column::from_strings(rows.iter().map(|r| r.1.as_str())),
        ),
        (
            "donors",
            Column::from_strings(rows.iter().map(|r| donors(r.1).join(","))),
        ),
        (
            "n_donors",
            Column::from_ints(rows.iter().map(|r| donors(r.1).len() as i64)),
        ),
    ])
}

fn log_pairs_above_threshold(stats: &CooccurrenceStats, similarity: &[f64], threshold: f64) {
    const MAX_PRINTED: usize = 20;
    let n = stats.n();
    let mut count = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            let s = similarity[i * n + j];
            if s >= threshold {
                count += 1;
                if count <= MAX_PRINTED {
                    info!("  {} — {}: {s:.3}", stats.alleles[i], stats.alleles[j]);
                }
            }
        }
    }
    info!(
        "Total edges above threshold {}: {count}",
        crate::frame::format_float(threshold)
    );
}

/// Run the command.
pub fn run(params: &CooccurrenceParams) -> Result<()> {
    inputs::check(&[Input::table(&params.input, "alleles found per donor")
        .columns(&[&params.case_column, &params.allele_column])])?;
    inputs::check_output(&params.output, &[&params.input])?;
    if let Some(clusters) = &params.clusters {
        inputs::check_output(clusters, &[&params.input, &params.output])?;
    }
    info!("Alleles that go together (phi over the donors)");
    let table = read_tsv(&params.input)?;
    info!("Loaded {} rows from input file", table.nrows());
    let stats = compute_full_stats(
        &table,
        &params.case_column,
        &params.allele_column,
        params.min_donors,
    )?;

    let edges = edges_frame(&stats)?;
    write_tsv(&params.output, &edges)?;
    info!(
        "Pairs saved to {} ({} pairs of {} alleles in {} donors)",
        params.output.display(),
        edges.nrows(),
        stats.n(),
        stats.n_donors
    );

    let similarity = stats.similarity();
    if params.debug_triangles {
        log_pairs_above_threshold(&stats, &similarity, params.min_phi);
    }

    if let Some(path) = &params.clusters {
        let groups = match params.cluster_method {
            ClusterMethod::Components => cluster::components(
                &similarity,
                &stats.alleles,
                params.min_phi,
                params.min_cluster_size,
            ),
            ClusterMethod::Hierarchical(linkage) => cluster::hierarchical(
                &similarity,
                &stats.alleles,
                params.min_phi,
                params.min_cluster_size,
                linkage,
            )?,
        };
        let frame = clusters_frame(&stats, &groups)?;
        write_tsv(path, &frame)?;
        info!(
            "Clusters saved in {} ({} groups, {} alleles)",
            path.display(),
            groups.len(),
            frame.nrows()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    // Same toy data and expectation as the upstream `cooccurrence.jl` test.
    #[test]
    fn shared_donor_counts() {
        let table = Frame::from_columns([
            (
                "case",
                Column::from_strings([
                    "D1", "D1", "D2", "D2", "D3", "D3", "D4", "D4", "D5", "D6", "D7", "D8",
                ]),
            ),
            (
                "db_name",
                Column::from_strings([
                    "A*01", "B*01", "A*01", "B*01", "A*01", "C*01", "B*01", "C*01", "B*01", "C*01",
                    "X*01", "Y*01",
                ]),
            ),
        ])
        .unwrap();
        let stats = compute_full_stats(&table, "case", "db_name", 1).unwrap();
        let edges = edges_frame(&stats).unwrap();
        assert!(edges.nrows() > 0);
        let a = edges.strs("allele_a").unwrap();
        let b = edges.strs("allele_b").unwrap();
        let row = (0..edges.nrows())
            .find(|&r| a[r].as_deref() == Some("A*01") && b[r].as_deref() == Some("B*01"))
            .unwrap();
        assert_eq!(edges.ints("donors_both").unwrap()[row], Some(2));
        // A in three, B in four of eight donors: 1.5 shared by chance.
        assert_eq!(edges.ints("donors_a").unwrap()[row], Some(3));
        assert_eq!(edges.ints("donors_b").unwrap()[row], Some(4));
        assert_eq!(
            edges.floats("donors_both_expected").unwrap()[row],
            Some(1.5)
        );
        assert_eq!(edges.names().last().map(String::as_str), Some("q_value"));
    }

    #[test]
    fn q_values_count_every_pair_compared() {
        // Two alleles always together, two never with them: six pairs are
        // compared, two of them share donors and are written.
        let table = Frame::from_columns([
            (
                "case",
                Column::from_strings(["D1", "D1", "D2", "D2", "D3", "D3", "D4", "D4"]),
            ),
            (
                "db_name",
                Column::from_strings([
                    "A*01", "B*01", "A*01", "B*01", "C*01", "D*01", "C*01", "D*01",
                ]),
            ),
        ])
        .unwrap();
        let stats = compute_full_stats(&table, "case", "db_name", 1).unwrap();
        let edges = edges_frame(&stats).unwrap();
        assert_eq!(edges.nrows(), 2);
        // Both carriers of one among the two of the other, four donors:
        // one of C(4, 2) = 6 placements; the two smallest of six p-values.
        let p = edges.floats("p_value").unwrap()[0].unwrap();
        let q = edges.floats("q_value").unwrap()[0].unwrap();
        assert!((p - 1.0 / 6.0).abs() < 1e-12, "{p}");
        assert!((q - 0.5).abs() < 1e-12, "{q}");
    }
}
