//! `analyze cooccurrence`: which alleles tend to occur in the same donors.

pub mod cluster;
pub mod stats;

use std::path::PathBuf;

pub use self::cluster::ClusterMethod;
pub use self::stats::{compute_full_stats, CooccurrenceStats};
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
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
    /// Largest q-value of a pair that holds alleles together in a group.
    pub max_q_value: f64,
    pub debug_triangles: bool,
    pub min_cluster_size: usize,
    /// Where to write clusters; no clustering when absent.
    pub clusters: Option<PathBuf>,
}

/// The q-value of every pair of alleles, in the order of the pairs
/// `(i, j)` with `i < j`: the p-value adjusted (Benjamini-Hochberg) for
/// all pairs compared, those without a shared donor included.
pub fn q_values(stats: &CooccurrenceStats) -> Vec<f64> {
    let n = stats.n();
    let p_of_all: Vec<f64> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .map(|(i, j)| stats.p_value[stats.at(i, j)])
        .collect();
    benjamini_hochberg(&p_of_all)
}

/// How strongly two alleles go together for the grouping, as a matrix:
/// `max(phi, 0)`, and 0 for a pair whose q-value is above `max_q_value`.
pub fn similarity_for_groups(stats: &CooccurrenceStats, q: &[f64], max_q_value: f64) -> Vec<f64> {
    let n = stats.n();
    let mut similarity = stats.similarity();
    let mut pair = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            if q[pair] > max_q_value {
                similarity[i * n + j] = 0.0;
                similarity[j * n + i] = 0.0;
            }
            pair += 1;
        }
    }
    similarity
}

/// The groups the alleles were put in, as the table of pairs tells them.
pub struct Grouping<'a> {
    pub groups: &'a [Vec<String>],
    /// How strongly two alleles go together for the grouping
    /// ([`similarity_for_groups`]) and from which strength on a pair counts.
    pub similarity: &'a [f64],
    pub min_phi: f64,
}

/// Table of every pair of alleles that share at least one donor.
///
/// `expected` is the number of donors that would carry both if the two
/// alleles had nothing to do with each other; `q_value` is the q-value of
/// the pair ([`q_values`]). `group_id` is the group both alleles are in,
/// `joins_group` whether the pair is one of those that hold it together,
/// and `group_phi_mean` the mean phi over all pairs of alleles of the
/// group, those without a shared donor included.
pub fn edges_frame(
    stats: &CooccurrenceStats,
    q_of_all: &[f64],
    grouping: &Grouping<'_>,
) -> Result<Frame> {
    let n = stats.n();
    let all: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let shared: Vec<usize> = (0..all.len())
        .filter(|&pair| stats.donors_both[stats.at(all[pair].0, all[pair].1)] > 0)
        .collect();
    let number_of: std::collections::HashMap<&str, usize> = stats
        .alleles
        .iter()
        .enumerate()
        .map(|(number, allele)| (allele.as_str(), number))
        .collect();
    let mut group_of: Vec<Option<usize>> = vec![None; n];
    let mut phi_mean: Vec<f64> = Vec::with_capacity(grouping.groups.len());
    for (id, group) in grouping.groups.iter().enumerate() {
        let members: Vec<usize> = group
            .iter()
            .map(|allele| number_of[allele.as_str()])
            .collect();
        for &member in &members {
            group_of[member] = Some(id);
        }
        let mut sum = 0.0;
        let mut count = 0usize;
        for (at, &a) in members.iter().enumerate() {
            for &b in &members[at + 1..] {
                sum += stats.phi[stats.at(a, b)];
                count += 1;
            }
        }
        phi_mean.push(if count == 0 { 0.0 } else { sum / count as f64 });
    }
    let group_of_pair =
        |&(a, b): &(usize, usize)| group_of[a].filter(|id| group_of[b] == Some(*id));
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
        (
            "group_id",
            Column::Int(
                pairs
                    .iter()
                    .map(|pair| group_of_pair(pair).map(|id| id as i64 + 1))
                    .collect(),
            ),
        ),
        (
            "joins_group",
            Column::from_bools(pairs.iter().map(|pair| {
                group_of_pair(pair).is_some()
                    && grouping.similarity[stats.at(pair.0, pair.1)] >= grouping.min_phi
            })),
        ),
        (
            "group_phi_mean",
            Column::Float(
                pairs
                    .iter()
                    .map(|pair| group_of_pair(pair).map(|id| round_digits(phi_mean[id], 4)))
                    .collect(),
            ),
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

    let q = q_values(&stats);
    let similarity = similarity_for_groups(&stats, &q, params.max_q_value);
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
    let edges = edges_frame(
        &stats,
        &q,
        &Grouping {
            groups: &groups,
            similarity: &similarity,
            min_phi: params.min_phi,
        },
    )?;
    write_tsv(&params.output, &edges)?;
    info!(
        "Pairs saved to {} ({} pairs of {} alleles in {} donors; {} groups of {} alleles or more)",
        params.output.display(),
        edges.nrows(),
        stats.n(),
        stats.n_donors,
        groups.len(),
        params.min_cluster_size
    );

    if params.debug_triangles {
        log_pairs_above_threshold(&stats, &similarity, params.min_phi);
    }

    if let Some(path) = &params.clusters {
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

    /// The table of pairs with the groups of connected alleles, as the
    /// command makes it.
    fn pairs_with_groups(
        stats: &CooccurrenceStats,
        min_phi: f64,
        max_q_value: f64,
        min_size: usize,
    ) -> Frame {
        let q = q_values(stats);
        let similarity = similarity_for_groups(stats, &q, max_q_value);
        let groups = cluster::components(&similarity, &stats.alleles, min_phi, min_size);
        edges_frame(
            stats,
            &q,
            &Grouping {
                groups: &groups,
                similarity: &similarity,
                min_phi,
            },
        )
        .unwrap()
    }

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
        let edges = pairs_with_groups(&stats, 0.5, 1.0, 2);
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
        assert_eq!(
            edges.names()[9..],
            ["q_value", "group_id", "joins_group", "group_phi_mean"]
        );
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
        let edges = pairs_with_groups(&stats, 0.5, 1.0, 2);
        assert_eq!(edges.nrows(), 2);
        // Both carriers of one among the two of the other, four donors:
        // one of C(4, 2) = 6 placements; the two smallest of six p-values.
        let p = edges.floats("p_value").unwrap()[0].unwrap();
        let q = edges.floats("q_value").unwrap()[0].unwrap();
        assert!((p - 1.0 / 6.0).abs() < 1e-12, "{p}");
        assert!((q - 0.5).abs() < 1e-12, "{q}");

        // Each of the two pairs is a group of its own, held together by
        // that pair; the phi of the pair is the mean of the group.
        assert_eq!(edges.ints("group_id").unwrap(), [Some(1), Some(2)]);
        let joins = |frame: &Frame| -> Vec<Option<bool>> {
            match frame.column("joins_group").unwrap() {
                Column::Bool(values) => values.clone(),
                _ => panic!("joins_group is not true or false"),
            }
        };
        assert_eq!(joins(&edges), [Some(true), Some(true)]);
        assert_eq!(
            edges.floats("group_phi_mean").unwrap(),
            [Some(1.0), Some(1.0)]
        );
        // With pairs that chance explains left out (q is 0.5 here), and
        // with groups of three alleles or more, no group is left.
        for (max_q_value, min_size) in [(0.05, 2), (1.0, 3)] {
            let none = pairs_with_groups(&stats, 0.5, max_q_value, min_size);
            assert_eq!(none.ints("group_id").unwrap(), [None, None]);
            assert_eq!(joins(&none), [Some(false), Some(false)]);
            assert_eq!(none.floats("group_phi_mean").unwrap(), [None, None]);
        }
    }

    #[test]
    fn every_pair_of_a_group_names_the_group_and_its_mean() {
        // A and B always together; C with both in three of its four donors.
        let table = Frame::from_columns([
            (
                "case",
                Column::from_strings([
                    "D1", "D1", "D1", "D2", "D2", "D2", "D3", "D3", "D3", "D4", "D4", "D5", "D6",
                    "D7", "D8",
                ]),
            ),
            (
                "db_name",
                Column::from_strings([
                    "A*01", "B*01", "C*01", "A*01", "B*01", "C*01", "A*01", "B*01", "C*01", "A*01",
                    "B*01", "C*01", "X*01", "X*01", "X*01",
                ]),
            ),
        ])
        .unwrap();
        let stats = compute_full_stats(&table, "case", "db_name", 1).unwrap();
        let edges = pairs_with_groups(&stats, 0.5, 1.0, 2);
        let cell = |column: &str, row: usize| -> String {
            let value = edges.column(column).unwrap().iter().nth(row).unwrap();
            if value.is_missing() {
                String::new()
            } else {
                value.julia_string()
            }
        };
        let rows: Vec<(String, String, String, String)> = (0..edges.nrows())
            .map(|row| {
                (
                    format!("{}-{}", cell("allele_a", row), cell("allele_b", row)),
                    cell("group_id", row),
                    cell("joins_group", row),
                    cell("phi", row),
                )
            })
            .collect();
        let of = |pair: &str| rows.iter().find(|row| row.0 == pair).unwrap().clone();
        // One group of the three; the phi of A with C is 0.5 exactly, so
        // that pair joins as well as the pair A with B.
        assert_eq!(of("A*01-B*01").1, "1");
        assert_eq!(of("A*01-B*01").2, "true");
        assert_eq!(of("A*01-C*01").1, "1");
        // Every pair of the group carries the same mean: that of the three.
        let means: Vec<String> = (0..edges.nrows())
            .filter(|&row| cell("group_id", row) == "1")
            .map(|row| cell("group_phi_mean", row))
            .collect();
        assert_eq!(means.len(), 3);
        assert!(means.iter().all(|mean| *mean == means[0]), "{means:?}");
        let phis: f64 = ["A*01-B*01", "A*01-C*01", "B*01-C*01"]
            .iter()
            .map(|pair| of(pair).3.parse::<f64>().unwrap())
            .sum();
        assert!((means[0].parse::<f64>().unwrap() - phis / 3.0).abs() < 1e-4);
    }
}
