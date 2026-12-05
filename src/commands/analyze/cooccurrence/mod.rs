//! `analyze cooccurrence`: which alleles tend to occur in the same donors.

pub mod cluster;
pub mod stats;

use std::collections::HashMap;
use std::path::PathBuf;

pub use self::stats::{compute_full_stats, CooccurrenceStats};
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::tsv::{read_tsv, write_tsv};
use crate::seq::gene_of;
use crate::stats::benjamini_hochberg;

#[derive(Debug, Clone)]
pub struct CooccurrenceParams {
    pub input: PathBuf,
    /// Where the table of pairs is written.
    pub output: PathBuf,
    pub case_column: String,
    pub allele_column: String,
    pub min_donors: usize,
    pub min_phi: f64,
    /// Largest q-value of a pair that holds alleles together in a group.
    pub max_q_value: f64,
    pub debug_triangles: bool,
    pub min_group_size: usize,
    /// Where to write the alleles of every group, if anywhere.
    pub groups: Option<PathBuf>,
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

/// What is asked of a pair of alleles for the two to go together.
#[derive(Debug, Clone, Copy)]
pub struct Asked {
    /// The least phi.
    pub min_phi: f64,
    /// The largest q-value.
    pub max_q_value: f64,
}

impl Asked {
    /// Whether a pair with this phi and q-value goes together.
    pub fn reached(&self, phi: f64, q: f64) -> bool {
        phi > 0.0 && phi >= self.min_phi && q <= self.max_q_value
    }
}

/// How strongly two alleles go together for the grouping, as a matrix:
/// `max(phi, 0)`, and 0 for a pair whose q-value is above what is asked
/// and for two alleles of one gene. A chromosome has one allele of a
/// gene, so two alleles of a gene are never in a group together, however
/// well they go together.
pub fn similarity_for_groups(stats: &CooccurrenceStats, q: &[f64], asked: &Asked) -> Vec<f64> {
    let n = stats.n();
    let mut similarity = stats.similarity();
    let mut pair = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            if q[pair] > asked.max_q_value
                || gene_of(&stats.alleles[i]) == gene_of(&stats.alleles[j])
            {
                similarity[i * n + j] = 0.0;
                similarity[j * n + i] = 0.0;
            }
            pair += 1;
        }
    }
    similarity
}

/// Table of every pair of alleles that share at least one donor.
///
/// `expected` is the number of donors that would carry both if the two
/// alleles had nothing to do with each other; `q_value` is the q-value of
/// the pair ([`q_values`]). `goes_together` says that the pair is as
/// strong as the pairs of a group are asked to be, and `same_gene` that
/// the two are alleles of one gene. `group_id` is the group both alleles
/// are in, and the three
/// columns after it describe that group: the mean phi over all pairs of
/// its alleles, the donors that carry all its alleles, and the donors
/// that carry any of them.
pub fn edges_frame(
    stats: &CooccurrenceStats,
    q_of_all: &[f64],
    asked: &Asked,
    groups: &[Vec<String>],
) -> Result<Frame> {
    let n = stats.n();
    let all: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let shared: Vec<usize> = (0..all.len())
        .filter(|&pair| stats.donors_both[stats.at(all[pair].0, all[pair].1)] > 0)
        .collect();
    let number_of: HashMap<&str, usize> = stats
        .alleles
        .iter()
        .enumerate()
        .map(|(number, allele)| (allele.as_str(), number))
        .collect();
    let mut group_of: Vec<Option<usize>> = vec![None; n];
    let mut phi_mean: Vec<f64> = Vec::with_capacity(groups.len());
    let mut carry: Vec<(usize, usize)> = Vec::with_capacity(groups.len());
    for (id, group) in groups.iter().enumerate() {
        carry.push(donors_of_group(stats, group));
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
            "goes_together",
            Column::from_bools(shared.iter().map(|&pair| {
                asked.reached(
                    stats.phi[stats.at(all[pair].0, all[pair].1)],
                    q_of_all[pair],
                )
            })),
        ),
        (
            "same_gene",
            Column::from_bools(
                pairs
                    .iter()
                    .map(|p| gene_of(&stats.alleles[p.0]) == gene_of(&stats.alleles[p.1])),
            ),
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
            "group_phi_mean",
            Column::Float(
                pairs
                    .iter()
                    .map(|pair| group_of_pair(pair).map(|id| round_digits(phi_mean[id], 4)))
                    .collect(),
            ),
        ),
        (
            "group_donors_all",
            Column::Int(
                pairs
                    .iter()
                    .map(|pair| group_of_pair(pair).map(|id| carry[id].0 as i64))
                    .collect(),
            ),
        ),
        (
            "group_donors_any",
            Column::Int(
                pairs
                    .iter()
                    .map(|pair| group_of_pair(pair).map(|id| carry[id].1 as i64))
                    .collect(),
            ),
        ),
    ])
}

/// How many donors carry all alleles of a group, and how many carry any.
pub fn donors_of_group(stats: &CooccurrenceStats, group: &[String]) -> (usize, usize) {
    let mut carried: HashMap<&str, usize> = HashMap::new();
    for allele in group {
        for donor in stats.donors_of.get(allele).into_iter().flatten() {
            *carried.entry(donor.as_str()).or_default() += 1;
        }
    }
    let all = carried.values().filter(|&&n| n == group.len()).count();
    (all, carried.len())
}

/// One row per allele of every group, with its gene and the donors that
/// carry it.
pub fn groups_frame(stats: &CooccurrenceStats, groups: &[Vec<String>]) -> Result<Frame> {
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
            "gene",
            Column::from_strings(rows.iter().map(|r| gene_of(r.1))),
        ),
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
    if let Some(groups) = &params.groups {
        inputs::check_output(groups, &[&params.input, &params.output])?;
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
    let asked = Asked {
        min_phi: params.min_phi,
        max_q_value: params.max_q_value,
    };
    let similarity = similarity_for_groups(&stats, &q, &asked);
    let groups = cluster::groups(
        &similarity,
        &stats.alleles,
        params.min_phi,
        params.min_group_size,
    );
    let edges = edges_frame(&stats, &q, &asked, &groups)?;
    write_tsv(&params.output, &edges)?;
    info!(
        "Pairs saved to {} ({} pairs of {} alleles in {} donors)",
        params.output.display(),
        edges.nrows(),
        stats.n(),
        stats.n_donors,
    );
    let sizes = groups.iter().map(Vec::len);
    match (sizes.clone().min(), sizes.max()) {
        (Some(least), Some(most)) => info!(
            "Groups: {} of {} alleles, with {} alleles in all. Every two alleles of a group go together (phi of {} or more{}), and a group has one allele of a gene",
            groups.len(),
            if least == most {
                least.to_string()
            } else {
                format!("{least} to {most}")
            },
            groups.iter().map(Vec::len).sum::<usize>(),
            crate::frame::format_float(params.min_phi),
            if params.max_q_value < 1.0 {
                format!(
                    ", q-value of {} or less",
                    crate::frame::format_float(params.max_q_value)
                )
            } else {
                String::new()
            },
        ),
        _ => info!(
            "Groups: none of {} alleles or more",
            params.min_group_size
        ),
    }
    let same_gene = same_gene_together(&stats, &q, &asked);
    if same_gene > 0 {
        info!(
            "Alleles of one gene that go together: {same_gene} pairs (column same_gene). They are in no group together: the gene is there twice on a chromosome, or one of the two is no allele"
        );
    }

    if params.debug_triangles {
        log_pairs_above_threshold(&stats, &similarity, params.min_phi);
    }

    if let Some(path) = &params.groups {
        let frame = groups_frame(&stats, &groups)?;
        write_tsv(path, &frame)?;
        info!(
            "Groups saved in {} ({} groups, {} alleles)",
            path.display(),
            groups.len(),
            frame.nrows()
        );
    }
    Ok(())
}

/// How many pairs of alleles of one gene go together as strongly as the
/// pairs of a group.
fn same_gene_together(stats: &CooccurrenceStats, q: &[f64], asked: &Asked) -> usize {
    let n = stats.n();
    let mut pair = 0;
    let mut count = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            if gene_of(&stats.alleles[i]) == gene_of(&stats.alleles[j])
                && asked.reached(stats.phi[stats.at(i, j)], q[pair])
            {
                count += 1;
            }
            pair += 1;
        }
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The table of pairs with the groups of the alleles, as the command
    /// makes it.
    fn pairs_with_groups(
        stats: &CooccurrenceStats,
        min_phi: f64,
        max_q_value: f64,
        min_size: usize,
    ) -> Frame {
        let q = q_values(stats);
        let asked = Asked {
            min_phi,
            max_q_value,
        };
        let similarity = similarity_for_groups(stats, &q, &asked);
        let groups = cluster::groups(&similarity, &stats.alleles, min_phi, min_size);
        edges_frame(stats, &q, &asked, &groups).unwrap()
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
            [
                "q_value",
                "goes_together",
                "same_gene",
                "group_id",
                "group_phi_mean",
                "group_donors_all",
                "group_donors_any"
            ]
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

        // Each of the two pairs is a group of its own; the phi of the pair
        // is the mean of the group, and both donors of a group carry all
        // of it.
        assert_eq!(edges.ints("group_id").unwrap(), [Some(1), Some(2)]);
        assert_eq!(
            edges.floats("group_phi_mean").unwrap(),
            [Some(1.0), Some(1.0)]
        );
        assert_eq!(edges.ints("group_donors_all").unwrap(), [Some(2), Some(2)]);
        assert_eq!(edges.ints("group_donors_any").unwrap(), [Some(2), Some(2)]);
        // With pairs that chance explains left out (q is 0.5 here), and
        // with groups of three alleles or more, no group is left.
        for (max_q_value, min_size) in [(0.05, 2), (1.0, 3)] {
            let none = pairs_with_groups(&stats, 0.5, max_q_value, min_size);
            assert_eq!(none.ints("group_id").unwrap(), [None, None]);
            assert_eq!(none.floats("group_phi_mean").unwrap(), [None, None]);
            assert_eq!(none.ints("group_donors_all").unwrap(), [None, None]);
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
                    format!(
                        "{} of {}",
                        cell("group_donors_all", row),
                        cell("group_donors_any", row)
                    ),
                    cell("phi", row),
                )
            })
            .collect();
        let of = |pair: &str| rows.iter().find(|row| row.0 == pair).unwrap().clone();
        // One group of the three: every two of them go together (the phi
        // of A with C is 0.5 exactly). Three donors carry all three, and
        // five carry any of them.
        assert_eq!(of("A*01-B*01").1, "1");
        assert_eq!(of("A*01-B*01").2, "3 of 5");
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

    #[test]
    fn two_alleles_of_a_gene_are_in_no_group_together() {
        // A*01 and A*02 are carried by the same four donors, as is B*01:
        // a group has one allele of gene A. The first allele goes into the
        // group with B, and the pair of the two alleles of A is marked.
        let mut cases = Vec::new();
        let mut names = Vec::new();
        for donor in ["D1", "D2", "D3", "D4"] {
            for name in ["A*01", "A*02", "B*01"] {
                cases.push(donor);
                names.push(name);
            }
        }
        for (donor, name) in [
            ("D5", "X*01"),
            ("D6", "X*01"),
            ("D7", "Y*01"),
            ("D8", "Y*01"),
        ] {
            cases.push(donor);
            names.push(name);
        }
        let table = Frame::from_columns([
            ("case", Column::from_strings(cases)),
            ("db_name", Column::from_strings(names)),
        ])
        .unwrap();
        let stats = compute_full_stats(&table, "case", "db_name", 1).unwrap();
        let q = q_values(&stats);
        let asked = Asked {
            min_phi: 0.5,
            max_q_value: 1.0,
        };
        let similarity = similarity_for_groups(&stats, &q, &asked);
        let groups = cluster::groups(&similarity, &stats.alleles, 0.5, 2);
        assert_eq!(groups, vec![vec!["A*01", "B*01"]]);
        let edges = edges_frame(&stats, &q, &asked, &groups).unwrap();
        let a = edges.strs("allele_a").unwrap();
        let b = edges.strs("allele_b").unwrap();
        let row = |x: &str, y: &str| {
            (0..edges.nrows())
                .find(|&r| a[r].as_deref() == Some(x) && b[r].as_deref() == Some(y))
                .unwrap()
        };
        let yes_or_no = |name: &str| match edges.column(name).unwrap() {
            Column::Bool(values) => values.clone(),
            _ => panic!("{name} is not true or false"),
        };
        let same = yes_or_no("same_gene");
        assert_eq!(same[row("A*01", "A*02")], Some(true));
        assert_eq!(same[row("A*01", "B*01")], Some(false));
        // All three pairs go together; one of them is the group.
        let together = yes_or_no("goes_together");
        for (x, y) in [("A*01", "A*02"), ("A*01", "B*01"), ("A*02", "B*01")] {
            assert_eq!(together[row(x, y)], Some(true));
        }
        let group = edges.ints("group_id").unwrap();
        assert_eq!(group[row("A*01", "A*02")], None);
        assert_eq!(group[row("A*01", "B*01")], Some(1));
        assert_eq!(group[row("A*02", "B*01")], None);
        assert_eq!(donors_of_group(&stats, &groups[0]), (4, 4));
    }
}
