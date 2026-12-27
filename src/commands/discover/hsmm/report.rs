//! What is reported of the D genes that were found: their names, how
//! their reads compare, and which of them pass the thresholds.

use std::cmp::Reverse;
use std::collections::HashMap;

use super::HsmmParams;
use crate::columns;
use crate::columns::counts::VariantColumns;
use crate::distance::levenshtein_within;
use crate::error::Result;
use crate::filters::{GermlineFilter, MinThreshold};
use crate::frame::{Column, Frame};
use crate::seq::{gene_of, Allele, Names};

/// How the collapsed detections name donor, gene, sequence and its name.
pub const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    donor: "donor",
    gene: "gene",
    name: "allele_name",
    sequence: "sequence",
};

/// The same with the nearest database allele in the place of the name,
/// as the evidence needs it.
pub const BY_NEAREST: VariantColumns<'static> = VariantColumns {
    name: "nearest_db",
    ..COLUMNS
};

/// The table as it is written ([`crate::columns`]). Whether a sequence is
/// in the database is said by its distance (0) and by its name.
pub fn written(collapsed: &Frame, db: &[Allele]) -> Result<Frame> {
    let mut collapsed = collapsed.clone();
    let alleles: Vec<(&str, &str)> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    columns::add_differences(
        &mut collapsed,
        &alleles,
        ("nearest_db", "sequence", "nearest_db_dist"),
    )?;
    columns::published(
        &collapsed,
        &[
            ("nearest_db", columns::NEAREST_ALLELE),
            ("nearest_db_dist", columns::DB_DISTANCE),
        ],
        &[],
    )
}

/// Add names, heptamer probabilities, gene and, where the genes are
/// known, `ratio`. Returns whether they are.
///
/// A sequence of the database has its name there (of alleles with one
/// sequence, that of the first); any other is named after its nearest
/// allele. The names are given by [`Names`], so that one name stands for
/// one sequence and the order of the rows decides nothing.
pub fn annotate(collapsed: &mut Frame, db: &[Allele]) -> Result<bool> {
    let nearest = collapsed.written("nearest_db")?;
    let sequence = collapsed.written("sequence")?;
    let names = Names::of_database(db).name_all(
        nearest
            .iter()
            .zip(&sequence)
            .map(|(nearest, sequence)| (nearest.as_str(), sequence.as_str())),
    );
    collapsed.push_column("allele_name", Column::from_strings(names))?;

    for (source, target) in [
        ("heptamer_logp_pre", "heptamer_prob_pre"),
        ("heptamer_logp_post", "heptamer_prob_post"),
    ] {
        let probabilities: Vec<f64> = collapsed
            .floats(source)?
            .into_iter()
            .map(|l| l.filter(|l| l.is_finite()).map_or(0.0, f64::exp))
            .collect();
        collapsed.push_column(target, Column::from_floats(probabilities))?;
    }

    let genes: Vec<String> = nearest
        .iter()
        .map(|n| {
            if n.is_empty() {
                String::new()
            } else {
                gene_of(n).to_string()
            }
        })
        .collect();
    // Of a table without rows, the names of the database tell: so its
    // header is that of a table with rows.
    let any_gene = if genes.is_empty() {
        db.iter().any(|allele| !gene_of(&allele.name).is_empty())
    } else {
        genes.iter().any(|g| !g.is_empty())
    };
    collapsed.push_column("gene", Column::from_strings(genes))?;
    if any_gene {
        let count: Vec<i64> = collapsed
            .ints("count")?
            .iter()
            .map(|c| c.unwrap_or(0))
            .collect();
        let groups = genes_in_wells(collapsed, &count)?;
        let ratio = shares_of_largest(&groups, &count);
        collapsed.push_column("ratio", Column::from_floats(ratio))?;
    }
    Ok(any_gene)
}

/// A sequence with more differences than this from every known allele is
/// one of a gene that is not in the database. Chosen: of the 42 pairs of
/// alleles of one gene among the human D alleles of KIARVA, 41 are at
/// most three bases apart.
const SAME_GENE: usize = 3;

/// The gene every row belongs to in its well, as a number: rows of one
/// gene and well have the same. The reads of a sequence are held against
/// the best of its gene.
///
/// The gene of a sequence is that of the nearest allele, as long as it is
/// near enough to be an allele of it. The nearest of a gene that is not
/// in the database is merely the least unlike, and how often that is read
/// says nothing of the new gene. Such a sequence is of the gene of the
/// sequence with more reads in the well that it is near to, or, when
/// there is none, it is itself the first of a gene. So a misread new gene
/// is still held against the new gene.
fn genes_in_wells(collapsed: &Frame, count: &[i64]) -> Result<Vec<usize>> {
    let sequence = collapsed.written("sequence")?;
    let gene = collapsed.written("gene")?;
    let apart = collapsed.ints("nearest_db_dist")?;
    let mut group = vec![0; count.len()];
    let mut groups = 0;
    for rows in collapsed.group_by(&["well", "donor"])?.iter() {
        let mut most_first: Vec<usize> = rows.to_vec();
        most_first.sort_by_key(|&row| (Reverse(count[row]), sequence[row].as_str()));
        let mut of_gene: HashMap<&str, usize> = HashMap::new();
        for (at, &row) in most_first.iter().enumerate() {
            let is_known = apart[row].is_some_and(|apart| apart <= SAME_GENE as i64);
            let found = if is_known {
                of_gene.get(gene[row].as_str()).copied()
            } else {
                most_first[..at]
                    .iter()
                    .find(|&&other| are_near(&sequence[row], &sequence[other]))
                    .map(|&other| group[other])
            };
            group[row] = found.unwrap_or_else(|| {
                groups += 1;
                groups
            });
            if is_known {
                of_gene.insert(&gene[row], group[row]);
            }
        }
    }
    Ok(group)
}

/// Whether two sequences are near enough to be alleles of one gene.
fn are_near(one: &str, other: &str) -> bool {
    levenshtein_within(one.as_bytes(), other.as_bytes(), SAME_GENE).is_some()
}

/// Every count as a share of the largest of its group.
fn shares_of_largest(groups: &[usize], count: &[i64]) -> Vec<f64> {
    let mut largest: HashMap<usize, i64> = HashMap::new();
    for (&group, &count) in groups.iter().zip(count) {
        let most = largest.entry(group).or_default();
        *most = (*most).max(count);
    }
    groups
        .iter()
        .zip(count)
        .map(|(group, &count)| count as f64 / largest[group].max(1) as f64)
        .collect()
}

/// Apply the thresholds on what is reported.
pub fn apply_output_filters(
    collapsed: &mut Frame,
    params: &HsmmParams,
    any_gene: bool,
) -> Result<()> {
    if any_gene {
        GermlineFilter::new()
            .with(MinThreshold::new(
                "count",
                params.min_count as f64,
                "--min-count",
            ))
            .with(MinThreshold::new("ratio", params.min_ratio, "--min-ratio"))
            .apply(collapsed)?;
    }

    let mut heptamer_filter = GermlineFilter::new();
    if params.min_heptamer_prob_pre > 0.0 {
        heptamer_filter.push(MinThreshold::new(
            "heptamer_prob_pre",
            params.min_heptamer_prob_pre,
            "--min-heptamer-prob-pre",
        ));
    }
    if params.min_heptamer_prob_post > 0.0 {
        heptamer_filter.push(MinThreshold::new(
            "heptamer_prob_post",
            params.min_heptamer_prob_post,
            "--min-heptamer-prob-post",
        ));
    }
    heptamer_filter.apply(collapsed)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequences_are_named_by_their_bases() {
        let db = [
            Allele::new("IGHD1-1*01", "GGTACAACTGGA"),
            // The same bases under a second name: the first is used.
            Allele::new("IGHD1-1*02", "GGTACAACTGGA"),
        ];
        let rows = |order: [usize; 3]| {
            let sequences = ["GGTACAACTGGA", "GGTACATCTGGA", "GGTACAACTGGT"];
            let mut frame = Frame::from_columns([
                ("well", Column::from_strings(["1"; 3])),
                ("donor", Column::from_strings(["D1"; 3])),
                (
                    "sequence",
                    Column::from_strings(order.map(|row| sequences[row])),
                ),
                (
                    "count",
                    Column::from_ints(order.map(|row| 10 * (row as i64 + 1))),
                ),
                ("nearest_db", Column::from_strings(["IGHD1-1*01"; 3])),
                (
                    "nearest_db_dist",
                    Column::from_ints(order.map(|row| i64::from(row > 0))),
                ),
                ("heptamer_logp_pre", Column::from_floats([-1.0; 3])),
                ("heptamer_logp_post", Column::from_floats([-1.0; 3])),
            ])
            .unwrap();
            assert!(annotate(&mut frame, &db).unwrap());
            let mut named: Vec<(String, String)> = frame
                .written("sequence")
                .unwrap()
                .into_iter()
                .zip(frame.written("allele_name").unwrap())
                .collect();
            named.sort();
            named
        };
        let named = rows([0, 1, 2]);
        assert_eq!(named[0].1, "IGHD1-1*01");
        // The two others are named after the nearest allele, each with
        // digits of its own.
        assert!(named[1].1.starts_with("IGHD1-1*01_S"), "{}", named[1].1);
        assert!(named[2].1.starts_with("IGHD1-1*01_S"), "{}", named[2].1);
        assert_ne!(named[1].1, named[2].1);
        // The same rows in another order have the same names.
        assert_eq!(rows([2, 0, 1]), named);
        assert_eq!(rows([1, 2, 0]), named);
    }

    #[test]
    fn a_new_gene_is_not_held_against_the_reads_of_the_gene_it_is_least_unlike() {
        // A known gene with 250 reads, its new allele a base away and a
        // misread one; a new gene with 45 reads, and a misread one of
        // that. The new gene is nearest to the known one, at 9 bases.
        let rows = [
            ("GGTACAACTGGA", 250, 0),
            ("GGTACATCTGGA", 100, 1),
            ("GGTACATCTGGT", 12, 2),
            ("TTGCCGATAGCC", 45, 9),
            ("TTGCCGATAGCA", 9, 9),
        ];
        let frame = Frame::from_columns([
            ("well", Column::from_strings(["1"; 5])),
            ("donor", Column::from_strings(["D1"; 5])),
            ("gene", Column::from_strings(["IGHD1-1"; 5])),
            ("sequence", Column::from_strings(rows.map(|row| row.0))),
            ("nearest_db_dist", Column::from_ints(rows.map(|row| row.2))),
        ])
        .unwrap();
        let count = rows.map(|row| row.1);
        let ratio = shares_of_largest(&genes_in_wells(&frame, &count).unwrap(), &count);
        assert_eq!(ratio, [1.0, 0.4, 0.048, 1.0, 0.2]);
    }
}
