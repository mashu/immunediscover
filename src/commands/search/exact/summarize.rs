//! Turning collapsed match rows into per-allele counts and ratios.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::columns::counts::CountThresholds;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::error::Result;
use crate::frame::{format_float, round_digits, Column, Frame};
use crate::seq::gene_of;
use crate::{info, warn};

/// Thresholds applied to the per-allele counts.
pub struct CountFilters<'a> {
    pub thresholds: CountThresholds,
    /// Alleles or genes exempt from the ratio thresholds.
    pub expected: &'a HashMap<String, f64>,
    /// Maximum number of flank variants reported per allele sequence.
    pub top: usize,
}

fn text(frame: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(frame
        .strs(name)?
        .iter()
        .map(|c| c.clone().unwrap_or_default())
        .collect())
}

fn ints(frame: &Frame, name: &str) -> Result<Vec<i64>> {
    Ok(frame.ints(name)?.iter().map(|c| c.unwrap_or(0)).collect())
}

/// How `search exact` tables name donor, gene and allele.
pub const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "db_name",
    sequence: "sequence",
};

/// Add `count`, `gene`, optional `isin_db`, `full_ratio` and `ratio` to the
/// collapsed rows (which already carry `full_count`).
pub fn add_counts_and_ratios(
    collapsed: &Frame,
    known_sequences: Option<&HashSet<String>>,
) -> Result<Frame> {
    let mut frame = collapsed.clone();
    let full_count = ints(&frame, "full_count")?;

    // `count`: reads per allele sequence, regardless of flanks.
    let count = allele_counts(&frame, &COLUMNS, &full_count)?;
    frame.push_column("count", Column::from_ints(count.iter().copied()))?;

    let gene: Vec<String> = text(&frame, "db_name")?
        .iter()
        .map(|n| gene_of(n).to_string())
        .collect();
    frame.push_column("gene", Column::from_strings(gene))?;

    if let Some(known) = known_sequences {
        info!("Adding the column in_compared_fasta");
        let labels = text(&frame, "sequence")?.into_iter().map(|s| {
            if known.contains(&s) {
                ""
            } else {
                "Novel"
            }
        });
        frame.push_column("isin_db", Column::from_strings(labels))?;
    }

    let full_ratio = ratio_to_gene_max(&frame, &COLUMNS, &full_count)?;
    let ratio = ratio_to_gene_max(&frame, &COLUMNS, &count)?;
    frame.push_column("full_ratio", Column::from_floats(full_ratio))?;
    frame.push_column("ratio", Column::from_floats(ratio))?;
    Ok(frame)
}

/// Whether a row is exempt from the ratio thresholds: its allele or its
/// gene is listed in the expectation table (`--allele-thresholds`), which
/// gives it a threshold of its own.
fn exempt(filters: &CountFilters<'_>, db_name: &str, gene: &str) -> bool {
    filters.expected.contains_key(db_name) || filters.expected.contains_key(gene)
}

/// What is said, once, of the alleles the ratio thresholds were not
/// applied to. Alleles are named, donors are not: a message per row and
/// donor fills the log of a run, which is passed on more readily than a
/// result table.
fn exempt_message(alleles: &BTreeSet<String>) -> String {
    const NAMED: usize = 8;
    let mut named: Vec<&str> = alleles.iter().take(NAMED).map(String::as_str).collect();
    let more = alleles.len().saturating_sub(NAMED);
    let rest = format!("{more} more");
    if more > 0 {
        named.push(&rest);
    }
    format!(
        "--min-ratio and --min-full-ratio are not applied to {} allele(s) listed, by name or by gene, in the table of --allele-thresholds: {}",
        alleles.len(),
        named.join(", ")
    )
}

/// The alleles with reads enough (`--min-count`, `--min-ratio`) of which
/// no version of the neighbouring bases has reads enough
/// (`--min-full-count`, `--min-full-ratio`): they are not reported.
/// Every allele with the donors it happened in.
fn lost_at_the_neighbouring_bases(
    frame: &Frame,
    filters: &CountFilters<'_>,
) -> Result<BTreeMap<String, BTreeSet<String>>> {
    let thresholds = filters.thresholds;
    let (count, full_count) = (ints(frame, "count")?, ints(frame, "full_count")?);
    let (ratio, full_ratio) = (frame.floats("ratio")?, frame.floats("full_ratio")?);
    let (db_name, gene, case) = (
        text(frame, "db_name")?,
        text(frame, "gene")?,
        text(frame, "case")?,
    );
    let at_least = |value: Option<f64>, least: f64| value.unwrap_or(f64::NAN) >= least;
    let mut lost: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for rows in frame.group_by(&COLUMNS.allele())?.iter() {
        let first = rows[0];
        let exempt = exempt(filters, &db_name[first], &gene[first]);
        let (min_ratio, min_full_ratio) = if exempt {
            (0.0, 0.0)
        } else {
            (thresholds.min_ratio, thresholds.min_full_ratio)
        };
        let enough = count[first] >= thresholds.min_count && at_least(ratio[first], min_ratio);
        let a_version_passes = rows.iter().any(|&row| {
            full_count[row] >= thresholds.min_full_count
                && at_least(full_ratio[row], min_full_ratio)
        });
        if enough && !a_version_passes {
            lost.entry(db_name[first].clone())
                .or_default()
                .insert(case[first].clone());
        }
    }
    Ok(lost)
}

/// What is said of the alleles of [`lost_at_the_neighbouring_bases`].
/// Alleles are named, donors are counted.
fn lost_message(lost: &BTreeMap<String, BTreeSet<String>>, thresholds: &CountThresholds) -> String {
    const NAMED: usize = 8;
    let times: usize = lost.values().map(BTreeSet::len).sum();
    let mut named: Vec<String> = lost
        .iter()
        .take(NAMED)
        .map(|(allele, donors)| format!("{allele} in {}", donors.len()))
        .collect();
    if lost.len() > NAMED {
        named.push(format!("{} more alleles", lost.len() - NAMED));
    }
    let share = |x: f64| format_float(round_digits(x, 4));
    format!(
        "{times} time(s) an allele passes --min-count {} and --min-ratio {} in a donor but is not reported: its reads disagree on the bases next to it, and no version of them passes --min-full-count {} and --min-full-ratio {}. Lower these two to report such alleles (allele and number of donors: {})",
        thresholds.min_count,
        share(thresholds.min_ratio),
        thresholds.min_full_count,
        share(thresholds.min_full_ratio),
        named.join(", ")
    )
}

/// Sort, apply count/ratio thresholds, and number flank variants.
pub fn filter_and_rank(frame: &Frame, filters: &CountFilters<'_>) -> Result<Frame> {
    let mut kept = sort_variants(frame, &COLUMNS)?;
    let lost = lost_at_the_neighbouring_bases(&kept, filters)?;
    if !lost.is_empty() {
        warn!("{}", lost_message(&lost, &filters.thresholds));
    }

    // First the flank versions, then the sequences, each level with its
    // own thresholds.
    let thresholds = filters.thresholds;
    let levels = [
        (
            "full_count",
            "full_ratio",
            thresholds.min_full_count,
            thresholds.min_full_ratio,
        ),
        ("count", "ratio", thresholds.min_count, thresholds.min_ratio),
    ];
    // The alleles the ratio thresholds were not applied to.
    let mut exempted: BTreeSet<String> = BTreeSet::new();
    for (count_column, ratio_column, min_count, min_ratio) in levels {
        let counts = ints(&kept, count_column)?;
        let ratios = kept.floats(ratio_column)?;
        let db_name = text(&kept, "db_name")?;
        let gene = text(&kept, "gene")?;
        let mask: Vec<bool> = (0..kept.nrows())
            .map(|row| {
                let least = if exempt(filters, &db_name[row], &gene[row]) {
                    exempted.insert(db_name[row].clone());
                    0.0
                } else {
                    min_ratio
                };
                counts[row] >= min_count && ratios[row].unwrap_or(f64::NAN) >= least
            })
            .collect();
        kept = kept.filter(&mask);
    }
    if !exempted.is_empty() {
        info!("{}", exempt_message(&exempted));
    }

    let ranked = rank_variants(&kept, &COLUMNS, filters.top)?;
    main_columns_first(&ranked)
}

/// Identification and count columns first, flanks after them.
fn main_columns_first(frame: &Frame) -> Result<Frame> {
    const MAIN: [&str; 8] = [
        "well",
        "case",
        "gene",
        "db_name",
        "count",
        "full_count",
        "ratio",
        "full_ratio",
    ];
    let mut order: Vec<String> = MAIN.iter().map(|c| c.to_string()).collect();
    order.extend(
        frame
            .names()
            .iter()
            .filter(|name| !MAIN.contains(&name.as_str()))
            .cloned(),
    );
    frame.select(&order)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_exempt_alleles_are_named_once_and_no_donor_is() {
        let alleles: BTreeSet<String> = ["IGHV1-2*02", "IGHV3-48*01", "IGHV3-48*03"]
            .iter()
            .map(|name| name.to_string())
            .collect();
        assert_eq!(
            exempt_message(&alleles),
            "--min-ratio and --min-full-ratio are not applied to 3 allele(s) listed, by name or by gene, in the table of --allele-thresholds: IGHV1-2*02, IGHV3-48*01, IGHV3-48*03"
        );
        // Many alleles are counted, not listed.
        let many: BTreeSet<String> = (1..=11).map(|n| format!("IGHV1-2*{n:02}")).collect();
        let message = exempt_message(&many);
        assert!(message.contains("11 allele(s)"), "{message}");
        assert!(message.ends_with("IGHV1-2*08, 3 more"), "{message}");
    }

    #[test]
    fn an_allele_lost_at_the_neighbouring_bases_is_said_with_its_number_of_donors() {
        let mut lost: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for donor in ["D1", "D2"] {
            lost.entry("IGHV1-2*02".to_string())
                .or_default()
                .insert(donor.to_string());
        }
        lost.entry("IGHV3-48*01".to_string())
            .or_default()
            .insert("D7".to_string());
        let thresholds = CountThresholds::same(5, 0.1);
        assert_eq!(
            lost_message(&lost, &thresholds),
            "3 time(s) an allele passes --min-count 5 and --min-ratio 0.1 in a donor but is not reported: its reads disagree on the bases next to it, and no version of them passes --min-full-count 5 and --min-full-ratio 0.1. Lower these two to report such alleles (allele and number of donors: IGHV1-2*02 in 2, IGHV3-48*01 in 1)"
        );
    }
}
