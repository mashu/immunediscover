//! The sequence among the other sequences and donors of the plate.
//!
//! Totals per gene and donor, shares of the donor's reads, and what is
//! usual across donors (medians). A gene that amplifies poorly in one
//! donor, or an allele present in a trace amount compared with other
//! donors, shows here.

use super::counts::{first_variant_rows, VariantColumns};
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::stats::median;

/// Names of the columns added, in table order.
pub const COLUMNS: [&str; 10] = [
    "gene_count",
    "case_count",
    "cross_case_median_count",
    "cross_case_median_gene_count",
    "cross_case_median_allele_count",
    "allele_share_of_case",
    "gene_share_of_case",
    "allele_to_cross_case_median_ratio",
    "gene_to_cross_case_median_ratio",
    "allele_share_of_gene",
];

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

/// Per-group sum over the rows whose allele belongs to the locus.
fn locus_sum(frame: &Frame, by: &[&str], in_locus: &[bool], values: &[i64]) -> Result<Vec<i64>> {
    Ok(frame.group_by(by)?.broadcast(|rows| {
        rows.iter()
            .filter(|&&r| in_locus[r])
            .map(|&r| values[r])
            .sum::<i64>()
    }))
}

/// Per-group median over the rows whose allele belongs to the locus;
/// `None` for groups without such rows.
fn locus_median(
    frame: &Frame,
    by: &[&str],
    in_locus: &[bool],
    values: &[i64],
) -> Result<Vec<Option<f64>>> {
    Ok(frame.group_by(by)?.broadcast(|rows| {
        let selected: Vec<f64> = rows
            .iter()
            .filter(|&&r| in_locus[r])
            .map(|&r| values[r] as f64)
            .collect();
        (!selected.is_empty()).then(|| median(&selected))
    }))
}

/// A median column: floating point, except that it degenerates to integer
/// zeros when no group had any locus row (as the original's column does).
fn median_column(medians: &[Option<f64>]) -> Column {
    if medians.iter().all(Option::is_none) {
        Column::from_ints(medians.iter().map(|_| 0))
    } else {
        Column::from_floats(medians.iter().map(|m| m.unwrap_or(0.0)))
    }
}

/// Which rows belong to the locus (allele name starts with `locus`);
/// all of them when no locus is given.
pub fn locus_rows(counts: &Frame, name: &str, locus: Option<&str>) -> Result<Vec<bool>> {
    Ok(text(counts, name)?
        .iter()
        .map(|n| locus.is_none_or(|locus| n.starts_with(locus)))
        .collect())
}

/// Add the [`COLUMNS`]: totals per gene and donor, medians across donors
/// and the shares and ratios that follow from them. The table needs
/// `count` and the columns named in `columns`.
///
/// With a `locus`, rows whose name does not start with it (control genes)
/// are left out of every total and median but still receive the columns.
pub fn add_plate_context(
    counts: &mut Frame,
    columns: &VariantColumns<'_>,
    locus: Option<&str>,
) -> Result<()> {
    let (well, case, gene, name) = (columns.well, columns.case, columns.gene, columns.name);
    // `count` repeats on every flank variant of an allele: totals and
    // medians take each allele once.
    let once = first_variant_rows(counts, columns)?;
    let in_locus: Vec<bool> = locus_rows(counts, name, locus)?
        .iter()
        .zip(&once)
        .map(|(inside, first)| *inside && *first)
        .collect();
    let count = ints(counts, "count")?;

    let gene_count = locus_sum(counts, &[well, case, gene], &in_locus, &count)?;
    let case_count = locus_sum(counts, &[well, case], &in_locus, &count)?;
    counts.push_column("gene_count", Column::from_ints(gene_count.iter().copied()))?;
    counts.push_column("case_count", Column::from_ints(case_count.iter().copied()))?;

    let median_count = locus_median(counts, &[gene], &in_locus, &count)?;
    let median_gene_count = locus_median(counts, &[gene], &in_locus, &gene_count)?;
    let median_allele_count = locus_median(counts, &[name], &in_locus, &count)?;
    counts.push_column("cross_case_median_count", median_column(&median_count))?;
    counts.push_column(
        "cross_case_median_gene_count",
        median_column(&median_gene_count),
    )?;
    counts.push_column(
        "cross_case_median_allele_count",
        median_column(&median_allele_count),
    )?;

    let divide = |numerator: &[i64], denominator: &[f64]| -> Column {
        Column::from_floats(
            numerator
                .iter()
                .zip(denominator)
                .map(|(n, d)| *n as f64 / d),
        )
    };
    let as_f64 = |values: &[i64]| -> Vec<f64> { values.iter().map(|v| *v as f64).collect() };
    let or_zero =
        |values: &[Option<f64>]| -> Vec<f64> { values.iter().map(|v| v.unwrap_or(0.0)).collect() };

    counts.push_column("allele_share_of_case", divide(&count, &as_f64(&case_count)))?;
    counts.push_column(
        "gene_share_of_case",
        divide(&gene_count, &as_f64(&case_count)),
    )?;
    counts.push_column(
        "allele_to_cross_case_median_ratio",
        divide(&count, &or_zero(&median_allele_count)),
    )?;
    counts.push_column(
        "gene_to_cross_case_median_ratio",
        divide(&gene_count, &or_zero(&median_gene_count)),
    )?;

    let allele_share_of_gene: Vec<f64> = counts.group_by(&[well, case, gene])?.map_rows(|rows| {
        let total: i64 = rows.iter().filter(|&&r| once[r]).map(|&r| count[r]).sum();
        rows.iter()
            .map(|&r| count[r] as f64 / total as f64)
            .collect()
    });
    counts.push_column(
        "allele_share_of_gene",
        Column::from_floats(allele_share_of_gene),
    )?;
    Ok(())
}
