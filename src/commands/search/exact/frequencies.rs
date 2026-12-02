//! The filters of `search exact` built on the plate columns
//! ([`crate::columns::plate`]).

use std::collections::HashMap;

use crate::error::{Error, Result};
use crate::filters::{CustomFilter, GermlineFilter};
use crate::frame::Frame;
use crate::info;

/// Per-allele or per-gene thresholds read from an expectation table.
pub type Thresholds = HashMap<String, f64>;

/// Threshold for a row: allele entry first, then gene entry, else 0.
fn threshold_for(thresholds: &Thresholds, frame: &Frame, row: usize, kind: &str) -> Result<f64> {
    let db_name = frame.value(row, "db_name")?.julia_string();
    let gene = frame.value(row, "gene")?.julia_string();
    match thresholds.get(&db_name).or_else(|| thresholds.get(&gene)) {
        Some(value) => {
            info!("Applying {kind} >= {value} for {db_name}");
            Ok(*value)
        }
        None => Ok(0.0),
    }
}

fn float_at(frame: &Frame, row: usize, column: &str) -> Result<f64> {
    frame
        .value(row, column)?
        .as_f64()
        .ok_or_else(|| Error::invalid(format!("the column '{column}' must hold numbers")))
}

/// Apply the expectation, deletion and cross-donor median filters.
///
/// The two cross-donor median filters apply to locus genes only: rows
/// outside the locus (control genes) take no part in the medians, so the
/// ratios are undefined for them and they are kept.
pub fn apply_frequency_filters(
    counts: &mut Frame,
    locus: &str,
    expected: &Thresholds,
    deletion: &Thresholds,
    min_allele_median_ratio: f64,
    min_gene_median_ratio: f64,
) -> Result<()> {
    fn outside(frame: &Frame, row: usize, locus: &str) -> Result<bool> {
        Ok(!frame
            .value(row, "db_name")?
            .julia_string()
            .starts_with(locus))
    }
    GermlineFilter::new()
        .with(CustomFilter::new(
            "Allele frequency threshold",
            |frame: &Frame, row| {
                Ok(float_at(frame, row, "allele_share_of_gene")?
                    >= threshold_for(expected, frame, row, "allele_share_of_gene")?)
            },
        ))
        .with(CustomFilter::new(
            "Gene case frequency threshold",
            |frame: &Frame, row| {
                Ok(float_at(frame, row, "gene_share_of_case")?
                    >= threshold_for(deletion, frame, row, "gene_share_of_case")?)
            },
        ))
        .with(CustomFilter::new(
            "Min allele median ratio",
            |frame: &Frame, row| {
                Ok(outside(frame, row, locus)?
                    || float_at(frame, row, "allele_to_cross_case_median_ratio")?
                        >= min_allele_median_ratio)
            },
        ))
        .with(CustomFilter::new(
            "Min gene median ratio",
            |frame: &Frame, row| {
                Ok(outside(frame, row, locus)?
                    || float_at(frame, row, "gene_to_cross_case_median_ratio")?
                        >= min_gene_median_ratio)
            },
        ))
        .apply(counts)
}

#[cfg(test)]
mod tests {
    use super::super::summarize::COLUMNS;
    use super::*;
    use crate::columns::plate::add_plate_context;
    use crate::frame::Column;

    fn add_frequencies(frame: &mut Frame, locus: &str) -> Result<()> {
        add_plate_context(frame, &COLUMNS, Some(locus))
    }

    /// Donor D1: A*01 with two flank variants (count 30 on both rows),
    /// A*02 (10), B*01 (20) and the control CTRL*01 (50). Donor D2: A*01 (8).
    fn counts() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1, 1, 2])),
            (
                "case",
                Column::from_strings(["D1", "D1", "D1", "D1", "D1", "D2"]),
            ),
            (
                "db_name",
                Column::from_strings(["A*01", "A*01", "A*02", "B*01", "CTRL*01", "A*01"]),
            ),
            (
                "sequence",
                Column::from_strings(["AAAA", "AAAA", "AAAT", "CCCC", "GGGG", "AAAA"]),
            ),
            (
                "gene",
                Column::from_strings(["A", "A", "A", "B", "CTRL", "A"]),
            ),
            ("count", Column::from_ints([30, 30, 10, 20, 50, 8])),
        ])
        .unwrap()
    }

    #[test]
    fn each_allele_is_counted_once_whatever_its_number_of_flank_variants() {
        let mut frame = counts();
        add_frequencies(&mut frame, "").unwrap();
        assert_eq!(
            frame.ints("gene_count").unwrap(),
            [40, 40, 40, 20, 50, 8].map(Some)
        );
        assert_eq!(
            frame.ints("case_count").unwrap(),
            [110, 110, 110, 110, 110, 8].map(Some)
        );
        let allele_share_of_gene: Vec<f64> = frame
            .floats("allele_share_of_gene")
            .unwrap()
            .iter()
            .map(|v| v.unwrap())
            .collect();
        assert_eq!(allele_share_of_gene, [0.75, 0.75, 0.25, 1.0, 1.0, 1.0]);
    }

    #[test]
    fn control_genes_stay_out_of_the_totals_but_in_the_table() {
        let mut frame = counts();
        add_frequencies(&mut frame, "A").unwrap();
        // Only locus alleles enter the donor total, each once: 30 + 10.
        assert_eq!(frame.ints("case_count").unwrap()[0], Some(40));
        let none = Thresholds::new();
        apply_frequency_filters(&mut frame, "A", &none, &none, 0.1, 0.1).unwrap();
        let kept = frame.strs("db_name").unwrap();
        let kept: Vec<&str> = kept.iter().map(|n| n.as_deref().unwrap()).collect();
        // B and CTRL are outside the locus "A": the median filters do not
        // apply to them, so the control gene is still there for --reference-genes.
        assert_eq!(kept, ["A*01", "A*01", "A*02", "B*01", "CTRL*01", "A*01"]);
    }
}
