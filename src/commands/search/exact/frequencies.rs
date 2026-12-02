//! The filters of `search exact` built on the plate columns
//! ([`crate::columns::plate`]).

use std::collections::{BTreeMap, HashMap};

use crate::error::{Error, Result};
use crate::filters::{CustomFilter, GermlineFilter};
use crate::frame::Frame;
use crate::info;

/// Per-allele or per-gene thresholds read from an expectation table.
pub type Thresholds = HashMap<String, f64>;

/// Threshold for a row: allele entry first, then gene entry, else 0.
fn threshold_for(thresholds: &Thresholds, frame: &Frame, row: usize) -> Result<f64> {
    let db_name = frame.value(row, "db_name")?.julia_string();
    let gene = frame.value(row, "gene")?.julia_string();
    Ok(thresholds
        .get(&db_name)
        .or_else(|| thresholds.get(&gene))
        .copied()
        .unwrap_or(0.0))
}

/// Say once which thresholds of a table are in force: every entry that
/// meets an allele of the result, with its threshold. Not once per row.
fn announce(option: &str, column: &str, thresholds: &Thresholds, frame: &Frame) -> Result<()> {
    if thresholds.is_empty() {
        return Ok(());
    }
    let mut met: BTreeMap<&str, f64> = BTreeMap::new();
    for row in 0..frame.nrows() {
        let db_name = frame.value(row, "db_name")?.julia_string();
        let gene = frame.value(row, "gene")?.julia_string();
        for name in [db_name, gene] {
            if let Some((entry, value)) = thresholds.get_key_value(&name) {
                met.insert(entry.as_str(), *value);
                break;
            }
        }
    }
    if met.is_empty() {
        info!("{option}: no entry of the table names an allele or gene of the result");
        return Ok(());
    }
    const NAMED: usize = 8;
    let mut named: Vec<String> = met
        .iter()
        .take(NAMED)
        .map(|(name, value)| format!("{name} at least {value}"))
        .collect();
    if met.len() > NAMED {
        named.push(format!("{} more", met.len() - NAMED));
    }
    info!(
        "{option}: {column} is held to the threshold of the table for {} of its {} entries: {}",
        met.len(),
        thresholds.len(),
        named.join(", ")
    );
    Ok(())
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
    announce(
        "--allele-thresholds",
        "allele_share_of_gene",
        expected,
        counts,
    )?;
    announce("--gene-thresholds", "gene_share_of_case", deletion, counts)?;
    GermlineFilter::new()
        .with(CustomFilter::new(
            "--allele-thresholds",
            |frame: &Frame, row| {
                Ok(float_at(frame, row, "allele_share_of_gene")?
                    >= threshold_for(expected, frame, row)?)
            },
        ))
        .with(CustomFilter::new(
            "--gene-thresholds",
            |frame: &Frame, row| {
                Ok(float_at(frame, row, "gene_share_of_case")?
                    >= threshold_for(deletion, frame, row)?)
            },
        ))
        .with(CustomFilter::new(
            "--min-allele-median-ratio",
            |frame: &Frame, row| {
                Ok(outside(frame, row, locus)?
                    || float_at(frame, row, "allele_to_cross_case_median_ratio")?
                        >= min_allele_median_ratio)
            },
        ))
        .with(CustomFilter::new(
            "--min-gene-median-ratio",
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
