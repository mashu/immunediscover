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

fn ints(frame: &Frame, name: &str) -> Result<Vec<i64>> {
    Ok(frame.ints(name)?.iter().map(|c| c.unwrap_or(0)).collect())
}

/// Per-group sum of `values` over the rows marked in `counted`.
fn sum_over(frame: &Frame, by: &[&str], counted: &[bool], values: &[i64]) -> Result<Vec<i64>> {
    Ok(frame.group_by(by)?.broadcast(|rows| {
        rows.iter()
            .filter(|&&r| counted[r])
            .map(|&r| values[r])
            .sum::<i64>()
    }))
}

/// Per-group median of `values` over the rows marked in `counted`;
/// `None` for groups without such rows.
fn median_over(
    frame: &Frame,
    by: &[&str],
    counted: &[bool],
    values: &[i64],
) -> Result<Vec<Option<f64>>> {
    Ok(frame.group_by(by)?.broadcast(|rows| {
        let selected: Vec<f64> = rows
            .iter()
            .filter(|&&r| counted[r])
            .map(|&r| values[r] as f64)
            .collect();
        (!selected.is_empty()).then(|| median(&selected))
    }))
}

/// A median column: a number where the group has rows to take the median
/// of, an empty cell where it has none. No number stands for a median
/// that does not exist.
fn median_column(medians: &[Option<f64>]) -> Column {
    Column::Float(medians.to_vec())
}

/// `numerator / denominator` row by row. Where there is nothing to take
/// a share of (a donor without any read of the genes that are counted,
/// a gene without a median) the cell is empty: a share is a number or it
/// is not known, never infinite and never "not a number".
fn shares(numerator: &[i64], denominator: &[Option<f64>]) -> Column {
    Column::Float(
        numerator
            .iter()
            .zip(denominator)
            .map(|(n, d)| d.filter(|d| *d > 0.0).map(|d| *n as f64 / d))
            .collect(),
    )
}

/// Which rows belong to the locus (allele name starts with `locus`);
/// all of them when no locus is given.
pub fn locus_rows(counts: &Frame, name: &str, locus: Option<&str>) -> Result<Vec<bool>> {
    Ok(counts
        .texts(name)?
        .iter()
        .map(|n| locus.is_none_or(|locus| n.starts_with(locus)))
        .collect())
}

/// Add the [`COLUMNS`]: totals per gene and donor, medians across donors
/// and the shares and ratios that follow from them. The table needs
/// `count` and the columns named in `columns`.
///
/// With a `locus`, the reads of a donor (`case_count`) are those of the
/// rows whose name starts with it: the others (control genes) are not
/// counted among them. Every other column is computed for a control gene
/// as for any gene, from its own rows; its two shares of the donor's
/// reads say how its reads compare with those of the genes that are
/// counted, and are empty for a donor without any such read.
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

    let gene_count = sum_over(counts, &[well, case, gene], &once, &count)?;
    let case_count = sum_over(counts, &[well, case], &in_locus, &count)?;
    counts.push_column("gene_count", Column::from_ints(gene_count.iter().copied()))?;
    counts.push_column("case_count", Column::from_ints(case_count.iter().copied()))?;

    // What is usual for a gene is taken over the donors that have it,
    // each of them once: a donor with two alleles of a gene has one
    // number of reads of the gene, not two.
    let mut once_a_donor = vec![false; counts.nrows()];
    for rows in counts.group_by(&[well, case, gene])?.iter() {
        if let Some(&first) = rows.iter().find(|&&r| once[r]) {
            once_a_donor[first] = true;
        }
    }
    let median_count = median_over(counts, &[gene], &once, &count)?;
    let median_gene_count = median_over(counts, &[gene], &once_a_donor, &gene_count)?;
    let median_allele_count = median_over(counts, &[name], &once, &count)?;
    counts.push_column("cross_case_median_count", median_column(&median_count))?;
    counts.push_column(
        "cross_case_median_gene_count",
        median_column(&median_gene_count),
    )?;
    counts.push_column(
        "cross_case_median_allele_count",
        median_column(&median_allele_count),
    )?;

    let as_f64 =
        |values: &[i64]| -> Vec<Option<f64>> { values.iter().map(|v| Some(*v as f64)).collect() };

    counts.push_column("allele_share_of_case", shares(&count, &as_f64(&case_count)))?;
    counts.push_column(
        "gene_share_of_case",
        shares(&gene_count, &as_f64(&case_count)),
    )?;
    counts.push_column(
        "allele_to_cross_case_median_ratio",
        shares(&count, &median_allele_count),
    )?;
    counts.push_column(
        "gene_to_cross_case_median_ratio",
        shares(&gene_count, &median_gene_count),
    )?;
    counts.push_column("allele_share_of_gene", shares(&count, &as_f64(&gene_count)))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const NAMED: VariantColumns<'static> = VariantColumns {
        well: "well",
        case: "case",
        gene: "gene",
        name: "name",
        sequence: "sequence",
    };

    /// Donor D1: A*01 in two versions of its neighbouring bases (count 30
    /// on both rows), A*02 (10), B*01 (20) and the control CTRL*01 (50).
    /// Donor D2: A*01 (8) and CTRL*01 (40). Donor D3: only CTRL*01 (60).
    fn counts() -> Frame {
        let names = [
            "A*01", "A*01", "A*02", "B*01", "CTRL*01", "A*01", "CTRL*01", "CTRL*01",
        ];
        Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1, 1, 2, 2, 3])),
            (
                "case",
                Column::from_strings(["D1", "D1", "D1", "D1", "D1", "D2", "D2", "D3"]),
            ),
            ("name", Column::from_strings(names)),
            (
                "sequence",
                Column::from_strings(names.map(|name| format!("sequence of {name}"))),
            ),
            (
                "gene",
                Column::from_strings(names.map(|name| name.split('*').next().unwrap().to_string())),
            ),
            ("count", Column::from_ints([30, 30, 10, 20, 50, 8, 40, 60])),
        ])
        .unwrap()
    }

    fn floats(frame: &Frame, column: &str) -> Vec<Option<f64>> {
        frame.floats(column).unwrap().to_vec()
    }

    #[test]
    fn without_a_locus_every_gene_is_counted_in_the_reads_of_a_donor() {
        let mut frame = counts();
        add_plate_context(&mut frame, &NAMED, None).unwrap();
        assert_eq!(
            frame.ints("gene_count").unwrap(),
            [40, 40, 40, 20, 50, 8, 40, 60].map(Some)
        );
        assert_eq!(
            frame.ints("case_count").unwrap(),
            [110, 110, 110, 110, 110, 48, 48, 60].map(Some)
        );
        assert_eq!(
            floats(&frame, "allele_share_of_gene"),
            [0.75, 0.75, 0.25, 1.0, 1.0, 1.0, 1.0, 1.0].map(Some)
        );
        // The median over the donors takes an allele once per donor,
        // whatever its number of versions: 30 and 8 for A*01.
        assert_eq!(
            floats(&frame, "cross_case_median_allele_count")[0],
            Some(19.0)
        );
        // And a gene once per donor, whatever its number of alleles
        // there: 40 in D1 (two alleles) and 8 in D2.
        assert_eq!(
            floats(&frame, "cross_case_median_gene_count")[..3],
            [Some(24.0); 3]
        );
        assert_eq!(
            floats(&frame, "gene_to_cross_case_median_ratio")[5],
            Some(8.0 / 24.0)
        );
        assert_eq!(floats(&frame, "gene_share_of_case")[7], Some(1.0));
    }

    #[test]
    fn a_control_gene_stays_out_of_the_reads_of_the_donor_and_keeps_its_own_columns() {
        let mut frame = counts();
        add_plate_context(&mut frame, &NAMED, Some("A")).unwrap();
        // Only the alleles of the locus are the donor's reads: 30 + 10.
        assert_eq!(
            frame.ints("case_count").unwrap(),
            [40, 40, 40, 40, 40, 8, 8, 0].map(Some)
        );
        // The control gene has its own reads and its own medians.
        assert_eq!(
            frame.ints("gene_count").unwrap(),
            [40, 40, 40, 20, 50, 8, 40, 60].map(Some)
        );
        assert_eq!(
            floats(&frame, "cross_case_median_allele_count")[4],
            Some(50.0)
        );
        assert_eq!(
            floats(&frame, "allele_to_cross_case_median_ratio")[4..],
            [Some(1.0), Some(8.0 / 19.0), Some(0.8), Some(1.2)]
        );
        assert_eq!(
            floats(&frame, "gene_to_cross_case_median_ratio")[6..],
            [Some(0.8), Some(1.2)]
        );
        // Its reads beside those of the locus: more than all of them.
        assert_eq!(floats(&frame, "gene_share_of_case")[4], Some(1.25));
        // A donor with reads of control genes only has no reads to take
        // a share of: the cell is empty.
        assert_eq!(floats(&frame, "gene_share_of_case")[7], None);
        assert_eq!(floats(&frame, "allele_share_of_case")[7], None);
        assert_eq!(floats(&frame, "allele_share_of_gene")[7], Some(1.0));
    }

    #[test]
    fn no_cell_is_infinite_or_not_a_number() {
        for locus in [None, Some("A"), Some("B"), Some("nothing starts so")] {
            let mut frame = counts();
            add_plate_context(&mut frame, &NAMED, locus).unwrap();
            for column in COLUMNS {
                for value in frame.column(column).unwrap().iter() {
                    if let Some(number) = value.as_f64() {
                        assert!(number.is_finite(), "{column} with {locus:?}: {number}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_table_without_rows_gets_the_columns() {
        let mut frame = counts().filter(&[false; 8]);
        add_plate_context(&mut frame, &NAMED, None).unwrap();
        for column in COLUMNS {
            assert!(frame.has_column(column), "{column}");
        }
        assert_eq!(frame.nrows(), 0);
    }

    #[test]
    fn a_median_that_does_not_exist_is_an_empty_cell() {
        // Two groups: one with rows to take the median of (2 and 3, so
        // 2.5), one without any.
        let column = median_column(&[Some(2.5), None]);
        assert_eq!(column.to_f64(), Some(vec![Some(2.5), None]));
        // A table without rows has a column of numbers without cells.
        assert_eq!(median_column(&[]).to_f64(), Some(vec![]));
        // Nothing is a share of a median that does not exist, or of 0.
        let ratios = shares(&[4, 4, 4], &[Some(2.0), None, Some(0.0)]);
        assert_eq!(ratios.to_f64(), Some(vec![Some(2.0), None, None]));
    }
}
