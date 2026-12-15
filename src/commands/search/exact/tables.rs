//! The tables `search exact` writes, as they are written.

use super::scan::BorderRow;
use crate::columns;
use crate::error::Result;
use crate::frame::{Column, Frame};

/// Border-filter statistics per donor and gene as a table.
pub fn border_table(border: &[BorderRow]) -> Result<Frame> {
    let ratio = |row: &BorderRow| match row.matched_total {
        0 => 0.0,
        matched => row.rejected() as f64 / matched as f64,
    };
    Frame::from_columns([
        (
            "case",
            Column::from_strings(border.iter().map(|r| r.case.as_str())),
        ),
        (
            "gene",
            Column::from_strings(border.iter().map(|r| r.gene.as_str())),
        ),
        (
            "matched_total",
            Column::from_ints(border.iter().map(|r| r.matched_total as i64)),
        ),
        (
            "accepted_total",
            Column::from_ints(border.iter().map(|r| r.accepted_total as i64)),
        ),
        (
            "rejected_border",
            Column::from_ints(border.iter().map(|r| r.rejected() as i64)),
        ),
        (
            "rejected_ratio",
            Column::from_floats(border.iter().map(ratio)),
        ),
    ])
}

/// The table as it is written: the allele under the name every table of
/// sequences uses, and whether it is in the file of `--compare-fasta` as
/// yes or no.
pub(super) fn written(counts: &Frame) -> Result<Frame> {
    let mut table = columns::published(
        counts,
        &[
            ("db_name", columns::ALLELE_NAME),
            ("isin_db", IN_COMPARED_FASTA),
        ],
        &[],
    )?;
    if table.has_column(IN_COMPARED_FASTA) {
        let known = table
            .strs(IN_COMPARED_FASTA)?
            .iter()
            .map(|label| Some(label.as_deref().unwrap_or_default().is_empty()))
            .collect();
        table.set_column(IN_COMPARED_FASTA, Column::Bool(known))?;
    }
    Ok(table)
}

/// Column of `--compare-fasta`.
pub(super) const IN_COMPARED_FASTA: &str = "in_compared_fasta";
