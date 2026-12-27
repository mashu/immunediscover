//! The tables `search exact` writes, made of its rows at the end, and
//! the columns of the shared rules that are added to them.

use super::flanks::Layout;
use super::rows::{CountRow, Shown};
use super::scan::BorderRow;
use crate::columns;
use crate::columns::counts::VariantColumns;
use crate::columns::read_quality::read_error_columns;
use crate::columns::spill::Seen;
use crate::error::Result;
use crate::evidence::observations::{Donor, Observations, Reads, Row};
use crate::evidence::Observation;
use crate::frame::{Column, Frame};

/// How the tables of `search exact` name donor, gene and allele, for
/// the rules that add columns to them.
pub const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    donor: "donor",
    gene: "gene",
    name: "db_name",
    sequence: "sequence",
};

/// Column of `--compare-fasta`.
pub(super) const IN_COMPARED_FASTA: &str = "in_compared_fasta";

/// Border-filter statistics per donor and gene as a table.
pub fn border_table(border: &[BorderRow]) -> Result<Frame> {
    let ratio = |row: &BorderRow| match row.matched_total {
        0 => 0.0,
        matched => row.rejected() as f64 / matched as f64,
    };
    Frame::from_columns([
        (
            "donor",
            Column::from_strings(border.iter().map(|r| r.donor.as_str())),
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

/// Add the columns of the layout to a table, one value of every row
/// each: what stands beside the allele, and the number of bases of the
/// parts whose length is written beside them.
fn push_parts<'r>(
    table: &mut Frame,
    layout: &Layout,
    parts: impl Iterator<Item = &'r [String]> + Clone,
) -> Result<()> {
    let value = |parts: &'r [String], at: usize| parts.get(at).map_or("", String::as_str);
    for (at, name) in layout.columns().into_iter().enumerate() {
        let values = parts.clone().map(|parts| value(parts, at));
        table.push_column(name, Column::from_strings(values))?;
    }
    for (at, name) in layout.length_columns() {
        let lengths = parts.clone().map(|parts| value(parts, at).len() as i64);
        table.push_column(name, Column::from_ints(lengths))?;
    }
    Ok(())
}

/// The rows of a search as a table: who and what the row is, its counts,
/// what stands beside the allele, how well its reads were read, whether
/// its sequence is in the file of `--compare-fasta` (`compared`: whether
/// that was asked) and its place among the versions of its allele.
pub(super) fn count_table(rows: &[CountRow], layout: &Layout, compared: bool) -> Result<Frame> {
    let text = |value: fn(&CountRow) -> &str| Column::from_strings(rows.iter().map(value));
    let ints = |value: fn(&CountRow) -> i64| Column::from_ints(rows.iter().map(value));
    let floats = |value: fn(&CountRow) -> f64| Column::from_floats(rows.iter().map(value));
    let mut table = Frame::from_columns([
        ("well", text(|row| &row.well)),
        ("donor", text(|row| &row.donor)),
        ("gene", text(|row| &row.gene)),
        ("db_name", text(|row| &row.allele)),
        ("count", ints(|row| row.count)),
        ("full_count", ints(|row| row.full_count)),
        ("ratio", floats(|row| row.ratio)),
        ("full_ratio", floats(|row| row.full_ratio)),
    ])?;
    push_parts(
        &mut table,
        layout,
        rows.iter().map(|row| row.parts.as_slice()),
    )?;
    let read_errors: Vec<Option<(f64, f64)>> = rows.iter().map(|row| row.read_errors).collect();
    for (name, column) in read_error_columns(&read_errors) {
        table.push_column(name, column)?;
    }
    if compared {
        let known = rows.iter().map(|row| row.in_compared_fasta).collect();
        table.push_column(IN_COMPARED_FASTA, Column::Bool(known))?;
    }
    let places = rows.iter().map(|row| row.flank_index).collect();
    table.push_column("flank_index", Column::Int(places))?;
    Ok(table)
}

/// Every match before the thresholds, in read order, as a table
/// (`--write-unfiltered`).
pub(super) fn unfiltered_table(shown: &[Shown], layout: &Layout) -> Result<Frame> {
    let text = |value: fn(&Shown) -> &str| Column::from_strings(shown.iter().map(value));
    let mut table = Frame::from_columns([
        ("well", text(|shown| &shown.well)),
        ("donor", text(|shown| &shown.donor)),
        ("db_name", text(|shown| &shown.allele)),
    ])?;
    push_parts(
        &mut table,
        layout,
        shown.iter().map(|shown| shown.parts.as_slice()),
    )?;
    Ok(table)
}

/// A table as it is written: the allele under the name every table of
/// sequences uses.
pub(super) fn written(table: &Frame) -> Result<Frame> {
    columns::published(table, &[("db_name", columns::ALLELE_NAME)], &[])
}

/// One observation per sequence and well of the rows found, before the
/// thresholds, for the evidence columns ([`columns::evidence`]): `count`
/// repeats on the versions of a sequence, and every row is a sequence of
/// the database.
pub(super) fn observations(found: &[CountRow]) -> (Vec<Observation>, Vec<Donor>) {
    let mut observations = Observations::new(Reads::Repeated);
    for row in found {
        observations.add(Row {
            well: &row.well,
            donor: &row.donor,
            gene: &row.gene,
            nearest: &row.allele,
            sequence: &row.sequence,
            reads: row.count.max(0) as u64,
            full_count: row.full_count.max(0) as u64,
            full_ratio: row.full_ratio,
            ratio: row.ratio,
            db_distance: 0,
        });
    }
    observations.finish()
}

/// The alleles of the rows by well and donor, as the marks of possible
/// spill-over take them ([`columns::spill`]).
pub(super) fn seen(rows: &[CountRow]) -> Vec<Seen> {
    rows.iter()
        .map(|row| Seen {
            well: row.well.clone(),
            donor: row.donor.clone(),
            gene: row.gene.clone(),
            allele: row.allele.clone(),
            count: row.count,
        })
        .collect()
}
