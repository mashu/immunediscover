//! The plate columns of the rows of `search exact`
//! ([`crate::columns::plate`]): how a row stands among the rows of the
//! plate. The shared rule works them out on a table; the chart, the
//! filters and the references take what they need of them here, in one
//! place.

use super::rows::CountRow;
use super::tables::COLUMNS;
use crate::columns::plate::add_plate_context;
use crate::error::Result;
use crate::frame::{Column, Frame};

/// The plate columns that `search exact` goes by, one value per row.
#[derive(Debug, Clone, PartialEq)]
pub struct Plate {
    /// The reads of the gene of the row in its well, every allele once.
    pub gene_count: Vec<i64>,
    /// The reads of the donor of the row in its well, every allele once.
    pub donor_count: Vec<i64>,
    pub allele_share_of_gene: Vec<Option<f64>>,
    pub gene_share_of_donor: Vec<Option<f64>>,
    pub donor_to_cross_donor_median_ratio: Vec<Option<f64>>,
    pub allele_to_cross_donor_median_ratio: Vec<Option<f64>>,
    pub gene_to_cross_donor_median_ratio: Vec<Option<f64>>,
}

/// The rows with every plate column, in a table that holds what the
/// shared rule reads of them: well, donor, gene, allele, sequence and
/// `count`. With a `gene_prefix`, only the genes it begins count among
/// the reads of a donor.
pub fn plate_table(rows: &[CountRow], gene_prefix: Option<&str>) -> Result<Frame> {
    let text = |value: fn(&CountRow) -> &str| Column::from_strings(rows.iter().map(value));
    let mut table = Frame::from_columns([
        (COLUMNS.well, text(|row| &row.well)),
        (COLUMNS.donor, text(|row| &row.donor)),
        (COLUMNS.gene, text(|row| &row.gene)),
        (COLUMNS.name, text(|row| &row.allele)),
        (COLUMNS.sequence, text(|row| &row.sequence)),
        ("count", Column::from_ints(rows.iter().map(|row| row.count))),
    ])?;
    add_plate_context(&mut table, &COLUMNS, gene_prefix)?;
    Ok(table)
}

impl Plate {
    /// The plate columns of `rows` ([`plate_table`]).
    pub fn of(rows: &[CountRow], gene_prefix: Option<&str>) -> Result<Plate> {
        let table = plate_table(rows, gene_prefix)?;
        let reads = |column: &str| -> Result<Vec<i64>> {
            let counts = table.ints(column)?;
            Ok(counts.iter().map(|count| count.unwrap_or(0)).collect())
        };
        Ok(Plate {
            gene_count: reads("gene_count")?,
            donor_count: reads("donor_count")?,
            allele_share_of_gene: table.floats("allele_share_of_gene")?,
            gene_share_of_donor: table.floats("gene_share_of_donor")?,
            donor_to_cross_donor_median_ratio: table.floats("donor_to_cross_donor_median_ratio")?,
            allele_to_cross_donor_median_ratio: table
                .floats("allele_to_cross_donor_median_ratio")?,
            gene_to_cross_donor_median_ratio: table.floats("gene_to_cross_donor_median_ratio")?,
        })
    }
}
