//! The columns `search genome` adds to a table of candidates.

use super::places::{Located, Location};
use crate::error::Result;
use crate::frame::{Column, Frame};

/// What a column holds of what was found for a candidate; an empty cell
/// where there is nothing.
enum Cell {
    Text(fn(&Located) -> Option<String>),
    Number(fn(&Located) -> Option<usize>),
}

fn nearest<T>(found: &Located, of: impl Fn(&Location) -> T) -> Option<T> {
    found.nearest.as_ref().map(of)
}

fn other<T>(found: &Located, of: impl Fn(&Location) -> T) -> Option<T> {
    found.other.as_ref().map(of)
}

/// The columns, in the order of the table.
const COLUMNS: [(&str, Cell); 14] = [
    (
        "genome",
        Cell::Text(|found| nearest(found, |place| place.genome.clone())),
    ),
    (
        "genome_chromosome",
        Cell::Text(|found| nearest(found, |place| place.chromosome.clone())?),
    ),
    (
        "genome_record",
        Cell::Text(|found| nearest(found, |place| place.record.clone())),
    ),
    (
        "genome_start",
        Cell::Number(|found| nearest(found, |place| place.start)),
    ),
    (
        "genome_end",
        Cell::Number(|found| nearest(found, |place| place.end)),
    ),
    (
        "genome_strand",
        Cell::Text(|found| nearest(found, |place| place.strand().to_string())),
    ),
    (
        "genome_distance",
        Cell::Number(|found| nearest(found, |place| place.nearness.differences)),
    ),
    (
        "genome_unread",
        Cell::Number(|found| nearest(found, |place| place.nearness.unread)),
    ),
    (
        "genome_cigar",
        Cell::Text(|found| nearest(found, |place| place.cigar.clone())),
    ),
    (
        "genome_sequence",
        Cell::Text(|found| nearest(found, |place| place.sequence.clone())),
    ),
    (
        "genome_other_chromosome",
        Cell::Text(|found| other(found, |place| place.chromosome.clone())?),
    ),
    (
        "genome_other_position",
        Cell::Text(|found| other(found, |place| place.position())),
    ),
    (
        "genome_other_distance",
        Cell::Number(|found| other(found, |place| place.nearness.differences)),
    ),
    (
        "genome_other_unread",
        Cell::Number(|found| other(found, |place| place.nearness.unread)),
    ),
];

/// Write what was found beside every candidate.
pub(super) fn add_columns(table: &mut Frame, located: &[Located]) -> Result<()> {
    for (name, cell) in &COLUMNS {
        let column = match cell {
            Cell::Text(of) => Column::Str(located.iter().map(of).collect()),
            Cell::Number(of) => Column::Int(
                located
                    .iter()
                    .map(|found| of(found).map(|number| number as i64))
                    .collect(),
            ),
        };
        table.set_column(name, column)?;
    }
    Ok(())
}
