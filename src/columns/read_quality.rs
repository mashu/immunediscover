//! How well the reads behind a row were read: columns that are carried
//! from the reads table into every table of sequences.
//!
//! `preprocess demultiplex` writes the expected number of errors of every
//! read (`expected_errors`). Commands gather that number for the reads
//! they count into a row ([`ReadErrors`]) and report its mean and median
//! ([`READ_ERROR_COLUMNS`]). Nothing is decided by these columns.

use crate::error::Result;
use crate::frame::{Column, Frame};

/// Columns that say how well the reads of a row were read: the mean and
/// the median of the expected errors of the reads that show the row as
/// it is written, with exactly its neighbouring bases. The reads that
/// are counted with a row for one base beside the sequence read
/// differently ([`super::flank_versions`]) are in `full_count` and not
/// in these two numbers. Empty when the reads table does not give the
/// expected errors of the reads.
pub const READ_ERROR_COLUMNS: [&str; 2] = ["expected_errors_mean", "expected_errors_median"];

/// Digits after the point of [`READ_ERROR_COLUMNS`].
const READ_ERROR_DIGITS: i32 = 4;

/// The expected errors of every read of a reads table (column
/// `expected_errors` of `preprocess demultiplex`), if the table has them.
pub fn expected_errors_of_reads(reads: &Frame) -> Option<Vec<Option<f64>>> {
    let column = reads.column("expected_errors").ok()?;
    Some(column.iter().map(|value| value.as_f64()).collect())
}

/// The expected errors of the reads of every row, gathered while the
/// reads are sorted into rows.
#[derive(Debug, Clone, Default)]
pub struct ReadErrors {
    rows: Vec<Vec<f32>>,
}

impl ReadErrors {
    /// Count a read with these expected errors (if known) for `row`.
    pub fn add(&mut self, row: usize, expected_errors: Option<f64>) {
        if self.rows.len() <= row {
            self.rows.resize_with(row + 1, Vec::new);
        }
        if let Some(value) = expected_errors.filter(|v| v.is_finite()) {
            self.rows[row].push(value as f32);
        }
    }

    /// Mean and median of the reads of `row`, if any of them is known.
    pub fn of_row(&self, row: usize) -> Option<(f64, f64)> {
        let values: Vec<f64> = self.rows.get(row)?.iter().map(|v| f64::from(*v)).collect();
        if values.is_empty() {
            return None;
        }
        let round = |x: f64| crate::frame::round_digits(x, READ_ERROR_DIGITS);
        Some((
            round(crate::stats::mean(&values)),
            round(crate::stats::median(&values)),
        ))
    }

    /// Add [`READ_ERROR_COLUMNS`] to a table whose rows are those the
    /// reads were counted for.
    pub fn push_columns(&self, frame: &mut Frame) -> Result<()> {
        let per_row: Vec<Option<(f64, f64)>> =
            (0..frame.nrows()).map(|row| self.of_row(row)).collect();
        for (name, column) in read_error_columns(&per_row) {
            frame.push_column(name, column)?;
        }
        Ok(())
    }
}

/// [`READ_ERROR_COLUMNS`] of rows whose mean and median are known
/// ([`ReadErrors::of_row`]).
pub fn read_error_columns(per_row: &[Option<(f64, f64)>]) -> [(&'static str, Column); 2] {
    [
        (
            READ_ERROR_COLUMNS[0],
            Column::Float(per_row.iter().map(|r| r.map(|(mean, _)| mean)).collect()),
        ),
        (
            READ_ERROR_COLUMNS[1],
            Column::Float(
                per_row
                    .iter()
                    .map(|r| r.map(|(_, median)| median))
                    .collect(),
            ),
        ),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_reads_of_a_row_give_its_mean_and_median_of_expected_errors() {
        let mut errors = ReadErrors::default();
        for value in [0.1, 0.2, 3.0] {
            errors.add(0, Some(value));
        }
        errors.add(1, None); // a read whose expected errors are not known
        errors.add(2, Some(0.5));
        errors.add(2, None);
        errors.add(2, Some(1.0));
        assert_eq!(errors.of_row(0), Some((1.1, 0.2)));
        assert_eq!(errors.of_row(1), None);
        assert_eq!(errors.of_row(2), Some((0.75, 0.75)));
        assert_eq!(errors.of_row(7), None);

        let mut frame = Frame::from_columns([("row", Column::from_ints([0, 1, 2, 3]))]).unwrap();
        errors.push_columns(&mut frame).unwrap();
        assert_eq!(
            frame.floats("expected_errors_mean").unwrap(),
            [Some(1.1), None, Some(0.75), None]
        );
        assert_eq!(
            frame.floats("expected_errors_median").unwrap(),
            [Some(0.2), None, Some(0.75), None]
        );
    }
}
