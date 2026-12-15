//! Composable row filters for discovery pipelines.
//!
//! A [`GermlineFilter`] applies a sequence of [`RowFilter`] criteria to a
//! table and logs how many rows each one kept, so a run's log documents
//! where candidates were lost.

use crate::error::{Error, Result};
use crate::frame::{Frame, Value};
use crate::info;

/// One filtering criterion: decides, per row, whether the row is kept.
pub trait RowFilter {
    /// Human-readable name used in the log.
    fn label(&self) -> &str;

    /// `true` for every row that passes.
    fn mask(&self, frame: &Frame) -> Result<Vec<bool>>;
}

fn numeric(frame: &Frame, column: &str) -> Result<Vec<f64>> {
    frame
        .column(column)?
        .iter()
        .map(|value| {
            value.as_f64().ok_or_else(|| {
                Error::invalid(format!(
                    "the column '{column}' holds a cell that is no number, so a threshold cannot be applied to it"
                ))
            })
        })
        .collect()
}

/// Keep rows with `column >= value`.
pub struct MinThreshold {
    pub column: String,
    pub value: f64,
    pub label: String,
}

impl MinThreshold {
    pub fn new(column: &str, value: f64, label: &str) -> Self {
        MinThreshold {
            column: column.to_string(),
            value,
            label: label.to_string(),
        }
    }
}

impl RowFilter for MinThreshold {
    fn label(&self) -> &str {
        &self.label
    }

    fn mask(&self, frame: &Frame) -> Result<Vec<bool>> {
        Ok(numeric(frame, &self.column)?
            .iter()
            .map(|v| *v >= self.value)
            .collect())
    }
}

/// Keep rows whose text in `column` is at least `value` characters long.
pub struct MinStringLength {
    pub column: String,
    pub value: usize,
    pub label: String,
}

impl MinStringLength {
    pub fn new(column: &str, value: usize, label: &str) -> Self {
        MinStringLength {
            column: column.to_string(),
            value,
            label: label.to_string(),
        }
    }
}

impl RowFilter for MinStringLength {
    fn label(&self) -> &str {
        &self.label
    }

    fn mask(&self, frame: &Frame) -> Result<Vec<bool>> {
        frame
            .column(&self.column)?
            .iter()
            .map(|value| match value {
                Value::Str(s) => Ok(s.chars().count() >= self.value),
                _ => Err(Error::invalid(format!(
                    "the column '{}' holds a cell that is no text, so its length cannot be measured",
                    self.column
                ))),
            })
            .collect()
    }
}

/// An ordered chain of criteria applied one after another.
#[derive(Default)]
pub struct GermlineFilter<'a> {
    criteria: Vec<Box<dyn RowFilter + 'a>>,
}

impl<'a> GermlineFilter<'a> {
    pub fn new() -> Self {
        GermlineFilter {
            criteria: Vec::new(),
        }
    }

    /// Append a criterion (builder style).
    pub fn with(mut self, criterion: impl RowFilter + 'a) -> Self {
        self.criteria.push(Box::new(criterion));
        self
    }

    pub fn push(&mut self, criterion: impl RowFilter + 'a) {
        self.criteria.push(Box::new(criterion));
    }

    pub fn is_empty(&self) -> bool {
        self.criteria.is_empty()
    }

    /// Filter `frame` in place, logging kept/total after every criterion.
    pub fn apply(&self, frame: &mut Frame) -> Result<()> {
        let mut before = frame.nrows();
        for (label, kept) in self.apply_step_by_step(frame)? {
            info!("{label}: {kept} of {before} rows kept");
            before = kept;
        }
        Ok(())
    }

    /// Filter `frame` in place without a word. Returns, for every
    /// criterion in order, its label and the number of rows left after
    /// it, for the caller to report.
    pub fn apply_step_by_step(&self, frame: &mut Frame) -> Result<Vec<(String, usize)>> {
        let mut kept = Vec::with_capacity(self.criteria.len());
        for criterion in &self.criteria {
            let mask = criterion.mask(frame)?;
            *frame = frame.filter(&mask);
            kept.push((criterion.label().to_string(), frame.nrows()));
        }
        Ok(kept)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    /// Five rows whose counts, shares and lengths are easy to see: the
    /// sequences are 12, 4, 16, 8 and 2 letters long.
    fn sample() -> Frame {
        Frame::from_columns([
            ("count", Column::from_ints([10, 5, 2, 8, 1])),
            ("ratio", Column::from_floats([1.0, 0.5, 0.2, 0.8, 0.1])),
            (
                "qseq",
                Column::from_strings([
                    "ATCGATCGATCG",
                    "ATCG",
                    "ATCGATCGATCGATCG",
                    "ATCGATCG",
                    "AT",
                ]),
            ),
        ])
        .unwrap()
    }

    fn counts(frame: &Frame) -> Vec<i64> {
        frame
            .column("count")
            .unwrap()
            .iter()
            .filter_map(|value| value.as_f64())
            .map(|count| count as i64)
            .collect()
    }

    /// A row stays when its value is the threshold or more: 10, 5 and 8
    /// are at least 5, and stay in their order.
    #[test]
    fn a_threshold_keeps_the_rows_at_or_above_it() {
        let mut frame = sample();
        GermlineFilter::new()
            .with(MinThreshold::new("count", 5.0, "--min-count"))
            .apply(&mut frame)
            .unwrap();
        assert_eq!(counts(&frame), [10, 5, 8]);
        let mut frame = sample();
        GermlineFilter::new()
            .with(MinThreshold::new("ratio", 0.5, "--min-ratio"))
            .apply(&mut frame)
            .unwrap();
        assert_eq!(counts(&frame), [10, 5, 8]);
    }

    /// The length of a text is the number of its characters: the rows of
    /// 12, 16 and 8 letters are at least 8 long.
    #[test]
    fn a_length_keeps_the_rows_whose_text_is_long_enough() {
        let mut frame = sample();
        GermlineFilter::new()
            .with(MinStringLength::new("qseq", 8, "--min-length"))
            .apply(&mut frame)
            .unwrap();
        assert_eq!(counts(&frame), [10, 2, 8]);
    }

    /// Each criterion sees what the one before it left, and how many
    /// rows are left after each is told: three rows have a count of 5 or
    /// more, and two of those a share of 0.8 or more.
    #[test]
    fn criteria_are_applied_one_after_the_other() {
        let chain = GermlineFilter::new()
            .with(MinThreshold::new("count", 5.0, "--min-count"))
            .with(MinThreshold::new("ratio", 0.8, "--min-ratio"));
        assert!(!chain.is_empty());
        let mut frame = sample();
        let steps = chain.apply_step_by_step(&mut frame).unwrap();
        assert_eq!(
            steps,
            [
                ("--min-count".to_string(), 3),
                ("--min-ratio".to_string(), 2)
            ]
        );
        assert_eq!(counts(&frame), [10, 8]);
        // Without a criterion the table stays as it is.
        let none = GermlineFilter::new();
        assert!(none.is_empty());
        let mut frame = sample();
        assert!(none.apply_step_by_step(&mut frame).unwrap().is_empty());
        assert_eq!(frame.nrows(), 5);
    }

    /// A threshold on text, or a length of numbers, is an error that
    /// names the column, and no row is dropped on a guess.
    #[test]
    fn a_column_of_the_wrong_kind_stops_the_filter() {
        let mut frame = sample();
        let said = GermlineFilter::new()
            .with(MinThreshold::new("qseq", 1.0, "--min-count"))
            .apply(&mut frame)
            .unwrap_err()
            .to_string();
        assert!(
            said.contains("the column 'qseq' holds a cell that is no number"),
            "{said}"
        );
        let said = GermlineFilter::new()
            .with(MinStringLength::new("count", 1, "--min-length"))
            .apply(&mut frame)
            .unwrap_err()
            .to_string();
        assert!(
            said.contains("the column 'count' holds a cell that is no text"),
            "{said}"
        );
        assert_eq!(frame.nrows(), 5);
        // A column that is not there is named as well.
        assert!(GermlineFilter::new()
            .with(MinThreshold::new("depth", 1.0, "--min-depth"))
            .apply(&mut frame)
            .is_err());
    }
}
