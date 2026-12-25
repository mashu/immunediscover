//! The thresholds on the reads of a sequence, and what they are applied
//! to.
//!
//! Without `--absorb-errors` every threshold is applied to the reads as
//! they are. With it, reads with one error are counted with the sequence
//! they come from ([`super::absorb`]), and the thresholds are applied to
//! what a sequence has then. That can only be meant to find more: a
//! sequence that is reported on its own reads is not to be lost because
//! the allele beside it was given more reads and the ratio between the
//! two fell. So a row that passes every threshold on the reads as they
//! are is marked before any are given back
//! ([`mark_what_passes_as_it_is`]), and a marked row passes them all.
//!
//! A marked row is there to be kept: its sequence passes `--min-count`
//! and `--min-ratio` in this donor, so it is never counted with another
//! sequence. It can only be counted with a row of the same sequence in
//! other flanks that has more reads, which passes as it does.

use super::messages::numbered;
use super::{AllelesParams, PASSES_AS_IT_IS};
use crate::error::Result;
use crate::filters::{GermlineFilter, MinStringLength, MinThreshold, RowFilter};
use crate::frame::{Column, Frame};
use crate::info;

/// The thresholds on the reads of a row and of its sequence, and on the
/// length of the matched part.
pub(super) fn thresholds_on_reads(params: &AllelesParams) -> GermlineFilter<'_> {
    let least =
        |column: &str, value: f64, option: &str| OrAsItIs(MinThreshold::new(column, value, option));
    let thresholds = &params.thresholds;
    GermlineFilter::new()
        .with(least(
            "full_count",
            thresholds.min_full_count as f64,
            "--min-full-count",
        ))
        .with(least(
            "full_ratio",
            thresholds.min_full_ratio,
            "--min-full-ratio",
        ))
        // The same thresholds at allele level, as in `search exact`.
        .with(least("count", thresholds.min_count as f64, "--min-count"))
        .with(least("ratio", thresholds.min_ratio, "--min-ratio"))
        .with(OrAsItIs(MinStringLength::new(
            "qseq",
            params.min_length,
            "--min-length",
        )))
}

/// A threshold that a marked row passes whatever its cell holds.
struct OrAsItIs<F>(F);

impl<F: RowFilter> RowFilter for OrAsItIs<F> {
    fn label(&self) -> &str {
        self.0.label()
    }

    fn mask(&self, frame: &Frame) -> Result<Vec<bool>> {
        let mut mask = self.0.mask(frame)?;
        if let Some(marked) = passing_as_they_are(frame)? {
            for (passes, marked) in mask.iter_mut().zip(marked) {
                *passes |= marked;
            }
        }
        Ok(mask)
    }
}

/// Mark the rows that pass every threshold on the reads as they are.
pub(super) fn mark_what_passes_as_it_is(
    clusters: &mut Frame,
    params: &AllelesParams,
) -> Result<()> {
    let marks = rows_that_pass(clusters, params)?;
    clusters.set_column(
        PASSES_AS_IT_IS,
        Column::from_ints(marks.into_iter().map(i64::from)),
    )
}

/// Say how many marked rows would fail a threshold on the reads they have
/// now: their cells do not show why they are reported.
pub(super) fn say_what_is_kept_as_it_is(clusters: &Frame, params: &AllelesParams) -> Result<()> {
    let Some(marked) = passing_as_they_are(clusters)? else {
        return Ok(());
    };
    let kept = rows_that_pass(clusters, params)?
        .into_iter()
        .zip(marked)
        .filter(|&(passes, marked)| marked && !passes)
        .count();
    if kept > 0 {
        info!(
            "Kept because the reads pass the thresholds as they are, although with the reads given back they do not: {}",
            numbered(kept, "row", "rows")
        );
    }
    Ok(())
}

/// Which rows pass every threshold on the reads they have in the table.
fn rows_that_pass(clusters: &Frame, params: &AllelesParams) -> Result<Vec<bool>> {
    const ROW: &str = "row";
    // Without the marks.
    let mut left = clusters.select(&["full_count", "full_ratio", "count", "ratio", "qseq"])?;
    left.set_column(ROW, Column::from_ints(0..clusters.nrows() as i64))?;
    thresholds_on_reads(params).apply_step_by_step(&mut left)?;
    let mut passes = vec![false; clusters.nrows()];
    for row in left.ints(ROW)?.into_iter().flatten() {
        passes[row as usize] = true;
    }
    Ok(passes)
}

/// Whether every row is marked, if this run marks rows
/// (`--absorb-errors`).
pub(super) fn passing_as_they_are(clusters: &Frame) -> Result<Option<Vec<bool>>> {
    if !clusters.has_column(PASSES_AS_IT_IS) {
        return Ok(None);
    }
    let marks = clusters.ints(PASSES_AS_IT_IS)?;
    Ok(Some(
        marks.into_iter().map(|mark| mark == Some(1)).collect(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::columns::counts::CountThresholds;
    use crate::commands::discover::alleles::tests::params;

    fn rows(cells: &[(i64, f64)]) -> Frame {
        Frame::from_columns([
            ("full_count", Column::from_ints(cells.iter().map(|c| c.0))),
            ("full_ratio", Column::from_floats(cells.iter().map(|c| c.1))),
            ("count", Column::from_ints(cells.iter().map(|c| c.0))),
            ("ratio", Column::from_floats(cells.iter().map(|c| c.1))),
            ("qseq", Column::from_strings(cells.iter().map(|_| "ACGT"))),
        ])
        .unwrap()
    }

    #[test]
    fn a_row_that_passes_as_it_is_passes_with_the_reads_given_back() {
        let params = AllelesParams {
            thresholds: CountThresholds::same(5, 0.1),
            ..params()
        };
        let mut clusters = rows(&[(100, 1.0), (10, 0.1), (4, 0.04), (9, 0.09)]);
        mark_what_passes_as_it_is(&mut clusters, &params).unwrap();
        assert_eq!(
            passing_as_they_are(&clusters).unwrap().unwrap(),
            [true, true, false, false]
        );
        // The first row was given 20 reads, the last one 5.
        let now = rows(&[
            (120, 1.0),
            (10, 10.0 / 120.0),
            (4, 4.0 / 120.0),
            (14, 14.0 / 120.0),
        ]);
        for name in ["full_count", "full_ratio", "count", "ratio"] {
            clusters
                .set_column(name, now.column(name).unwrap().clone())
                .unwrap();
        }
        let steps = thresholds_on_reads(&params)
            .apply_step_by_step(&mut clusters)
            .unwrap();
        assert_eq!(clusters.ints("count").unwrap(), [120, 10, 14].map(Some));
        assert_eq!(steps[0], ("--min-full-count".to_string(), 3));
        // A run that gives no reads back marks nothing: the thresholds
        // are applied to the cells.
        let mut plain = now;
        thresholds_on_reads(&params)
            .apply_step_by_step(&mut plain)
            .unwrap();
        assert_eq!(plain.ints("count").unwrap(), [120, 14].map(Some));
    }
}
