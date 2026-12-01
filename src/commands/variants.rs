//! Counting alleles and their flank variants: the conventions shared by
//! every command that reports read counts (`search exact`, `discover
//! blast`).
//!
//! A row is one *variant*: an allele sequence together with the read
//! context it was seen in (recombination signal, extension). Two counts
//! describe it:
//!
//! * `full_count`: reads showing exactly this variant;
//! * `count`: reads showing the allele, whatever the context, i.e. the sum
//!   of `full_count` over the variants of the allele. It repeats on every
//!   variant row of the allele.
//!
//! `full_ratio` and `ratio` are those counts relative to the largest value
//! among the rows of the same gene and donor. Each level has its own
//! thresholds ([`CountThresholds`]); variants are ranked by `full_count`
//! within their allele (`flank_index`) and the best `top` are reported.

use crate::error::{Error, Result};
use crate::frame::{Column, Frame, SortKey};

/// Columns that say how well the reads of a row were read: the mean and
/// the median of the expected errors of the reads counted in
/// `full_count`. Empty when the reads table does not give the expected
/// errors of the reads.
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
        frame.push_column(
            READ_ERROR_COLUMNS[0],
            Column::Float(per_row.iter().map(|r| r.map(|(mean, _)| mean)).collect()),
        )?;
        frame.push_column(
            READ_ERROR_COLUMNS[1],
            Column::Float(
                per_row
                    .iter()
                    .map(|r| r.map(|(_, median)| median))
                    .collect(),
            ),
        )
    }
}

/// The same table with `last` as its last columns (those of them it has).
pub fn columns_last(frame: &Frame, last: &[&str]) -> Result<Frame> {
    let mut order: Vec<&str> = frame
        .names()
        .iter()
        .map(String::as_str)
        .filter(|name| !last.contains(name))
        .collect();
    order.extend(last.iter().filter(|name| frame.has_column(name)));
    frame.select(&order)
}

/// The thresholds on the reads of a sequence in a donor.
///
/// Two levels, each with a count and a ratio:
///
/// * the sequence: `count` and `ratio` (`--min-count`, `--min-ratio`);
/// * the sequence in one version of its flanks: `full_count` and
///   `full_ratio` (`--min-full-count`, `--min-full-ratio`).
///
/// Unless they are given, the thresholds of the second level are those of
/// the first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CountThresholds {
    pub min_count: i64,
    pub min_ratio: f64,
    pub min_full_count: i64,
    pub min_full_ratio: f64,
}

impl CountThresholds {
    /// The same thresholds at both levels.
    pub fn same(min_count: i64, min_ratio: f64) -> Self {
        CountThresholds {
            min_count,
            min_ratio,
            min_full_count: min_count,
            min_full_ratio: min_ratio,
        }
    }

    /// Thresholds for the sequence, and for its flank versions where
    /// they are given. Refuses a combination in which one threshold
    /// could never take effect.
    pub fn new(
        min_count: i64,
        min_ratio: f64,
        min_full_count: Option<i64>,
        min_full_ratio: Option<f64>,
    ) -> Result<Self> {
        let thresholds = CountThresholds {
            min_count,
            min_ratio,
            min_full_count: min_full_count.unwrap_or(min_count),
            min_full_ratio: min_full_ratio.unwrap_or(min_ratio),
        };
        // `full_count` is a part of `count`: whatever passes the larger
        // threshold on the part has passed the smaller one on the whole.
        if thresholds.min_full_count > thresholds.min_count {
            return Err(Error::invalid(format!(
                "--min-full-count ({}) is larger than --min-count ({}). The reads of a sequence with the same flanks are a part of all its reads, so --min-count would never take effect. Lower --min-full-count, or raise --min-count to at least {}",
                thresholds.min_full_count, thresholds.min_count, thresholds.min_full_count
            )));
        }
        Ok(thresholds)
    }

    /// Whether the flank versions have thresholds of their own.
    pub fn differ_by_level(&self) -> bool {
        self.min_full_count != self.min_count || self.min_full_ratio != self.min_ratio
    }
}

/// The columns that identify donor, gene and allele in a table of variants.
#[derive(Debug, Clone, Copy)]
pub struct VariantColumns<'a> {
    pub well: &'a str,
    pub case: &'a str,
    pub gene: &'a str,
    /// Allele (or nearest database allele) name.
    pub name: &'a str,
    /// Allele sequence without read context.
    pub sequence: &'a str,
}

impl<'a> VariantColumns<'a> {
    fn donor_gene(&self) -> [&'a str; 3] {
        [self.well, self.case, self.gene]
    }

    fn allele(&self) -> [&'a str; 4] {
        [self.well, self.case, self.name, self.sequence]
    }

    fn sort_order(&self) -> [&'a str; 5] {
        [self.well, self.case, self.gene, self.name, self.sequence]
    }
}

/// `count` for every row: `full_count` summed over the allele's variants.
pub fn allele_counts(
    frame: &Frame,
    columns: &VariantColumns<'_>,
    full_count: &[i64],
) -> Result<Vec<i64>> {
    Ok(frame
        .group_by(&columns.allele())?
        .broadcast(|rows| rows.iter().map(|&r| full_count[r]).sum::<i64>()))
}

/// `values ./ maximum(values)` within each donor and gene.
pub fn ratio_to_gene_max(
    frame: &Frame,
    columns: &VariantColumns<'_>,
    values: &[i64],
) -> Result<Vec<f64>> {
    Ok(frame.group_by(&columns.donor_gene())?.map_rows(|rows| {
        let max = rows.iter().map(|&r| values[r]).max().unwrap_or(1) as f64;
        rows.iter().map(|&r| values[r] as f64 / max).collect()
    }))
}

/// Order rows by donor, gene, allele; within an allele the best-supported
/// variant comes first.
pub fn sort_variants(frame: &Frame, columns: &VariantColumns<'_>) -> Result<Frame> {
    frame
        .sorted(&[SortKey::desc("full_count"), SortKey::desc("count")])?
        .sorted_asc(&columns.sort_order())
}

/// Number the variants of every allele in row order (`flank_index`, from 1)
/// and keep the first `top`. Rows must already be in [`sort_variants`]
/// order for the numbering to mean "by support".
pub fn rank_variants(frame: &Frame, columns: &VariantColumns<'_>, top: usize) -> Result<Frame> {
    let flank_index: Vec<i64> = frame
        .group_by(&columns.sort_order())?
        .map_rows(|rows| (1..=rows.len() as i64).collect());
    let mask: Vec<bool> = flank_index.iter().map(|&i| i as usize <= top).collect();
    let mut ranked = frame.clone();
    ranked.set_column("flank_index", Column::from_ints(flank_index))?;
    Ok(ranked.filter(&mask))
}

/// One row per allele of a donor: `true` on the first of its variant rows.
///
/// Totals and medians of `count` must use each allele once, because
/// `count` repeats on every variant row.
pub fn first_variant_rows(frame: &Frame, columns: &VariantColumns<'_>) -> Result<Vec<bool>> {
    let mut first = vec![false; frame.nrows()];
    for row in frame.group_by(&columns.allele())?.first_rows() {
        first[row] = true;
    }
    Ok(first)
}

#[cfg(test)]
mod tests {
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

        // The columns go to the end of a table, wherever they stood.
        let mut table = Frame::from_columns([
            ("expected_errors_median", Column::from_floats([1.0])),
            ("a", Column::from_ints([1])),
            ("expected_errors_mean", Column::from_floats([1.0])),
            ("b", Column::from_ints([1])),
        ])
        .unwrap();
        table = columns_last(&table, &READ_ERROR_COLUMNS).unwrap();
        assert_eq!(
            table.names(),
            ["a", "b", "expected_errors_mean", "expected_errors_median"]
        );
        let bare = Frame::from_columns([("a", Column::from_ints([1]))]).unwrap();
        assert_eq!(
            columns_last(&bare, &READ_ERROR_COLUMNS).unwrap().names(),
            ["a"]
        );
    }

    use super::*;

    #[test]
    fn the_flank_level_follows_the_sequence_level_unless_it_is_set() {
        let same = CountThresholds::new(5, 0.1, None, None).unwrap();
        assert_eq!(same, CountThresholds::same(5, 0.1));
        assert!(!same.differ_by_level());
        let own = CountThresholds::new(5, 0.1, Some(2), Some(0.3)).unwrap();
        assert_eq!((own.min_full_count, own.min_full_ratio), (2, 0.3));
        assert!(own.differ_by_level());
        // A ratio of flank versions may be above or below that of the
        // sequence: any combination is meaningful.
        assert!(CountThresholds::new(5, 0.5, None, Some(0.9)).is_ok());
    }

    #[test]
    fn a_flank_count_above_the_sequence_count_is_refused() {
        let refused = CountThresholds::new(5, 0.1, Some(8), None)
            .unwrap_err()
            .to_string();
        assert!(refused.contains("--min-full-count (8) is larger than --min-count (5)"));
        assert!(refused.contains("raise --min-count to at least 8"));
        assert!(CountThresholds::new(5, 0.1, Some(5), None).is_ok());
    }

    const COLUMNS: VariantColumns<'static> = VariantColumns {
        well: "well",
        case: "case",
        gene: "gene",
        name: "name",
        sequence: "sequence",
    };

    /// Donor D1: A*01 in three contexts (5, 9 and 2 reads), A*02 in one (4).
    fn variants() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D1"])),
            ("gene", Column::from_strings(["A", "A", "A", "A"])),
            (
                "name",
                Column::from_strings(["A*01", "A*02", "A*01", "A*01"]),
            ),
            (
                "sequence",
                Column::from_strings(["ACGT", "ACGA", "ACGT", "ACGT"]),
            ),
            ("context", Column::from_strings(["x", "x", "y", "z"])),
            ("full_count", Column::from_ints([5, 4, 9, 2])),
        ])
        .unwrap()
    }

    #[test]
    fn count_sums_the_variants_of_an_allele() {
        let frame = variants();
        let count = allele_counts(&frame, &COLUMNS, &[5, 4, 9, 2]).unwrap();
        assert_eq!(count, [16, 4, 16, 16]);
        assert_eq!(
            ratio_to_gene_max(&frame, &COLUMNS, &count).unwrap(),
            [1.0, 0.25, 1.0, 1.0]
        );
        assert_eq!(
            first_variant_rows(&frame, &COLUMNS).unwrap(),
            [true, true, false, false]
        );
    }

    #[test]
    fn variants_are_ranked_by_support_within_their_allele() {
        let mut frame = variants();
        frame
            .push_column("count", Column::from_ints([16, 4, 16, 16]))
            .unwrap();
        let sorted = sort_variants(&frame, &COLUMNS).unwrap();
        let ranked = rank_variants(&sorted, &COLUMNS, 2).unwrap();
        let context = ranked.strs("context").unwrap();
        let context: Vec<&str> = context.iter().map(|c| c.as_deref().unwrap()).collect();
        // A*01: y (9 reads) then x (5); z (2) is beyond the top two. Then A*02.
        assert_eq!(context, ["y", "x", "x"]);
        assert_eq!(
            ranked.ints("flank_index").unwrap(),
            [Some(1), Some(2), Some(1)]
        );
        assert_eq!(rank_variants(&sorted, &COLUMNS, 1).unwrap().nrows(), 2);
    }
}
