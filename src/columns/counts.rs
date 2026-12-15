//! Counting sequences and their flank variants: `count`, `ratio`,
//! `full_count`, `full_ratio` and `flank_index`, with one meaning in every
//! command that reports reads of a sequence in a donor.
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

/// Names of the counting columns, in table order.
pub const COLUMNS: [&str; 5] = ["count", "ratio", "full_count", "full_ratio", "flank_index"];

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
            return Err(Error::settings(format!(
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

    pub fn allele(&self) -> [&'a str; 4] {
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

/// Every value as a share of the largest value of its donor and gene.
pub fn ratio_to_gene_max(
    frame: &Frame,
    columns: &VariantColumns<'_>,
    values: &[i64],
) -> Result<Vec<f64>> {
    Ok(frame.group_by(&columns.donor_gene())?.map_rows(|rows| {
        // A row stands for at least one read, so the largest is never 0.
        let max = rows.iter().map(|&r| values[r]).max().unwrap_or(1).max(1) as f64;
        rows.iter().map(|&r| values[r] as f64 / max).collect()
    }))
}

/// Order rows by donor, gene, allele; within an allele the best-supported
/// variant comes first.
///
/// Variants with the same reads are told apart by the rest of their
/// row, never by the order they came in: that order is the order of the
/// reads in the file, and the same reads in another order must give the
/// same table, with the same variant first.
pub fn sort_variants(frame: &Frame, columns: &VariantColumns<'_>) -> Result<Frame> {
    let order = columns.sort_order();
    let mut keys: Vec<SortKey> = order.iter().map(|&name| SortKey::asc(name)).collect();
    keys.push(SortKey::desc("full_count"));
    keys.push(SortKey::desc("count"));
    let decided: Vec<&str> = order
        .iter()
        .copied()
        .chain(["full_count", "count"])
        .collect();
    keys.extend(
        frame
            .names()
            .iter()
            .filter(|name| !decided.contains(&name.as_str()))
            .map(|name| SortKey::asc(name.as_str())),
    );
    frame.sorted(&keys)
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

    #[test]
    fn variants_with_the_same_reads_stand_in_one_order_whatever_order_they_came_in() {
        let mut frame = variants();
        frame
            .set_column("full_count", Column::from_ints([7, 4, 7, 7]))
            .unwrap();
        frame
            .push_column("count", Column::from_ints([21, 4, 21, 21]))
            .unwrap();
        let contexts = |frame: &Frame| -> Vec<String> {
            let sorted = sort_variants(frame, &COLUMNS).unwrap();
            let context = sorted.strs("context").unwrap();
            context.iter().map(|c| c.clone().unwrap()).collect()
        };
        // The three versions of A*01 have seven reads each: the rest of
        // the row decides, here the context.
        let expected = ["x", "y", "z", "x"];
        assert_eq!(contexts(&frame), expected);
        for order in [[3, 2, 1, 0], [2, 0, 3, 1], [1, 3, 0, 2]] {
            assert_eq!(contexts(&frame.take(&order)), expected, "{order:?}");
        }
    }
}
