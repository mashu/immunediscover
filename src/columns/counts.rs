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
//! within their allele (`flank_index`) and the best are reported
//! (`--flank-variants`).
//!
//! Every rule is written once, on the rows of the groups it works in, and
//! is used in two ways: on a table, whose columns [`VariantColumns`] names,
//! and on the typed rows of a command, which give a [`Variant`] each.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::hash::Hash;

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
    pub donor: &'a str,
    pub gene: &'a str,
    /// Allele (or nearest database allele) name.
    pub name: &'a str,
    /// Allele sequence without read context.
    pub sequence: &'a str,
}

impl<'a> VariantColumns<'a> {
    fn donor_gene(&self) -> [&'a str; 3] {
        [self.well, self.donor, self.gene]
    }

    pub fn allele(&self) -> [&'a str; 4] {
        [self.well, self.donor, self.name, self.sequence]
    }

    fn sort_order(&self) -> [&'a str; 5] {
        [self.well, self.donor, self.gene, self.name, self.sequence]
    }
}

/// Who and what a typed row of reads is: the values that
/// [`VariantColumns`] names in a table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Variant<'a> {
    pub well: &'a str,
    pub donor: &'a str,
    pub gene: &'a str,
    /// Allele (or nearest database allele) name.
    pub name: &'a str,
    /// Allele sequence without read context.
    pub sequence: &'a str,
}

impl<'a> Variant<'a> {
    fn donor_gene(&self) -> [&'a str; 3] {
        [self.well, self.donor, self.gene]
    }

    fn allele(&self) -> [&'a str; 4] {
        [self.well, self.donor, self.name, self.sequence]
    }

    fn sort_order(&self) -> [&'a str; 5] {
        [self.well, self.donor, self.gene, self.name, self.sequence]
    }
}

/// The reads of a variant that decide its place among the variants of its
/// allele: `full_count`, then `count`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Support {
    pub full_count: i64,
    pub count: i64,
}

/// The rows of every group of equal keys, the groups in the order of
/// their first rows, as [`Frame::group_by`] gives them for a table.
pub fn groups_of<K: Eq + Hash>(keys: impl IntoIterator<Item = K>) -> Vec<Vec<usize>> {
    let mut group_of: HashMap<K, usize> = HashMap::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (row, key) in keys.into_iter().enumerate() {
        let next = groups.len();
        let group = *group_of.entry(key).or_insert(next);
        match groups.get_mut(group) {
            Some(rows) => rows.push(row),
            None => groups.push(vec![row]),
        }
    }
    groups
}

/// For every row, `values` summed over the rows of its group.
fn summed<'g>(groups: impl IntoIterator<Item = &'g [usize]>, values: &[i64]) -> Vec<i64> {
    let mut sums = vec![0; values.len()];
    for rows in groups {
        let sum: i64 = rows.iter().map(|&row| values[row]).sum();
        for &row in rows {
            sums[row] = sum;
        }
    }
    sums
}

/// For every row, its value as a share of the largest value of its group.
fn shares_of_largest<'g>(
    groups: impl IntoIterator<Item = &'g [usize]>,
    values: &[i64],
) -> Vec<f64> {
    let mut shares = vec![0.0; values.len()];
    for rows in groups {
        // A row stands for at least one read, so the largest is never 0.
        let max = rows.iter().map(|&r| values[r]).max().unwrap_or(1).max(1) as f64;
        for &row in rows {
            shares[row] = values[row] as f64 / max;
        }
    }
    shares
}

/// For every row, its place in its group in row order, from 1.
fn numbered<'g>(groups: impl IntoIterator<Item = &'g [usize]>, rows: usize) -> Vec<i64> {
    let mut places = vec![0; rows];
    for group in groups {
        for (place, &row) in group.iter().enumerate() {
            places[row] = place as i64 + 1;
        }
    }
    places
}

/// `count` for every row: `full_count` summed over the allele's variants.
pub fn allele_counts(
    frame: &Frame,
    columns: &VariantColumns<'_>,
    full_count: &[i64],
) -> Result<Vec<i64>> {
    Ok(summed(
        frame.group_by(&columns.allele())?.iter(),
        full_count,
    ))
}

/// [`allele_counts`] of typed rows.
pub fn allele_counts_of(variants: &[Variant<'_>], full_count: &[i64]) -> Vec<i64> {
    let groups = groups_of(variants.iter().map(Variant::allele));
    summed(groups.iter().map(Vec::as_slice), full_count)
}

/// Every value as a share of the largest value of its donor and gene.
pub fn ratio_to_gene_max(
    frame: &Frame,
    columns: &VariantColumns<'_>,
    values: &[i64],
) -> Result<Vec<f64>> {
    Ok(shares_of_largest(
        frame.group_by(&columns.donor_gene())?.iter(),
        values,
    ))
}

/// [`ratio_to_gene_max`] of typed rows.
pub fn ratio_to_gene_max_of(variants: &[Variant<'_>], values: &[i64]) -> Vec<f64> {
    let groups = groups_of(variants.iter().map(Variant::donor_gene));
    shares_of_largest(groups.iter().map(Vec::as_slice), values)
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

/// The order of [`sort_variants`] for two typed rows: by donor, gene and
/// allele, within an allele the variant with the most reads first, and
/// of variants with the same reads the one that `rest`, the rest of their
/// rows, puts first.
pub fn variant_order(
    (a, of_a): (Variant<'_>, Support),
    (b, of_b): (Variant<'_>, Support),
    rest: impl FnOnce() -> Ordering,
) -> Ordering {
    a.sort_order()
        .cmp(&b.sort_order())
        .then(of_b.full_count.cmp(&of_a.full_count))
        .then(of_b.count.cmp(&of_a.count))
        .then_with(rest)
}

/// Number the variants of every allele in row order (`flank_index`, from 1)
/// and keep the first `top`. Rows must already be in [`sort_variants`]
/// order for the numbering to mean "by support".
pub fn rank_variants(frame: &Frame, columns: &VariantColumns<'_>, top: usize) -> Result<Frame> {
    let flank_index = numbered(frame.group_by(&columns.sort_order())?.iter(), frame.nrows());
    let mask: Vec<bool> = flank_index.iter().map(|&i| i as usize <= top).collect();
    let mut ranked = frame.clone();
    ranked.set_column("flank_index", Column::from_ints(flank_index))?;
    Ok(ranked.filter(&mask))
}

/// `flank_index` of typed rows in [`variant_order`]: their places among
/// the variants of their allele, from 1.
pub fn flank_indices_of(variants: &[Variant<'_>]) -> Vec<i64> {
    let groups = groups_of(variants.iter().map(Variant::sort_order));
    numbered(groups.iter().map(Vec::as_slice), variants.len())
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
        donor: "donor",
        gene: "gene",
        name: "name",
        sequence: "sequence",
    };

    /// Donor D1: A*01 in three contexts (5, 9 and 2 reads), A*02 in one (4).
    fn variants() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1])),
            ("donor", Column::from_strings(["D1", "D1", "D1", "D1"])),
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

    /// Typed rows are counted, shared out and ordered as the same rows of
    /// a table: the rows of [`variants`].
    #[test]
    fn typed_rows_are_counted_and_ordered_as_the_rows_of_a_table() {
        let rows = [
            ("A*01", "ACGT", "x", 5),
            ("A*02", "ACGA", "x", 4),
            ("A*01", "ACGT", "y", 9),
            ("A*01", "ACGT", "z", 2),
        ];
        let variant = |(name, sequence, _, _): (&'static str, &'static str, &str, i64)| Variant {
            well: "1",
            donor: "D1",
            gene: "A",
            name,
            sequence,
        };
        let typed: Vec<Variant<'_>> = rows.iter().map(|&row| variant(row)).collect();
        let full_count: Vec<i64> = rows.iter().map(|row| row.3).collect();
        // A*01: 5 + 9 + 2 reads; A*02: 4, a quarter of the most in gene A.
        let count = allele_counts_of(&typed, &full_count);
        assert_eq!(count, [16, 4, 16, 16]);
        assert_eq!(
            count,
            allele_counts(&variants(), &COLUMNS, &full_count).unwrap()
        );
        assert_eq!(ratio_to_gene_max_of(&typed, &count), [1.0, 0.25, 1.0, 1.0]);
        // A*01 by its reads, y (9), x (5), z (2); then A*02.
        let mut order: Vec<usize> = (0..rows.len()).collect();
        order.sort_by(|&a, &b| {
            let support = |row: usize| Support {
                full_count: full_count[row],
                count: count[row],
            };
            variant_order((typed[a], support(a)), (typed[b], support(b)), || {
                rows[a].2.cmp(rows[b].2)
            })
        });
        let context: Vec<&str> = order.iter().map(|&row| rows[row].2).collect();
        assert_eq!(context, ["y", "x", "z", "x"]);
        let mut table = variants();
        table
            .push_column("count", Column::from_ints(count))
            .unwrap();
        let sorted = sort_variants(&table, &COLUMNS).unwrap();
        let written: Vec<Option<String>> = context.iter().map(|c| Some(c.to_string())).collect();
        assert_eq!(sorted.strs("context").unwrap(), written);
        let in_order: Vec<Variant<'_>> = order.iter().map(|&row| typed[row]).collect();
        assert_eq!(flank_indices_of(&in_order), [1, 2, 3, 1]);
        assert_eq!(
            rank_variants(&sorted, &COLUMNS, 3)
                .unwrap()
                .ints("flank_index")
                .unwrap(),
            [1, 2, 3, 1].map(Some)
        );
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
