//! What is kept of the reads of every well, counts and sums alone, and
//! the table of the wells made from it.

use std::collections::BTreeMap;

use crate::commands::preprocess::wells::Well;
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
use crate::pairs::expected::{count_in, DECIMALS};

use super::assign::AssignedRead;

/// What is kept of the reads of a well: counts and sums, nothing of a
/// single read. How long the reads are, how sure they are, and, for
/// merged reads whose names say so, how their two reads lay on each
/// other.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct OfWell {
    /// The donor and the two indices of the row of the sheet.
    case: String,
    forward_index: String,
    reverse_index: String,
    /// The reads, the sum of their lengths and the sum of the squares
    /// of their lengths.
    reads: usize,
    length: u128,
    length_squared: u128,
    /// The reads that have expected errors, by that number in units of
    /// its last decimal place ([`DECIMALS`]).
    by_expected_errors: BTreeMap<u64, usize>,
    /// Reads whose names give an overlap and a number of differing
    /// bases; the sums of both; and the reads that differed at all.
    merged: usize,
    overlap: usize,
    differences: usize,
    differing: usize,
}

/// A number of expected errors in units of its last decimal place.
fn in_units(expected_errors: f64) -> u64 {
    (expected_errors * 10f64.powi(DECIMALS as i32)).round() as u64
}

impl OfWell {
    pub(super) fn new(well: &Well) -> Self {
        OfWell {
            case: well.case.clone(),
            forward_index: well.forward.text(),
            reverse_index: well.reverse.text(),
            reads: 0,
            length: 0,
            length_squared: 0,
            by_expected_errors: BTreeMap::new(),
            merged: 0,
            overlap: 0,
            differences: 0,
            differing: 0,
        }
    }

    pub(super) fn add(&mut self, read: &AssignedRead<'_>) {
        let length = read.sequence.len() as u128;
        self.reads += 1;
        self.length += length;
        self.length_squared += length * length;
        if let Some(expected) = read.expected_errors {
            *self
                .by_expected_errors
                .entry(in_units(expected))
                .or_default() += 1;
        }
        // For a merged read whose name says so: the bases its two reads
        // shared, and those on which they differed.
        if let (Some(overlap), Some(differences)) = (
            count_in(read.name, "overlap"),
            count_in(read.name, "differences"),
        ) {
            self.merged += 1;
            self.overlap += overlap;
            self.differences += differences;
            self.differing += usize::from(differences > 0);
        }
    }

    /// The reads that were given to the well.
    pub(super) fn reads(&self) -> usize {
        self.reads
    }

    /// The mean length of the reads.
    fn mean_length(&self) -> Option<f64> {
        (self.reads > 0).then_some(self.length as f64 / self.reads as f64)
    }

    /// The standard deviation of the lengths of the reads, as that of a
    /// sample (with `n - 1`); not known for fewer than two reads.
    fn std_length(&self) -> Option<f64> {
        let reads = self.reads as u128;
        // n times the sum of the squared distances from the mean, in
        // whole numbers.
        let spread = (reads * self.length_squared).checked_sub(self.length * self.length)?;
        (reads > 1).then(|| (spread as f64 / (reads * (reads - 1)) as f64).sqrt())
    }

    /// The median of the expected errors of the reads that have them:
    /// the middle value, or the mean of the two middle values of an
    /// even number of reads.
    fn median_expected_errors(&self) -> Option<f64> {
        let reads: usize = self.by_expected_errors.values().sum();
        // The two middle reads in the order of their values, from 0;
        // one and the same read for an odd number.
        let (lower, upper) = (reads.checked_sub(1)? / 2, reads / 2);
        let mut seen = 0usize;
        let mut middle = [None, None];
        for (units, count) in &self.by_expected_errors {
            let reached = seen + count;
            for (wanted, found) in [lower, upper].into_iter().zip(&mut middle) {
                if found.is_none() && wanted < reached {
                    *found = Some(*units);
                }
            }
            seen = reached;
        }
        let [Some(lower), Some(upper)] = middle else {
            return None;
        };
        Some((lower + upper) as f64 / (2.0 * 10f64.powi(DECIMALS as i32)))
    }
}

/// The columns of the table of wells.
pub const WELL_COLUMNS: [&str; 11] = [
    "well",
    "case",
    "forward_index",
    "reverse_index",
    "count",
    "mean_length",
    "std_length",
    "expected_errors_median",
    "overlap_mean",
    "overlap_differences_mean",
    "reads_with_overlap_differences",
];

/// The wells of the sheet that could be given reads, sorted by well
/// ([`WELL_COLUMNS`]): `well`, the donor (`case`) and the two indices of
/// its row of the sheet, then `count`, `mean_length` and `std_length` of
/// its reads, the median of their expected errors, and for merged reads
/// the mean overlap of their two reads, the mean number of bases on
/// which they differed and the reads that differed at one base or more.
/// What is not known of the reads of a well is empty: the deviation of
/// the length of a single read, the expected errors of reads without
/// qualities, and everything but the count for a well without a read.
pub(super) fn well_statistics(of_wells: &BTreeMap<usize, OfWell>) -> Result<Frame> {
    let wells = || of_wells.values();
    let per_merged = |sum: &dyn Fn(&OfWell) -> usize| {
        Column::Float(
            wells()
                .map(|of| {
                    (of.merged > 0).then(|| round_digits(sum(of) as f64 / of.merged as f64, 2))
                })
                .collect(),
        )
    };
    let table = Frame::from_columns([
        (
            "well",
            Column::from_ints(of_wells.keys().map(|well| *well as i64)),
        ),
        (
            "case",
            Column::from_strings(wells().map(|of| of.case.as_str())),
        ),
        (
            "forward_index",
            Column::from_strings(wells().map(|of| of.forward_index.as_str())),
        ),
        (
            "reverse_index",
            Column::from_strings(wells().map(|of| of.reverse_index.as_str())),
        ),
        (
            "count",
            Column::from_ints(wells().map(|of| of.reads as i64)),
        ),
        (
            "mean_length",
            Column::Float(
                wells()
                    .map(|of| of.mean_length().map(|mean| round_digits(mean, 1)))
                    .collect(),
            ),
        ),
        (
            "std_length",
            Column::Float(
                wells()
                    .map(|of| of.std_length().map(|deviation| round_digits(deviation, 1)))
                    .collect(),
            ),
        ),
        (
            "expected_errors_median",
            Column::Float(wells().map(OfWell::median_expected_errors).collect()),
        ),
        ("overlap_mean", per_merged(&|of| of.overlap)),
        ("overlap_differences_mean", per_merged(&|of| of.differences)),
        (
            "reads_with_overlap_differences",
            Column::Int(
                wells()
                    .map(|of| (of.merged > 0).then_some(of.differing as i64))
                    .collect(),
            ),
        ),
    ])?;
    debug_assert_eq!(table.names(), WELL_COLUMNS);
    Ok(table)
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::commands::preprocess::pattern::Index;
    use crate::io::tsv::write_tsv;

    pub(crate) fn well(
        number: usize,
        forward: &str,
        reverse: &str,
        case: &str,
        kept: bool,
    ) -> Well {
        Well {
            number,
            forward: Index::new(forward),
            reverse: Index::new(reverse),
            case: case.to_string(),
            kept,
        }
    }

    fn assigned<'a>(
        well: &'a Well,
        name: &'a str,
        sequence: &'a str,
        expected_errors: Option<f64>,
    ) -> AssignedRead<'a> {
        AssignedRead {
            well,
            name,
            sequence,
            expected_errors,
        }
    }

    /// Lengths 250, 252 and 257: their mean is 759 / 3 = 253, and the
    /// squares of their distances from it are 9, 1 and 16, so that the
    /// deviation of the sample is the root of 26 / 2 = 13.
    #[test]
    fn the_reads_of_a_well_are_summed_up_as_they_come() {
        let well = well(3, "aacg", "GGTA", "D3", true);
        let mut of = OfWell::new(&well);
        assert_eq!((of.mean_length(), of.std_length()), (None, None));
        assert_eq!(of.median_expected_errors(), None);
        let reads = ["A".repeat(250), "A".repeat(252), "A".repeat(257)];
        of.add(&assigned(&well, "r1", &reads[0], Some(0.3)));
        // One read has a length and no deviation.
        assert_eq!((of.mean_length(), of.std_length()), (Some(250.0), None));
        assert_eq!(of.median_expected_errors(), Some(0.3));
        of.add(&assigned(&well, "r2", &reads[1], Some(0.1)));
        // The mean of the two middle values of an even number of reads.
        assert_eq!(of.median_expected_errors(), Some(0.2));
        of.add(&assigned(&well, "r3", &reads[2], Some(0.2)));
        assert_eq!(of.reads, 3);
        assert_eq!(of.mean_length(), Some(253.0));
        assert_eq!(of.std_length(), Some(13f64.sqrt()));
        assert_eq!(of.median_expected_errors(), Some(0.2));
        // A read without expected errors counts for the lengths only.
        of.add(&assigned(&well, "r4", &reads[0], None));
        assert_eq!(of.reads, 4);
        assert_eq!(of.median_expected_errors(), Some(0.2));
        of.add(&assigned(&well, "r5", &reads[0], Some(1.0)));
        assert_eq!(of.median_expected_errors(), Some(0.25));
        assert_eq!(
            (
                of.case.as_str(),
                of.forward_index.as_str(),
                of.reverse_index.as_str()
            ),
            ("D3", "AACG", "GGTA")
        );

        // Two values next to each other in the last decimal place.
        let mut close = OfWell::new(&well);
        close.add(&assigned(&well, "r1", "ACGT", Some(0.0169)));
        close.add(&assigned(&well, "r2", "ACGT", Some(0.017)));
        assert_eq!(close.median_expected_errors(), Some(0.01695));
        // The same length throughout: no spread at all.
        assert_eq!(close.std_length(), Some(0.0));
    }

    /// What merging wrote into the names of the reads is summed up; a
    /// name without it is not counted among the merged reads.
    #[test]
    fn overlaps_and_differences_are_read_from_the_names() {
        let well = well(1, "AACG", "GGTA", "D1", true);
        let mut of = OfWell::new(&well);
        of.add(&assigned(
            &well,
            "r1;ee=0.5;overlap=30;differences=2;",
            "ACGT",
            None,
        ));
        of.add(&assigned(
            &well,
            "r2;ee=0.1;overlap=20;differences=0;",
            "ACGT",
            None,
        ));
        of.add(&assigned(&well, "r3", "ACGT", None));
        of.add(&assigned(&well, "r4;overlap=20;", "ACGT", None));
        assert_eq!(
            (
                of.reads,
                of.merged,
                of.overlap,
                of.differences,
                of.differing
            ),
            (4, 2, 50, 2, 1)
        );
    }

    fn as_text(table: &Frame) -> String {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("wells.tsv");
        write_tsv(&path, table).unwrap();
        std::fs::read_to_string(path).unwrap()
    }

    /// The table of the wells has its columns whether reads were given
    /// to donors or not, and an empty cell for what is not known.
    #[test]
    fn the_table_of_the_wells_has_its_columns_and_empty_cells_for_what_is_not_known() {
        let header = format!("{}\n", WELL_COLUMNS.join("\t"));
        assert_eq!(as_text(&well_statistics(&BTreeMap::new()).unwrap()), header);

        let wells = [
            well(1, "AACG", "GGTA", "D1", true),
            well(12, "CCAA", "TTGG", "D2", true),
        ];
        let mut of_wells = BTreeMap::new();
        // Well 12 comes first in the reads and second in the table.
        let long = "A".repeat(256);
        let first = assigned(&wells[1], "r1", &long, None);
        of_wells
            .entry(12)
            .or_insert_with(|| OfWell::new(&wells[1]))
            .add(&first);
        let merged = [
            assigned(
                &wells[0],
                "r2;ee=0.25;overlap=30;differences=1;",
                "ACGTAC",
                Some(0.25),
            ),
            assigned(
                &wells[0],
                "r3;ee=0.75;overlap=21;differences=0;",
                "ACGTACGT",
                Some(0.75),
            ),
        ];
        for read in &merged {
            of_wells
                .entry(1)
                .or_insert_with(|| OfWell::new(&wells[0]))
                .add(read);
        }
        // Well 1: lengths 6 and 8, mean 7, deviation the root of
        // (1 + 1) / 1; expected errors 0.25 and 0.75, median 0.5;
        // overlaps 30 and 21, mean 25.5; 1 differing base in 2 reads.
        // Well 12: one read of 256 bases, no qualities, not merged.
        let expected = [
            header.as_str(),
            "1\tD1\tAACG\tGGTA\t2\t7.0\t1.4\t0.5\t25.5\t0.5\t1\n",
            "12\tD2\tCCAA\tTTGG\t1\t256.0\t\t\t\t\t\n",
        ]
        .concat();
        assert_eq!(as_text(&well_statistics(&of_wells).unwrap()), expected);
    }
}
