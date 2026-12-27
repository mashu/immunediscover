//! The wells of a plate as reads are given to them.
//!
//! A read belongs to the well whose pair of indices it carries: the
//! forward index where the layout of the reads has it, the reverse
//! index as its last bases, and no base of the read in both. In the
//! layout without an array index the forward index is the first bases
//! of the read; in the layout with one, the read starts with 2 bases,
//! then the array index, then 24 bases, then the forward index.

use fancy_regex::Regex;

use super::pattern::Index;
use crate::error::{Error, Result};
use crate::io::index_sheet::SheetRow;

/// The layout with an array index: bases before the array index, and
/// bases between it and the forward index of the well.
pub(super) const ARRAY_PREFIX_LEN: usize = 2;
pub(super) const ARRAY_SPACER_LEN: usize = 24;

/// Where the forward index of a well must stand in `read`: at its start
/// without an array index; with one, behind 2 bases, the array index and
/// 24 bases. `None` when the read does not carry the array index.
pub fn forward_index_start(read: &[u8], array_index: Option<&Index>) -> Option<usize> {
    match array_index {
        None => Some(0),
        Some(array) => array
            .stands_at(read, ARRAY_PREFIX_LEN)
            .then_some(ARRAY_PREFIX_LEN + array.len() + ARRAY_SPACER_LEN),
    }
}

/// A well of the index sheet that takes reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Well {
    /// The row of the sheet, from 1.
    pub number: usize,
    pub forward: Index,
    pub reverse: Index,
    /// The donor in the well.
    pub donor: String,
    /// Whether the donor of the well was asked for (`--donor-pattern`).
    pub kept: bool,
}

impl Well {
    /// Whether `read` carries the pair of indices of the well, the
    /// forward index standing from base `start` on (0 for the first
    /// base) and the reverse index as the last bases. The two indices
    /// are two stretches of the read: one in which they share a base
    /// holds one of them in part only.
    pub fn takes(&self, read: &[u8], start: usize) -> bool {
        start
            .checked_add(self.forward.len())
            .and_then(|end| end.checked_add(self.reverse.len()))
            .is_some_and(|needed| needed <= read.len())
            && self.forward.stands_at(read, start)
            && self.reverse.ends(read)
    }
}

/// The wells of the sheet that take reads. A row without indices stands
/// for a well that is not used: it keeps its number and takes no read.
/// With `keep_donor`, a well is marked as kept when the pattern is found
/// in the name of its donor; without, every well is kept.
pub fn wells_of(sheet: &[SheetRow], keep_donor: Option<&Regex>) -> Result<Vec<Well>> {
    sheet
        .iter()
        .enumerate()
        .filter(|(_, row)| row.is_used())
        .map(|(at, row)| {
            let kept = match keep_donor {
                None => true,
                Some(pattern) => pattern.is_match(&row.donor).map_err(|e| Error::Regex {
                    pattern: pattern.as_str().to_string(),
                    message: e.to_string(),
                })?,
            };
            Ok(Well {
                number: at + 1,
                forward: Index::new(&row.forward_index),
                reverse: Index::new(&row.reverse_index),
                donor: row.donor.clone(),
                kept,
            })
        })
        .collect()
}

/// The well whose pair of indices the read carries ([`Well::takes`]),
/// the forward index standing where the layout of the reads has it
/// ([`forward_index_start`]). A sheet in which two wells could take one
/// read is refused when it is read, so there is one such well at most,
/// whatever the order of the rows.
pub fn well_of<'a>(
    wells: &'a [Well],
    read: &[u8],
    array_index: Option<&Index>,
) -> Option<&'a Well> {
    let start = forward_index_start(read, array_index)?;
    wells.iter().find(|well| well.takes(read, start))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(forward: &str, reverse: &str, donor: &str) -> SheetRow {
        SheetRow {
            forward_index: forward.to_string(),
            reverse_index: reverse.to_string(),
            donor: donor.to_string(),
        }
    }

    /// Wells 1, 2, 4 and 5 of a sheet whose third row is not used.
    fn wells() -> Vec<Well> {
        wells_of(
            &[
                row("AACG", "GGTA", "D1"),
                row("CCAA", "TTGG", "D2"),
                row("", "", ""),
                row("ACGTAC", "TACGGA", "D4"),
                row("ACGW", "NNTT", "D5"),
            ],
            None,
        )
        .unwrap()
    }

    fn number_of(wells: &[Well], read: &str) -> Option<usize> {
        well_of(wells, read.as_bytes(), None).map(|well| well.number)
    }

    #[test]
    fn the_wells_are_the_rows_of_the_sheet_with_indices() {
        let wells = wells();
        let numbers: Vec<usize> = wells.iter().map(|well| well.number).collect();
        assert_eq!(numbers, [1, 2, 4, 5]);
        assert_eq!(wells[2].donor, "D4");
        assert!(wells.iter().all(|well| well.kept));
        assert_eq!(wells[0].forward, Index::new("AACG"));
        assert_eq!(wells[0].reverse, Index::new("GGTA"));
    }

    /// The pattern is looked for anywhere in the name of the donor.
    #[test]
    fn a_pattern_says_which_donors_are_kept() {
        let sheet = [
            row("AACG", "GGTA", "D1"),
            row("CCAA", "TTGG", "D10"),
            row("GGGG", "CCCC", "AD1"),
            row("TTTT", "AAAA", "d1"),
        ];
        let kept = |pattern: &str| -> Vec<bool> {
            let pattern = Regex::new(pattern).unwrap();
            wells_of(&sheet, Some(&pattern))
                .unwrap()
                .iter()
                .map(|well| well.kept)
                .collect()
        };
        assert_eq!(kept("D1"), [true, true, true, false]);
        assert_eq!(kept("^D1$"), [true, false, false, false]);
        assert_eq!(kept("^D[0-9]+$"), [true, true, false, false]);
        assert_eq!(kept("x"), [false; 4]);
    }

    #[test]
    fn a_read_belongs_to_the_well_whose_two_indices_it_carries() {
        let wells = wells();
        assert_eq!(number_of(&wells, "AACGTTTTTTTTGGTA"), Some(1));
        assert_eq!(number_of(&wells, "CCAATTTTTTTTTTGG"), Some(2));
        // The forward index of one well and the reverse index of another.
        assert_eq!(number_of(&wells, "AACGTTTTTTTTTTGG"), None);
        // One index alone.
        assert_eq!(number_of(&wells, "AACGTTTTTTTTTTTT"), None);
        assert_eq!(number_of(&wells, "TTTTTTTTTTTTGGTA"), None);
        // An index one base further in, at either end.
        assert_eq!(number_of(&wells, "TAACGTTTTTTTGGTA"), None);
        assert_eq!(number_of(&wells, "AACGTTTTTTTGGTAT"), None);
        // A base of an index that was not read, or read as another.
        assert_eq!(number_of(&wells, "AANGTTTTTTTTGGTA"), None);
        assert_eq!(number_of(&wells, "AACGTTTTTTTTGGTC"), None);
        // The read of well 1 from its other end: it starts with TACC
        // (GGTA turned round) and ends with CGTT (AACG turned round).
        assert_eq!(number_of(&wells, "TACCAAAAAAAACGTT"), None);
        // Reads shorter than an index, and no read at all.
        assert_eq!(number_of(&wells, "AAC"), None);
        assert_eq!(number_of(&wells, ""), None);
        // Whatever stands between the indices.
        assert_eq!(number_of(&wells, "AACGNNNNACGTNNGGTA"), Some(1));
    }

    /// The two indices are two stretches of the read. ACGTACGGA starts
    /// with ACGTAC and ends with TACGGA, which share its bases TAC: the
    /// read is too short to hold both.
    #[test]
    fn the_two_indices_share_no_base_of_the_read() {
        let wells = wells();
        assert_eq!(number_of(&wells, "ACGTACGGA"), None);
        // AACGGTA starts with AACG and ends with GGTA, sharing one G.
        assert_eq!(number_of(&wells, "AACGGTA"), None);
        // The two indices and nothing between them.
        assert_eq!(number_of(&wells, "ACGTACTACGGA"), Some(4));
        assert_eq!(number_of(&wells, "AACGGGTA"), Some(1));
        assert_eq!(number_of(&wells, "ACGTACTTACGGA"), Some(4));
    }

    #[test]
    fn a_letter_for_several_bases_fits_each_of_them() {
        let wells = wells();
        // W is A or T; N fits any base and a base that was not read.
        assert_eq!(number_of(&wells, "ACGACCCCGATT"), Some(5));
        assert_eq!(number_of(&wells, "ACGTCCCCGATT"), Some(5));
        assert_eq!(number_of(&wells, "ACGACCCCNNTT"), Some(5));
        assert_eq!(number_of(&wells, "ACGCCCCCGATT"), None);
        assert_eq!(number_of(&wells, "ACGNCCCCGATT"), None);
    }

    /// The well of a read does not depend on the order of the rows.
    #[test]
    fn the_order_of_the_wells_decides_nothing() {
        let wells = wells();
        let mut other_order = wells.clone();
        other_order.reverse();
        for read in [
            "AACGTTTTTTTTGGTA",
            "CCAATTTTTTTTTTGG",
            "ACGTACTACGGA",
            "ACGACCCCGATT",
            "AACGTTTTTTTTTTGG",
            "ACGTACGGA",
        ] {
            assert_eq!(
                number_of(&wells, read),
                number_of(&other_order, read),
                "{read}"
            );
        }
    }

    #[test]
    fn the_forward_index_stands_at_the_start_or_behind_the_array_index() {
        assert_eq!(forward_index_start(b"ACGT", None), Some(0));
        let array = Index::new("GGATCC");
        let spacer = "T".repeat(ARRAY_SPACER_LEN);
        let read = format!("AAGGATCC{spacer}ACGT");
        assert_eq!(forward_index_start(read.as_bytes(), Some(&array)), Some(32));
        // Another array index, or the same one at another place: not this layout.
        let other = format!("AAGGATCA{spacer}ACGT");
        assert_eq!(forward_index_start(other.as_bytes(), Some(&array)), None);
        let shifted = format!("AGGATCC{spacer}ACGT");
        assert_eq!(forward_index_start(shifted.as_bytes(), Some(&array)), None);
    }

    /// With an array index a read starts with 2 bases, the array index
    /// and 24 bases; then come the forward index of its well, the
    /// fragment and the reverse index.
    #[test]
    fn with_an_array_index_the_forward_index_stands_behind_it() {
        let wells = wells();
        let array = Index::new("GGATCC");
        let given = |read: &str, array_index: Option<&Index>| {
            well_of(&wells, read.as_bytes(), array_index).map(|well| well.number)
        };
        let spacer = "C".repeat(ARRAY_SPACER_LEN);
        let read = format!("TTGGATCC{spacer}AACGTTTTTTTTGGTA");
        assert_eq!(given(&read, Some(&array)), Some(1));
        // Without the array index the forward index is looked for at the start.
        assert_eq!(given(&read, None), None);
        // A read without the array index, and one with another.
        assert_eq!(given("AACGTTTTTTTTGGTA", Some(&array)), None);
        let other = format!("TTGGATCA{spacer}AACGTTTTTTTTGGTA");
        assert_eq!(given(&other, Some(&array)), None);
        // The spacer one base short: the forward index is not where it must be.
        let short = format!(
            "TTGGATCC{}AACGTTTTTTTTGGTA",
            "C".repeat(ARRAY_SPACER_LEN - 1)
        );
        assert_eq!(given(&short, Some(&array)), None);
        // The two indices share no base here either.
        let shared = format!("TTGGATCC{spacer}ACGTACGGA");
        assert_eq!(given(&shared, Some(&array)), None);
        let whole = format!("TTGGATCC{spacer}ACGTACTACGGA");
        assert_eq!(given(&whole, Some(&array)), Some(4));
    }
}
