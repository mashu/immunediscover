//! Could the reads of a sequence in a well have come from another well?
//!
//! A sequence can stand in a well because the donor carries it, because
//! it formed there while the fragments were amplified, or because reads of
//! another well were given to this one. Reads change wells in two ways.
//! The wells of a plate are told apart by a forward and a reverse index; a
//! read that carries one index of its own well and one of another well is
//! given to the well with that pair of indices, if the sheet has one. And
//! liquid can pass between wells that lie beside each other.
//!
//! So for every well with a sequence, the wells are looked for that hold
//! much more of it ([`MUCH_MORE`] times its reads) and are tied to it: by
//! the same forward index, by the same reverse index, or by lying beside
//! it. Where none of them is tied, the one whose two indices are most
//! like those of the well is named, with the bases a read would have to
//! change.

use std::collections::HashMap;
use std::path::Path;

use super::results::Row;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::index_sheet::SheetRow;

/// A well holds "much more" of a sequence with this many times the reads.
/// Chosen: of the reads of a well, at most a few in a hundred are given
/// to another, so that reads that came from elsewhere are fewer than a
/// tenth of what is there.
pub const MUCH_MORE: i64 = 10;

/// Whether a well with `other` reads of a sequence holds much more of it
/// than one with `own`.
pub fn much_more(other: i64, own: i64) -> bool {
    other >= MUCH_MORE * own
}

/// Whether the reads of a sequence in a well can have come from another.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FromElsewhere {
    /// No other well has much more of it, or none that is tied.
    No,
    /// A well has much more of it, and whether reads pass from there to
    /// here is not known.
    Perhaps,
    /// A well that is tied has much more of it.
    Yes,
}

/// The columns that are written, in table order.
pub const COLUMNS: [&str; 4] = [
    "plate_wells",
    "plate_wells_with_more",
    "plate_reads_could_come_from",
    "plate_nearest_well_with_more",
];

/// Wells of a plate, in rows of twelve.
const ROWS: i64 = 8;
const IN_A_ROW: i64 = 12;

/// Where a well lies: its plate, row and column, from 0. Wells are
/// numbered from 1, row by row, 96 to a plate.
fn place_of(well: i64) -> (i64, i64, i64) {
    let index = well - 1;
    let on_plate = index.rem_euclid(ROWS * IN_A_ROW);
    (
        index.div_euclid(ROWS * IN_A_ROW),
        on_plate / IN_A_ROW,
        on_plate % IN_A_ROW,
    )
}

/// Whether two wells lie beside each other on one plate, corners included.
pub fn beside(a: i64, b: i64) -> bool {
    let (plate_a, row_a, column_a) = place_of(a);
    let (plate_b, row_b, column_b) = place_of(b);
    plate_a == plate_b && a != b && (row_a - row_b).abs().max((column_a - column_b).abs()) == 1
}

/// In how many bases two indices differ ([`crate::distance::hamming`]):
/// 0 for the same index, `None` where it cannot be said (an index is
/// missing, is a pattern and not plain bases, or the two are of different
/// lengths). An N, which any base fits, is no difference.
pub fn index_distance(a: &str, b: &str) -> Option<usize> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    if a == b {
        return Some(0);
    }
    let plain = |index: &str| index.bytes().all(|base| b"ACGTN".contains(&base));
    if !plain(a) || !plain(b) || a.len() != b.len() {
        return None;
    }
    crate::distance::hamming(a.as_bytes(), b.as_bytes())
}

/// How another well is tied to a well.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Tie {
    pub well: i64,
    /// Bases in which the forward and the reverse indices differ.
    pub forward: Option<usize>,
    pub reverse: Option<usize>,
    pub beside: bool,
}

impl Tie {
    /// Whether reads pass along the tie: a shared index, or lying beside.
    /// `None` where the indices cannot be compared and nothing else ties
    /// the two.
    pub fn passes(&self) -> Option<bool> {
        if self.forward == Some(0) || self.reverse == Some(0) || self.beside {
            Some(true)
        } else {
            (self.forward.is_some() && self.reverse.is_some()).then_some(false)
        }
    }

    /// `12:forward`, `25:beside`, `30:forward+reverse+beside`.
    fn passing_text(&self) -> String {
        let how: Vec<&str> = [
            (self.forward == Some(0), "forward"),
            (self.reverse == Some(0), "reverse"),
            (self.beside, "beside"),
        ]
        .into_iter()
        .filter_map(|(holds, name)| holds.then_some(name))
        .collect();
        format!("{}:{}", self.well, how.join("+"))
    }

    /// `17:3:2`: the well, and the bases in which its forward and its
    /// reverse index differ; a part is empty where it cannot be said.
    fn apart_text(&self) -> String {
        let count = |bases: Option<usize>| bases.map_or(String::new(), |n| n.to_string());
        format!(
            "{}:{}:{}",
            self.well,
            count(self.forward),
            count(self.reverse)
        )
    }
}

/// What is known of a well that has a sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Holder {
    pub well: i64,
    pub reads: i64,
    /// Wells of the plate with the sequence.
    pub wells: usize,
    /// Wells with at least [`MUCH_MORE`] times its reads.
    pub with_more: usize,
    /// Those of them a read can come from, most reads first.
    pub tied: Vec<Tie>,
    /// Whether it cannot be said of one of them if a read can.
    pub untold: bool,
    /// Where none is tied: the one whose pair of indices differs from
    /// this one in the fewest bases, if that can be said of any.
    pub nearest: Option<Tie>,
}

impl Holder {
    /// Whether its reads can have come from another well.
    pub fn strayed(&self) -> FromElsewhere {
        if !self.tied.is_empty() {
            FromElsewhere::Yes
        } else if self.untold {
            FromElsewhere::Perhaps
        } else {
            FromElsewhere::No
        }
    }
}

/// Make sure that `sheet`, read from `sheet_file`, is the sheet of the
/// wells of a table: every row of the table (read from `file`, its wells
/// numbers) has the donor that the sheet names for the well. The sheet of
/// another plate, or a table of two plates whose wells are both numbered
/// from 1, would tie wells to each other that never met.
pub fn check_donors(
    rows: &[Row],
    file: &Path,
    sheet: &[SheetRow],
    sheet_file: &Path,
) -> Result<()> {
    let named = |well: &str| {
        let place = well.parse::<usize>().ok()?.checked_sub(1)?;
        sheet.get(place).map(|row| row.donor.as_str())
    };
    let Some(other) = rows.iter().find(|row| named(&row.well) != Some(&row.donor)) else {
        return Ok(());
    };
    let in_sheet = match named(&other.well) {
        Some("") => "names no donor for that well".to_string(),
        Some(donor) => format!("names donor {donor} for that well"),
        None => format!("has only {} wells", sheet.len()),
    };
    Err(Error::parse(
        file,
        format!(
            "well {} has donor {}, and the index sheet {} {in_sheet}. Give the sheet the reads of this table were demultiplexed with. A table put together from several plates cannot be held against one sheet: take the plates one at a time. If donors were given other names since, give them the same names in the sheet",
            other.well,
            other.donor,
            sheet_file.display(),
        ),
    ))
}

/// The two indices of a well of the sheet (row `well` of it, from 1), or
/// empty texts for a well the sheet does not have.
fn indices_of(sheet: &[SheetRow], well: i64) -> (&str, &str) {
    usize::try_from(well - 1)
        .ok()
        .and_then(|row| sheet.get(row))
        .map_or(("", ""), |row| (&row.forward_index, &row.reverse_index))
}

/// The wells that have one sequence, each with the wells its reads could
/// have come from. `reads` are the reads of the sequence by well; wells
/// without reads are left out.
pub fn holders_of(reads: &HashMap<i64, i64>, sheet: &[SheetRow]) -> Vec<Holder> {
    // Most reads first; wells with the same reads in their order.
    let mut with_it: Vec<(i64, i64)> = reads
        .iter()
        .filter(|(_, reads)| **reads > 0)
        .map(|(well, reads)| (*well, *reads))
        .collect();
    with_it.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    with_it
        .iter()
        .map(|&(well, own)| {
            let (forward, reverse) = indices_of(sheet, well);
            let ties: Vec<Tie> = with_it
                .iter()
                .filter(|&&(_, other)| much_more(other, own))
                .map(|&(other, _)| {
                    let (other_forward, other_reverse) = indices_of(sheet, other);
                    Tie {
                        well: other,
                        forward: index_distance(forward, other_forward),
                        reverse: index_distance(reverse, other_reverse),
                        beside: beside(well, other),
                    }
                })
                .collect();
            let tied: Vec<Tie> = ties
                .iter()
                .copied()
                .filter(|tie| tie.passes() == Some(true))
                .collect();
            let changes = |tie: &Tie| Some(tie.forward? + tie.reverse?);
            // The first of those that are nearest, in the order of their reads.
            let nearest = if tied.is_empty() {
                ties.iter().filter(|tie| changes(tie).is_some()).fold(
                    None,
                    |best: Option<Tie>, tie| match best {
                        Some(found) if changes(&found) <= changes(tie) => Some(found),
                        _ => Some(*tie),
                    },
                )
            } else {
                None
            };
            Holder {
                well,
                reads: own,
                wells: with_it.len(),
                with_more: ties.len(),
                tied,
                untold: ties.iter().any(|tie| tie.passes().is_none()),
                nearest,
            }
        })
        .collect()
}

/// Add the columns [`COLUMNS`] to a table of sequences per donor: for
/// every row, how many wells have its sequence, how many have much more
/// of it, which of those its reads could have come from, and which is
/// nearest where none is tied. `of_row` is what is known of the well and
/// the sequence of every row; a row without it gets nothing.
pub fn add_columns(table: &mut Frame, of_row: &[Option<&Holder>]) -> Result<()> {
    let number = |value: &dyn Fn(&Holder) -> usize| {
        Column::Int(
            of_row
                .iter()
                .map(|holder| holder.map(|holder| value(holder) as i64))
                .collect(),
        )
    };
    let text = |value: &dyn Fn(&Holder) -> Option<String>| {
        Column::Str(of_row.iter().map(|holder| holder.and_then(value)).collect())
    };
    let columns = [
        number(&|holder| holder.wells),
        number(&|holder| holder.with_more),
        text(&|holder| {
            (!holder.tied.is_empty()).then(|| {
                holder
                    .tied
                    .iter()
                    .map(Tie::passing_text)
                    .collect::<Vec<_>>()
                    .join(";")
            })
        }),
        text(&|holder| holder.nearest.as_ref().map(Tie::apart_text)),
    ];
    for (name, column) in COLUMNS.into_iter().zip(columns) {
        if table.has_column(name) {
            table.set_column(name, column)?;
        } else {
            table.push_column(name, column)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sheet(indices: &[(&str, &str)]) -> Vec<SheetRow> {
        indices
            .iter()
            .enumerate()
            .map(|(row, (forward, reverse))| SheetRow {
                forward_index: forward.to_string(),
                reverse_index: reverse.to_string(),
                donor: format!("D{}", row + 1),
            })
            .collect()
    }

    #[test]
    fn wells_lie_in_rows_of_twelve_on_plates_of_ninety_six() {
        assert_eq!(place_of(1), (0, 0, 0));
        assert_eq!(place_of(12), (0, 0, 11));
        assert_eq!(place_of(13), (0, 1, 0));
        assert_eq!(place_of(96), (0, 7, 11));
        assert_eq!(place_of(97), (1, 0, 0));
        // Beside: next in the row, in the row below, and across a corner.
        assert!(beside(1, 2) && beside(1, 13) && beside(1, 14));
        // Not itself, not two apart, not the end of one row and the start
        // of the next, not the same place on another plate.
        assert!(!beside(1, 1) && !beside(1, 3) && !beside(12, 13) && !beside(1, 97));
    }

    #[test]
    fn indices_are_compared_base_by_base() {
        assert_eq!(index_distance("ACGT", "ACGT"), Some(0));
        assert_eq!(index_distance("ACGT", "ACGA"), Some(1));
        assert_eq!(index_distance("ACGT", "TGCA"), Some(4));
        // A missing index, another length, a pattern: it cannot be said.
        assert_eq!(index_distance("", "ACGT"), None);
        assert_eq!(index_distance("ACGT", "ACG"), None);
        assert_eq!(index_distance("AC.T", "ACGT"), None);
        // The same pattern is the same index.
        assert_eq!(index_distance("AC.T", "AC.T"), Some(0));
        // Any base fits an N: a read cannot tell two indices apart there.
        assert_eq!(index_distance("ACNT", "ACGA"), Some(1));
        assert_eq!(index_distance("NNNN", "ACGT"), Some(0));
    }

    #[test]
    fn reads_come_from_a_well_with_much_more_that_is_tied() {
        // Wells 1 and 5 share the forward index, wells 1 and 9 the reverse
        // one; well 14 lies across the corner of well 1; well 30 is tied
        // to none of them.
        let mut indices = vec![("AAAA", "CCCC"); 30];
        indices[0] = ("ACGT", "TTTT");
        indices[4] = ("ACGT", "GGGG");
        indices[8] = ("CCCC", "TTTT");
        indices[13] = ("GGGG", "AAAA");
        indices[19] = ("ACGT", "CAAC");
        indices[29] = ("ACGA", "TTTA");
        let sheet = sheet(&indices);
        let reads: HashMap<i64, i64> = [
            (1, 1000),
            (5, 100),
            (9, 100),
            (20, 101),
            (14, 5),
            (30, 7),
            (40, 0),
        ]
        .into_iter()
        .collect();
        let holders = holders_of(&reads, &sheet);
        let of = |well: i64| holders.iter().find(|h| h.well == well).unwrap();
        assert_eq!(holders.len(), 6, "a well without reads has none");
        assert!(holders.iter().all(|holder| holder.wells == 6));
        assert_eq!(holders[0].well, 1, "most reads first");
        // The well with the most: none has much more.
        assert_eq!(
            (of(1).with_more, of(1).tied.len(), of(1).nearest),
            (0, 0, None)
        );
        // Ten times as many is much more; a little less is not, shared
        // index or not.
        assert_eq!(of(5).with_more, 1);
        assert_eq!(of(5).tied[0].passing_text(), "1:forward");
        assert_eq!(of(9).tied[0].passing_text(), "1:reverse");
        assert_eq!((of(20).with_more, of(20).tied.len()), (0, 0));
        // Well 14: four wells have much more; the one beside it is tied.
        assert_eq!(of(14).with_more, 4);
        let tied: Vec<String> = of(14).tied.iter().map(Tie::passing_text).collect();
        assert_eq!(tied, ["1:beside"]);
        assert_eq!(of(14).nearest, None);
        // Well 30: much more in the same four, tied to none. The nearest
        // by its indices is well 1: one base in each index.
        assert_eq!((of(30).with_more, of(30).tied.len()), (4, 0));
        assert_eq!(of(30).nearest.unwrap().apart_text(), "1:1:1");
    }

    #[test]
    fn whether_reads_can_have_come_from_elsewhere_is_said_only_where_it_is_known() {
        let sheet = sheet(&[
            ("ACGT", "TTTT"),
            ("CCCC", "AAAA"),
            ("ACGT", "GGGG"),
            ("AC.T", "GGCC"),
        ]);
        let of = |reads: &[(i64, i64)], well: i64| {
            let holders = holders_of(&reads.iter().copied().collect(), &sheet);
            let held = holders.iter().find(|holder| holder.well == well);
            held.unwrap().strayed()
        };
        // Beside, and by the forward index.
        assert_eq!(of(&[(1, 500), (2, 20)], 2), FromElsewhere::Yes);
        assert_eq!(of(&[(1, 500), (3, 20)], 3), FromElsewhere::Yes);
        // Two wells apart with other indices; with too many reads.
        assert_eq!(of(&[(4, 500), (2, 500)], 2), FromElsewhere::No);
        assert_eq!(of(&[(1, 100), (2, 20)], 2), FromElsewhere::No);
        // An index that is a pattern, and a well that is not in the sheet:
        // no index is known to be shared, and none known not to be.
        assert_eq!(of(&[(4, 500), (2, 20)], 2), FromElsewhere::Perhaps);
        assert_eq!(of(&[(1, 500), (30, 20)], 30), FromElsewhere::Perhaps);
    }
}
