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

use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::io::index_sheet::SheetRow;

/// A well holds "much more" of a sequence with this many times the reads.
pub const MUCH_MORE: i64 = 10;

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
    pub fn passes(&self) -> bool {
        self.forward == Some(0) || self.reverse == Some(0) || self.beside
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
    /// Where none is tied: the one whose pair of indices differs from
    /// this one in the fewest bases, if that can be said of any.
    pub nearest: Option<Tie>,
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
                .filter(|(_, other)| *other >= MUCH_MORE * own)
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
            let tied: Vec<Tie> = ties.iter().copied().filter(Tie::passes).collect();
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
                nearest,
            }
        })
        .collect()
}

/// A row of a table of sequences per donor, as far as the wells are
/// worked out from it: its well, its sequence in capitals, and its reads
/// (`count`). A row without a well or a sequence gets nothing.
#[derive(Debug, Clone, Copy)]
pub struct Held<'a> {
    pub well: Option<i64>,
    pub sequence: Option<&'a str>,
    pub reads: i64,
}

/// Add the columns [`COLUMNS`] to a table of sequences per donor, whose
/// rows are `rows`: for every row, how many wells have its sequence, how
/// many have much more of it, which of those its reads could have come
/// from, and which is nearest where none is tied.
///
/// A well can have a sequence in several rows, one for every version of
/// its flanks or for every name it goes by. `count` is then the same
/// number in each of them, the reads of the sequence in the well, and is
/// taken once: the largest of them.
pub fn add_columns(table: &mut Frame, rows: &[Held<'_>], sheet: &[SheetRow]) -> Result<()> {
    let mut reads: HashMap<&str, HashMap<i64, i64>> = HashMap::new();
    for row in rows {
        if let (Some(well), Some(sequence)) = (row.well, row.sequence) {
            let held = reads.entry(sequence).or_default().entry(well).or_insert(0);
            *held = (*held).max(row.reads);
        }
    }
    let holders: HashMap<&str, HashMap<i64, Holder>> = reads
        .iter()
        .map(|(sequence, by_well)| {
            let found = holders_of(by_well, sheet)
                .into_iter()
                .map(|holder| (holder.well, holder))
                .collect();
            (*sequence, found)
        })
        .collect();
    let of_row = |row: usize| -> Option<&Holder> {
        let row = rows.get(row)?;
        holders.get(row.sequence?)?.get(&row.well?)
    };
    let rows = 0..table.nrows();
    let number = |value: &dyn Fn(&Holder) -> usize| {
        Column::Int(
            rows.clone()
                .map(|row| of_row(row).map(|holder| value(holder) as i64))
                .collect(),
        )
    };
    let text = |value: &dyn Fn(&Holder) -> Option<String>| {
        Column::Str(
            rows.clone()
                .map(|row| of_row(row).and_then(value))
                .collect(),
        )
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

    /// Add the columns to a table with the columns `well`, `sequence` and
    /// `count`.
    fn added(table: &mut Frame, sheet: &[SheetRow]) {
        let wells = table.ints("well").unwrap().to_vec();
        let counts = table.ints("count").unwrap().to_vec();
        let sequences: Vec<String> = table
            .column("sequence")
            .unwrap()
            .iter()
            .map(|value| value.text().to_ascii_uppercase())
            .collect();
        let rows: Vec<Held<'_>> = wells
            .iter()
            .zip(&counts)
            .zip(&sequences)
            .map(|((&well, &reads), sequence)| Held {
                well,
                sequence: Some(sequence.as_str()),
                reads: reads.unwrap_or(0),
            })
            .collect();
        add_columns(table, &rows, sheet).unwrap();
    }

    fn sheet(indices: &[(&str, &str)]) -> Vec<SheetRow> {
        indices
            .iter()
            .enumerate()
            .map(|(row, (forward, reverse))| SheetRow {
                forward_index: forward.to_string(),
                reverse_index: reverse.to_string(),
                case: format!("D{}", row + 1),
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
    fn the_columns_are_added_to_every_row_of_a_sequence() {
        let sheet = sheet(&[("ACGT", "TTTT"), ("ACGT", "GGGG"), ("", "")]);
        let mut table = Frame::from_columns([
            (
                "well",
                Column::Int(vec![Some(1), Some(2), Some(2), Some(3), None]),
            ),
            (
                "sequence",
                Column::from_strings(["AAAA", "AAAA", "CCCC", "AAAA", "AAAA"]),
            ),
            (
                "count",
                Column::Int(vec![Some(500), Some(20), Some(9), Some(30), Some(1)]),
            ),
        ])
        .unwrap();
        added(&mut table, &sheet);
        let cells = |name: &str| -> Vec<String> {
            table
                .column(name)
                .unwrap()
                .iter()
                .map(|v| {
                    if v.is_missing() {
                        String::new()
                    } else {
                        v.text()
                    }
                })
                .collect()
        };
        assert_eq!(table.names()[3..], COLUMNS);
        assert_eq!(cells("plate_wells"), ["3", "3", "1", "3", ""]);
        assert_eq!(cells("plate_wells_with_more"), ["0", "1", "0", "1", ""]);
        // Well 2 shares the forward index of well 1 and lies beside it.
        // Well 3 has no indices in the sheet and lies two wells away: the
        // one with much more is not tied, and how near it is cannot be said.
        assert_eq!(
            cells("plate_reads_could_come_from"),
            ["", "1:forward+beside", "", "", ""]
        );
        assert_eq!(cells("plate_nearest_well_with_more"), ["", "", "", "", ""]);
    }

    #[test]
    fn the_reads_of_a_sequence_in_a_well_are_counted_once() {
        // Well 1 has 40 reads of the sequence, written in three rows (as
        // with three versions of its flanks, one of them in small
        // letters); well 2, beside it, has 3.
        let sheet = sheet(&[("ACGT", "TTTT"), ("CCCC", "GGGG")]);
        let mut table = Frame::from_columns([
            (
                "well",
                Column::Int(vec![Some(1), Some(1), Some(1), Some(2)]),
            ),
            (
                "sequence",
                Column::from_strings(["AAAA", "AAAA", "aaaa", "AAAA"]),
            ),
            (
                "count",
                Column::Int(vec![Some(40), Some(40), Some(40), Some(3)]),
            ),
        ])
        .unwrap();
        added(&mut table, &sheet);
        assert_eq!(
            table.ints("plate_wells_with_more").unwrap(),
            vec![Some(0), Some(0), Some(0), Some(1)]
        );
        // Forty reads are more than ten times three: well 1 has much
        // more. Beside 5 reads in well 2 it has not; its three rows added
        // up, 120 reads, would have.
        table
            .set_column(
                "count",
                Column::Int(vec![Some(40), Some(40), Some(40), Some(5)]),
            )
            .unwrap();
        added(&mut table, &sheet);
        assert_eq!(
            table.ints("plate_wells_with_more").unwrap(),
            vec![Some(0), Some(0), Some(0), Some(0)]
        );
        assert_eq!(
            table.strs("plate_reads_could_come_from").unwrap(),
            vec![None, None, None, None]
        );
    }
}
