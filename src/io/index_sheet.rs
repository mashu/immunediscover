//! The index sheet of a plate: one row per well, with the two indices
//! that tell the well apart and the donor in it.
//!
//! A well is the place of its row in the sheet, so nothing after the
//! line that names the columns is passed over: a blank line is a well
//! that is not used, like a row whose indices are left empty. An index
//! is a sequence of bases and nothing else. The sheet is refused when it
//! cannot say where a read belongs.

use std::collections::HashMap;
use std::path::Path;

use super::inputs::Input;
use super::tsv::{read_table, ReadOptions};
use crate::error::{Error, Result};

/// The columns of the sheet, in the order they have to stand in.
pub const INDEX_COLUMNS: [&str; 3] = ["forward_index", "reverse_index", "donor"];

/// The index sheet as an input of a command, for the check of the files
/// before the work starts. It is described here because it is read here
/// ([`read_sheet`]): a sheet the check refuses is a sheet that cannot be
/// read, whichever command asks for it.
pub fn sheet_input(path: &Path) -> Input<'_> {
    Input::table(path, "index sheet")
        .or_comma_separated()
        .columns(&INDEX_COLUMNS)
}

/// A row of the index sheet: the row number is the well, from 1. The
/// indices are in upper case; both are empty for a well that is not used.
#[derive(Debug)]
pub struct SheetRow {
    pub forward_index: String,
    pub reverse_index: String,
    pub donor: String,
}

impl SheetRow {
    /// Whether the well takes reads: a row without indices stands for a
    /// well that is not used.
    pub fn is_used(&self) -> bool {
        !self.forward_index.is_empty() && !self.reverse_index.is_empty()
    }
}

/// The letters of an index, for messages.
pub const INDEX_LETTERS: &str =
    "An index is written in the bases A, C, G and T. Where a place may hold one of several bases, write its code: R (A or G), Y (C or T), S (C or G), W (A or T), K (G or T), M (A or C), B (not A), D (not C), H (not G), V (not T) or N (any base)";

/// The bases a letter of an index stands for, as a set: A is 1, C is 2,
/// G is 4, T is 8, and a code for several bases (IUPAC) is their sum.
/// `None` for a letter that is no base. Lower case reads as upper case.
pub fn bases_of(letter: u8) -> Option<u8> {
    Some(match letter.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' => 15,
        _ => return None,
    })
}

/// An index as it is used: in upper case. `Err` with the first character
/// that is no base, for a text that is no index.
pub fn index_in_bases(text: &str) -> std::result::Result<String, char> {
    match text
        .chars()
        .find(|c| !c.is_ascii() || bases_of(*c as u8).is_none())
    {
        Some(other) => Err(other),
        None => Ok(text.to_ascii_uppercase()),
    }
}

/// The bases every letter of an index stands for ([`bases_of`]).
fn sets_of(index: &str) -> Vec<u8> {
    index
        .bytes()
        .map(|letter| bases_of(letter).unwrap_or(0))
        .collect()
}

/// An index as it stands in a read that lies the other way: read from
/// its other end, every base replaced by the one that pairs with it (A
/// with T, C with G).
fn turned(index: &[u8]) -> Vec<u8> {
    index
        .iter()
        .rev()
        .map(|set| ((set & 1) << 3) | ((set & 2) << 1) | ((set & 4) >> 1) | ((set & 8) >> 3))
        .collect()
}

/// Whether a read can carry both indices at one end: `a` and `b` are laid
/// on each other from the start of the read (`from_start`) or from its
/// end, and at every place they share a base that both allow.
fn can_stand_together(a: &[u8], b: &[u8], from_start: bool) -> bool {
    let shared = a.len().min(b.len());
    let (a, b) = if from_start {
        (a.get(..shared), b.get(..shared))
    } else {
        (a.get(a.len() - shared..), b.get(b.len() - shared..))
    };
    a.zip(b)
        .is_some_and(|(a, b)| a.iter().zip(b).all(|(x, y)| x & y != 0))
}

/// The bases of the forward and the reverse index of a row, each place
/// as the set of bases it allows ([`sets_of`]).
type IndexSets = (Vec<u8>, Vec<u8>);

/// The first two rows that pass `alike(first, second)`, each given as
/// its place in the sheet with the bases of its two indices; only rows
/// that take reads are asked.
fn first_pair(
    rows: &[SheetRow],
    alike: impl Fn(&IndexSets, &IndexSets) -> bool,
) -> Option<(usize, usize)> {
    let used: Vec<(usize, IndexSets)> = rows
        .iter()
        .enumerate()
        .filter(|(_, row)| row.is_used())
        .map(|(at, row)| {
            (
                at,
                (sets_of(&row.forward_index), sets_of(&row.reverse_index)),
            )
        })
        .collect();
    used.iter().enumerate().find_map(|(at, (first, a))| {
        used.iter()
            .skip(at + 1)
            .find(|(_, b)| alike(a, b))
            .map(|(second, _)| (*first, *second))
    })
}

/// The first two rows whose donors are two only by blanks before or after
/// the name, which nobody sees in a spreadsheet.
fn donors_told_apart_by_blanks(rows: &[SheetRow]) -> Option<(usize, usize)> {
    let mut first_of: HashMap<&str, usize> = HashMap::new();
    for (at, row) in rows.iter().enumerate().filter(|(_, row)| row.is_used()) {
        let first = *first_of.entry(row.donor.trim()).or_insert(at);
        if rows[first].donor != row.donor {
            return Some((first, at));
        }
    }
    None
}

/// The first two rows that one read could be given to, if there are any:
/// their forward indices can stand together at the start of a read, and
/// their reverse indices at its end.
fn rows_not_told_apart(rows: &[SheetRow]) -> Option<(usize, usize)> {
    first_pair(rows, |a, b| {
        can_stand_together(&a.0, &b.0, true) && can_stand_together(&a.1, &b.1, false)
    })
}

/// The first two rows of which one is the other turned round, if there
/// are any: a read that carries the pair of indices of the one carries
/// the pair of the other when it is read from its other end (its
/// reverse complement). A library holds fragments in both directions,
/// and the reads of the one donor that lie the other way would be given
/// to the other: nothing in such a read says which of the two it
/// belongs to.
///
/// This holds for reads that start with the forward index of their
/// well. A read with an array index before it starts with other bases,
/// and turned round it does not carry the layout of any well.
pub fn rows_turned_round(rows: &[SheetRow]) -> Option<(usize, usize)> {
    // The other row turned round starts with its reverse index turned
    // and ends with its forward index turned.
    first_pair(rows, |a, b| {
        can_stand_together(&a.0, &turned(&b.1), true)
            && can_stand_together(&a.1, &turned(&b.0), false)
    })
}

/// The rows (from 0) whose pair of indices is itself turned round: the
/// reverse index is the forward index read from its other end. A read of
/// such a well that lies the other way carries the pair of the well as
/// well, and nothing in the read says that it lies the other way. As for
/// [`rows_turned_round`], this holds for reads that start with the
/// forward index of their well.
pub fn rows_that_are_their_own_turn(rows: &[SheetRow]) -> Vec<usize> {
    let is_own_turn = |row: &SheetRow| {
        let forward = sets_of(&row.forward_index);
        let reverse = sets_of(&row.reverse_index);
        can_stand_together(&forward, &turned(&reverse), true)
            && can_stand_together(&reverse, &turned(&forward), false)
    };
    rows.iter()
        .enumerate()
        .filter(|(_, row)| row.is_used() && is_own_turn(row))
        .map(|(at, _)| at)
        .collect()
}

/// What is said of a sheet in which the rows `first` and `second` (from
/// 0) are each other turned round ([`rows_turned_round`]).
pub fn turned_round(path: &Path, first: usize, second: usize) -> Error {
    Error::parse(
        path,
        format!(
            "rows {} and {} of the index sheet cannot be told apart in a read that lies the other way: turned round (read from its other end, as its reverse complement), a read with the two indices of the one row has the two indices of the other. A library holds fragments in both directions, and the reads of the one donor that lie the other way would be given to the other donor. Give one of the two wells a pair of indices that is not the pair of the other turned round",
            first + 1,
            second + 1
        ),
    )
}

/// Read the index sheet: its rows in their order, the first being well 1.
/// The first line names the columns, as in every table. After it a blank
/// line is a row without indices; blank lines after the last row are no
/// rows. The sheet is refused when an index holds something that is no
/// base, when a row has one index but not the other or indices but no
/// donor, and when two rows cannot be told apart in the reads as they
/// stand. (Rows that are each other turned round are a matter of the
/// layout of the reads: [`rows_turned_round`].)
pub fn read_sheet(path: &Path) -> Result<Vec<SheetRow>> {
    // Nothing in the sheet is a number, whatever it looks like.
    let mut options = INDEX_COLUMNS
        .iter()
        .fold(ReadOptions::default(), |options, column| {
            options.text_column(column)
        })
        .blank_lines_as_rows();
    // Tabs, or commas for a sheet whose first line holds no tab.
    options.delimiter = None;
    let sheet = read_table(path, &options)?;
    if sheet.names() != INDEX_COLUMNS {
        let renamed: String = INDEX_COLUMNS
            .iter()
            .filter_map(|wanted| crate::renamed::column_note(wanted, sheet.names()))
            .map(|note| format!(". {note}"))
            .collect();
        return Err(Error::parse(
            path,
            format!(
                "the index sheet must have exactly the columns {}, in this order; it has: {}{renamed}",
                INDEX_COLUMNS.join(", "),
                sheet.names().join(", ")
            ),
        ));
    }
    let text = |name: &str, row: usize| -> Result<String> {
        let value = sheet.value(row, name)?;
        Ok(if value.is_missing() {
            String::new()
        } else {
            value.text()
        })
    };
    let fault = |row: usize, message: String| {
        Error::parse(
            path,
            format!("row {} of the index sheet {message}", row + 1),
        )
    };
    let mut rows = Vec::with_capacity(sheet.nrows());
    for row in 0..sheet.nrows() {
        let index = |name: &str, which: &str| -> Result<String> {
            let written = text(name, row)?;
            index_in_bases(&written).map_err(|other| {
                fault(
                    row,
                    format!(
                        "has the {which} index '{written}', and '{other}' is no base. {INDEX_LETTERS}"
                    ),
                )
            })
        };
        let found = SheetRow {
            forward_index: index("forward_index", "forward")?,
            reverse_index: index("reverse_index", "reverse")?,
            donor: text("donor", row)?,
        };
        if found.forward_index.is_empty() != found.reverse_index.is_empty() {
            let (has, lacks) = if found.forward_index.is_empty() {
                ("reverse", "forward")
            } else {
                ("forward", "reverse")
            };
            return Err(fault(
                row,
                format!(
                    "has a {has} index but no {lacks} index. A well is told by both: give both, or leave both empty for a well that is not used"
                ),
            ));
        }
        // A name of blanks is no name: a read of such a donor would be a
        // read without one in every later table.
        if found.is_used() && found.donor.trim().is_empty() {
            return Err(fault(
                row,
                "has indices but no donor: write the name of the donor into the column donor, or leave the indices empty for a well that is not used".to_string(),
            ));
        }
        rows.push(found);
    }
    // Blank lines at the end of the file are no wells.
    while rows.last().is_some_and(|row| {
        row.forward_index.is_empty() && row.reverse_index.is_empty() && row.donor.is_empty()
    }) {
        rows.pop();
    }
    if let Some((first, second)) = donors_told_apart_by_blanks(&rows) {
        return Err(Error::parse(
            path,
            format!(
                "rows {} and {} of the index sheet have the donors '{}' and '{}', which differ only in blanks before or after the name. They would be two donors in every table: write the name of one donor the same way in all its wells",
                first + 1,
                second + 1,
                rows[first].donor,
                rows[second].donor
            ),
        ));
    }
    if let Some((first, second)) = rows_not_told_apart(&rows) {
        let (a, b) = (&rows[first], &rows[second]);
        let how = if a.forward_index == b.forward_index && a.reverse_index == b.reverse_index {
            "have the same pair of indices".to_string()
        } else {
            "cannot be told apart: a read that carries the two indices of the one also carries those of the other".to_string()
        };
        return Err(Error::parse(
            path,
            format!(
                "rows {} and {} of the index sheet {how}. A read is given to one well only, so every well needs a pair of indices of its own. Correct the indices, or leave them empty in the row of a well that is not used",
                first + 1,
                second + 1
            ),
        ));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "forward_index\treverse_index\tdonor\n";

    /// `D1` in one well and `D1 ` in another were two donors, without a
    /// word: an allele of one donor was then one seen in two.
    #[test]
    fn two_donors_that_differ_only_in_a_blank_are_refused() {
        for donor in ["D1 ", " D1", "D1\u{a0}"] {
            let said = sheet(&format!("AAAA\tCCCC\tD1\nGGGG\tTTTT\t{donor}\n"))
                .unwrap_err()
                .to_string();
            assert!(said.contains("rows 1 and 2"), "{said}");
            assert!(said.contains("differ only in blanks"), "{said}");
        }
        // One donor written the same way in both wells, two whose names
        // differ inside, and a well that is not used.
        assert!(sheet("AAAA\tCCCC\tD1 \nGGGG\tTTTT\tD1 \n").is_ok());
        assert!(sheet("AAAA\tCCCC\tD1\nGGGG\tTTTT\tD 1\n").is_ok());
        assert!(sheet("AAAA\tCCCC\tD1\n\t\tD1 \n").is_ok());
    }

    fn sheet(rows: &str) -> Result<Vec<SheetRow>> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("indices.tsv");
        std::fs::write(&path, format!("{HEADER}{rows}")).unwrap();
        read_sheet(&path)
    }

    fn refused(rows: &str) -> String {
        match sheet(rows) {
            Err(error) => error.to_string(),
            Ok(_) => panic!("the sheet should be refused:\n{rows}"),
        }
    }

    fn donors(rows: &[SheetRow]) -> Vec<&str> {
        rows.iter().map(|row| row.donor.as_str()).collect()
    }

    /// The well is the place of the row: a blank line and a row without
    /// indices are wells that are not used, and the rows after them keep
    /// their numbers. Blank lines at the end are no wells.
    #[test]
    fn a_row_keeps_its_place_whatever_stands_before_it() {
        for unused in ["\n", "\r\n", "\t\t\n", "\t\tB7\n"] {
            let rows = sheet(&format!("AACC\tGGTT\tD1\n{unused}CCAA\tTTGG\tD3\n\n\n")).unwrap();
            assert_eq!(rows.len(), 3, "{unused:?}");
            assert!(rows[0].is_used() && !rows[1].is_used() && rows[2].is_used());
            assert_eq!(rows[2].donor, "D3");
        }
        // A sheet that ends without a line break, and one of blank lines only.
        assert_eq!(donors(&sheet("AACC\tGGTT\tD1").unwrap()), ["D1"]);
        assert!(sheet("\n\n").unwrap().is_empty());
    }

    /// Nothing in the sheet is a number or a truth value: the cells are
    /// taken as they are written, indices in upper case.
    #[test]
    fn cells_are_text_and_indices_are_read_in_upper_donor() {
        let rows = sheet("aacc\tGgTt\t007\nACGW\tNNTT\ttrue\n").unwrap();
        assert_eq!(rows[0].forward_index, "AACC");
        assert_eq!(rows[0].reverse_index, "GGTT");
        assert_eq!(donors(&rows), ["007", "true"]);
        assert_eq!(rows[1].forward_index, "ACGW");
    }

    /// An index is bases: a pattern, a number, a blank or any other
    /// character is refused with the row it stands in.
    #[test]
    fn an_index_that_is_not_bases_is_refused() {
        for (cell, other) in [
            ("ACG[AT]TCA", '['),
            ("AAAA|CCCC", '|'),
            ("ACGT ", ' '),
            ("AC.T", '.'),
            ("1234", '1'),
            ("ACGU", 'U'),
            ("ACGÄ", 'Ä'),
        ] {
            let said = refused(&format!("AACC\tGGTT\tD1\n{cell}\tTTGG\tD2\n"));
            assert!(
                said.contains(&format!(
                    "row 2 of the index sheet has the forward index '{cell}', and '{other}' is no base"
                )),
                "{said}"
            );
            let said = refused(&format!("AACC\t{cell}\tD1\n"));
            assert!(
                said.contains("row 1 of the index sheet has the reverse index"),
                "{said}"
            );
        }
        // The message names the file and the letters that may be used, and no donor.
        let said = refused("AC-T\tGGTT\tsecret-donor\n");
        assert!(
            said.contains("indices.tsv") && said.contains("R (A or G)"),
            "{said}"
        );
        assert!(!said.contains("secret-donor"), "{said}");
    }

    #[test]
    fn half_a_pair_of_indices_or_a_well_without_a_donor_is_refused() {
        let said = refused("AACC\tGGTT\tD1\nCCAA\t\tD2\n");
        assert!(
            said.contains("row 2 of the index sheet has a forward index but no reverse index"),
            "{said}"
        );
        let said = refused("\tGGTT\tD1\n");
        assert!(
            said.contains("row 1 of the index sheet has a reverse index but no forward index"),
            "{said}"
        );
        let said = refused("AACC\tGGTT\tD1\nCCAA\tTTGG\t\n");
        assert!(
            said.contains("row 2 of the index sheet has indices but no donor"),
            "{said}"
        );
    }

    /// Two rows that one read could be given to are refused, with both
    /// rows named: the same pair twice, an index that is the start or the
    /// end of another, and letters that stand for the same base. Rows
    /// without indices are never such a pair.
    #[test]
    fn rows_that_cannot_be_told_apart_are_refused() {
        let said = refused("AACC\tGGTT\tD1\n\t\tA2\n\t\tA3\nCCAA\tTTGG\tD4\naacc\tGGTT\tD5\n");
        assert!(
            said.contains("rows 1 and 5 of the index sheet have the same pair of indices"),
            "{said}"
        );
        assert!(!said.contains("D1") && !said.contains("D5"), "{said}");
        // One forward index is the start of the other; the reverse ones are equal.
        let said = refused("AACC\tGGTT\tD1\nAACCG\tGGTT\tD2\n");
        assert!(
            said.contains("rows 1 and 2 of the index sheet cannot be told apart"),
            "{said}"
        );
        // One reverse index is the end of the other.
        refused("AACC\tGGTT\tD1\nAACC\tAGGTT\tD2\n");
        // W stands for A or T: a read with AACA carries both forward indices.
        refused("AACA\tGGTT\tD1\nAACW\tGGTT\tD2\n");
        // The same forward index with another reverse index is another well,
        // and so is another base at one place.
        assert_eq!(
            sheet("AACC\tGGTT\tD1\nAACC\tGGTA\tD2\nAACG\tGGTT\tD3\nAACS\tCCCC\tD4\n")
                .unwrap()
                .len(),
            4
        );
        // The same donor may sit in two wells.
        assert_eq!(sheet("AACC\tGGTT\tD1\nCCAA\tTTGG\tD1\n").unwrap().len(), 2);
    }

    /// A blank or a tab alone is no name of a donor.
    #[test]
    fn a_donor_of_blanks_is_no_donor() {
        for blank in [" ", "  ", "\u{a0}"] {
            let said = refused(&format!("AACC\tGGTT\tD1\nCCAA\tTTGG\t{blank}\n"));
            assert!(
                said.contains("row 2 of the index sheet has indices but no donor"),
                "{blank:?}: {said}"
            );
        }
        // A row without indices needs none.
        assert_eq!(sheet("AACC\tGGTT\tD1\n\t\t \n").unwrap().len(), 2);
    }

    /// The first line names the columns, as in every table: a sheet that
    /// starts with an empty line is refused with what is wrong, whatever
    /// separates its columns. An empty line after it is a well without
    /// indices.
    #[test]
    fn a_sheet_that_starts_with_an_empty_line_is_refused_with_what_is_wrong() {
        for (start, separator, end) in [
            ("", "\t", "\n"),
            ("\n", "\t", "\n"),
            ("\n\n\n", "\t", "\n"),
            ("\r\n\r\n", "\t", "\r\n"),
            ("", ",", "\n"),
            ("\n", ",", "\n"),
            ("\r\n", ",", "\r\n"),
            ("\u{feff}", "\t", "\n"),
            ("\u{feff}\n\n", ",", "\n"),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("indices.tsv");
            let line = |cells: [&str; 3]| format!("{}{end}", cells.join(separator));
            let text = [
                start.to_string(),
                line(INDEX_COLUMNS),
                line(["AACC", "GGTT", "D1"]),
                end.to_string(),
                line(["CCAA", "TTGG", "D3"]),
            ]
            .concat();
            std::fs::write(&path, text).unwrap();
            let read = read_sheet(&path);
            if start.trim_start_matches('\u{feff}').is_empty() {
                let rows = read.unwrap_or_else(|error| panic!("{separator:?}: {error}"));
                assert_eq!(donors(&rows), ["D1", "", "D3"], "{start:?} {separator:?}");
                assert!(rows[0].is_used() && !rows[1].is_used() && rows[2].is_used());
            } else {
                let said = read.unwrap_err().to_string();
                assert!(
                    said.contains("indices.tsv: the first line is empty. The first line of a table names its columns"),
                    "{start:?} {separator:?}: {said}"
                );
            }
        }
    }

    fn rows_of(pairs: &[(&str, &str)]) -> Vec<SheetRow> {
        pairs
            .iter()
            .enumerate()
            .map(|(at, (forward, reverse))| SheetRow {
                forward_index: forward.to_string(),
                reverse_index: reverse.to_string(),
                donor: format!("D{}", at + 1),
            })
            .collect()
    }

    /// Row 2 is row 1 turned round: the reverse complement of GGATTCCA
    /// is TGGAATCC, that of AACGTCAG is CTGACGTT. A read of row 1 that
    /// lies the other way starts with TGGAATCC and ends with CTGACGTT.
    #[test]
    fn rows_that_are_each_other_turned_round_are_found() {
        let turned = rows_of(&[
            ("AACGTCAG", "GGATTCCA"),
            ("CCCCAAAA", "GGGGTTAA"),
            ("TGGAATCC", "CTGACGTT"),
        ]);
        assert_eq!(rows_turned_round(&turned), Some((0, 2)));
        let said = turned_round(Path::new("indices.tsv"), 0, 2).to_string();
        assert!(
            said.contains("indices.tsv")
                && said.contains(
                    "rows 1 and 3 of the index sheet cannot be told apart in a read that lies the other way"
                ),
            "{said}"
        );
        // Such a sheet is no fault as the reads stand: it is read.
        assert_eq!(
            sheet("AACGTCAG\tGGATTCCA\tD1\nTGGAATCC\tCTGACGTT\tD2\n")
                .unwrap()
                .len(),
            2
        );

        // One base of one index is another: the rows are told apart.
        assert_eq!(
            rows_turned_round(&rows_of(&[
                ("AACGTCAG", "GGATTCCA"),
                ("TGGAATCC", "CTGACGTA")
            ])),
            None
        );
        assert_eq!(
            rows_turned_round(&rows_of(&[
                ("AACGTCAG", "GGATTCCA"),
                ("TGGAATCG", "CTGACGTT")
            ])),
            None
        );
        // Indices of other lengths: a read that ends with CCGGAT carries
        // GGAT at its end, and ATCCGG at its start when it is turned.
        assert_eq!(
            rows_turned_round(&rows_of(&[("AACG", "GGAT"), ("ATCCGG", "CGTT")])),
            Some((0, 1))
        );
        // Letters for several bases: N fits the C of ATCC, W (A or T) does not.
        assert_eq!(
            rows_turned_round(&rows_of(&[("AACG", "GGAT"), ("ATCN", "CGTT")])),
            Some((0, 1))
        );
        assert_eq!(
            rows_turned_round(&rows_of(&[("AACG", "GGAT"), ("ATCW", "CGTT")])),
            None
        );
        // A row that is itself turned round gives its reads to one donor
        // whichever way they lie, and a row without indices takes none.
        assert_eq!(rows_turned_round(&rows_of(&[("AACG", "CGTT")])), None);
        assert_eq!(
            rows_turned_round(&rows_of(&[("AACG", "GGAT"), ("", ""), ("CCCC", "TTTT")])),
            None
        );
    }

    /// The rule against every read there is: two rows are each other
    /// turned round exactly when some read carries the indices of the
    /// one and, read from its other end, those of the other. Indices of
    /// one to three letters, reads of six bases (so that what stands at
    /// the start of a read says nothing of its end).
    #[test]
    fn rows_are_turned_round_exactly_when_a_read_says_so() {
        const LETTERS: &[u8] = b"ACGTACGTACGTRYSWKMBDHVN";
        let fits = |letter: u8, base: u8| {
            let base = match base {
                b'A' => 1,
                b'C' => 2,
                b'G' => 4,
                _ => 8,
            };
            bases_of(letter).unwrap() & base != 0
        };
        let carries = |read: &[u8], forward: &str, reverse: &str| {
            let (forward, reverse) = (forward.as_bytes(), reverse.as_bytes());
            forward.iter().zip(read).all(|(l, b)| fits(*l, *b))
                && reverse
                    .iter()
                    .rev()
                    .zip(read.iter().rev())
                    .all(|(l, b)| fits(*l, *b))
        };
        let reads: Vec<Vec<u8>> = (0..4usize.pow(6))
            .map(|number| {
                (0..6)
                    .map(|place| b"ACGT"[number >> (2 * place) & 3])
                    .collect()
            })
            .collect();
        let other_way = |read: &[u8]| -> Vec<u8> {
            read.iter()
                .rev()
                .map(|base| match base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect()
        };
        let mut state = 7u64;
        let mut next = |below: usize| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize % below
        };
        let index = |next: &mut dyn FnMut(usize) -> usize| -> String {
            let length = 1 + next(3);
            (0..length)
                .map(|_| LETTERS[next(LETTERS.len())] as char)
                .collect()
        };
        let (mut turned, mut apart) = (0, 0);
        for _ in 0..400 {
            let a = (index(&mut next), index(&mut next));
            let b = (index(&mut next), index(&mut next));
            let by_reads = reads
                .iter()
                .any(|read| carries(read, &a.0, &a.1) && carries(&other_way(read), &b.0, &b.1));
            let by_rule = rows_turned_round(&rows_of(&[(&a.0, &a.1), (&b.0, &b.1)])).is_some();
            assert_eq!(by_rule, by_reads, "{a:?} {b:?}");
            if by_reads {
                turned += 1;
            } else {
                apart += 1;
            }
        }
        // Both answers were put to the test.
        assert!(turned >= 20 && apart >= 20, "{turned} {apart}");
    }

    #[test]
    fn letters_stand_for_their_bases() {
        assert_eq!(bases_of(b'A'), Some(1));
        assert_eq!(bases_of(b'g'), Some(4));
        assert_eq!(bases_of(b'N'), Some(15));
        assert_eq!(bases_of(b'W'), Some(9));
        for other in *b"UX-. |5" {
            assert_eq!(bases_of(other), None);
        }
        assert_eq!(index_in_bases("acgtRYn"), Ok("ACGTRYN".to_string()));
        assert_eq!(index_in_bases("AC*"), Err('*'));
        assert_eq!(index_in_bases(""), Ok(String::new()));
    }
}
