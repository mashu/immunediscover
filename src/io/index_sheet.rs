//! The index sheet of a plate: one row per well, with the two indices
//! that tell the well apart and the donor in it.
//!
//! A well is the place of its row in the sheet, so nothing here passes
//! over a line: a blank line is a well that is not used, like a row whose
//! indices are left empty. An index is a sequence of bases and nothing
//! else. The sheet is refused when it cannot say where a read belongs.

use std::path::Path;

use super::tsv::{read_table, ReadOptions};
use crate::error::{Error, Result};

/// The columns of the sheet, in the order they have to stand in.
pub const INDEX_COLUMNS: [&str; 3] = ["forward_index", "reverse_index", "case"];

/// A row of the index sheet: the row number is the well, from 1. The
/// indices are in upper case; both are empty for a well that is not used.
pub struct SheetRow {
    pub forward_index: String,
    pub reverse_index: String,
    pub case: String,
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

/// Whether a read can carry both indices at one end: `a` and `b` are laid
/// on each other from the start of the read (`from_start`) or from its
/// end, and at every place they share a base that both allow.
fn can_stand_together(a: &str, b: &str, from_start: bool) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let shared = a.len().min(b.len());
    let (a, b) = if from_start {
        (&a[..shared], &b[..shared])
    } else {
        (&a[a.len() - shared..], &b[b.len() - shared..])
    };
    a.iter()
        .zip(b)
        .all(|(x, y)| bases_of(*x).unwrap_or(0) & bases_of(*y).unwrap_or(0) != 0)
}

/// The first two rows that one read could be given to, if there are any.
fn rows_not_told_apart(rows: &[SheetRow]) -> Option<(usize, usize)> {
    let used: Vec<usize> = (0..rows.len()).filter(|i| rows[*i].is_used()).collect();
    for (at, &first) in used.iter().enumerate() {
        for &second in &used[at + 1..] {
            let (a, b) = (&rows[first], &rows[second]);
            if can_stand_together(&a.forward_index, &b.forward_index, true)
                && can_stand_together(&a.reverse_index, &b.reverse_index, false)
            {
                return Some((first, second));
            }
        }
    }
    None
}

/// Read the index sheet: its rows in their order, the first being well 1.
/// A blank line is a row without indices; blank lines after the last row
/// are no rows. The sheet is refused when an index holds something that
/// is no base, when a row has one index but not the other or indices but
/// no donor, and when two rows cannot be told apart.
pub fn read_sheet(path: &Path) -> Result<Vec<SheetRow>> {
    // Nothing in the sheet is a number, whatever it looks like.
    let options = INDEX_COLUMNS
        .iter()
        .fold(ReadOptions::default(), |options, column| {
            options.text_column(column)
        })
        .blank_lines_as_rows();
    let sheet = read_table(path, &options)?;
    if sheet.names() != INDEX_COLUMNS {
        return Err(Error::parse(
            path,
            format!(
                "the index sheet must have exactly the columns {}, in this order; it has: {}",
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
            value.julia_string()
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
            case: text("case", row)?,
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
        if found.is_used() && found.case.is_empty() {
            return Err(fault(
                row,
                "has indices but no donor: write the name of the donor into the column case, or leave the indices empty for a well that is not used".to_string(),
            ));
        }
        rows.push(found);
    }
    // Blank lines at the end of the file are no wells.
    while rows.last().is_some_and(|row| {
        row.forward_index.is_empty() && row.reverse_index.is_empty() && row.case.is_empty()
    }) {
        rows.pop();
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

    const HEADER: &str = "forward_index\treverse_index\tcase\n";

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

    fn cases(rows: &[SheetRow]) -> Vec<&str> {
        rows.iter().map(|row| row.case.as_str()).collect()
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
            assert_eq!(rows[2].case, "D3");
        }
        // A sheet that ends without a line break, and one of blank lines only.
        assert_eq!(cases(&sheet("AACC\tGGTT\tD1").unwrap()), ["D1"]);
        assert!(sheet("\n\n").unwrap().is_empty());
    }

    /// Nothing in the sheet is a number or a truth value: the cells are
    /// taken as they are written, indices in upper case.
    #[test]
    fn cells_are_text_and_indices_are_read_in_upper_case() {
        let rows = sheet("aacc\tGgTt\t007\nACGW\tNNTT\ttrue\n").unwrap();
        assert_eq!(rows[0].forward_index, "AACC");
        assert_eq!(rows[0].reverse_index, "GGTT");
        assert_eq!(cases(&rows), ["007", "true"]);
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
