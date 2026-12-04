//! The index sheet of a plate: one row per well, with the two indices
//! that tell the well apart and the donor in it.

use std::path::Path;

use super::tsv::{read_table, ReadOptions};
use crate::error::{Error, Result};

/// The columns of the sheet, in the order they have to stand in.
pub const INDEX_COLUMNS: [&str; 3] = ["forward_index", "reverse_index", "case"];

/// A row of the index sheet as it is written there: the row number is the
/// well, from 1. An index that is left empty is an empty text.
pub struct SheetRow {
    pub forward_index: String,
    pub reverse_index: String,
    pub case: String,
}

/// Read the index sheet: its rows in their order, the first being well 1.
pub fn read_sheet(path: &Path) -> Result<Vec<SheetRow>> {
    let options = ReadOptions::default().text_column("case");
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
    (0..sheet.nrows())
        .map(|row| {
            Ok(SheetRow {
                forward_index: text("forward_index", row)?,
                reverse_index: text("reverse_index", row)?,
                case: text("case", row)?,
            })
        })
        .collect()
}
