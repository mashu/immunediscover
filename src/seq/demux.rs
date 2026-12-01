//! The demultiplexed read table shared by all search and discovery commands.

use std::path::Path;

use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::inputs::Input;
use crate::io::tsv::{read_table, ReadOptions};

/// Columns every demultiplexed table must provide.
pub const REQUIRED_COLUMNS: [&str; 4] = ["well", "case", "name", "genomic_sequence"];

/// Reads with their plate well and donor (case) assignment.
#[derive(Debug, Clone)]
pub struct DemuxTable {
    /// Well identifiers rendered as text (`string(well)`).
    pub well: Vec<String>,
    /// Donor identifiers; always read as text, never as numbers.
    pub case: Vec<String>,
    pub name: Vec<String>,
    pub sequence: Vec<String>,
    /// The expected errors of every read (column `expected_errors`), if
    /// the table has them.
    pub expected_errors: Option<Vec<Option<f64>>>,
}

impl DemuxTable {
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    /// Validate and wrap an already loaded table.
    pub fn from_frame(frame: Frame) -> Result<Self> {
        // A missing column is reported with the file the table came from.
        for column in REQUIRED_COLUMNS {
            frame.index_of(column)?;
        }
        let text = |name: &str| -> Result<Vec<String>> {
            Ok(frame
                .column(name)?
                .iter()
                .map(|v| v.julia_string())
                .collect())
        };
        if let Column::Str(cells) = frame.column("genomic_sequence")? {
            if let Some(row) = cells.iter().position(Option::is_none) {
                return Err(Error::invalid(format!(
                    "{}: line {} has no sequence in the column genomic_sequence",
                    frame.origin().unwrap_or("the reads table"),
                    row + 2
                )));
            }
        }
        let expected_errors = frame
            .column("expected_errors")
            .ok()
            .map(|column| column.iter().map(|value| value.as_f64()).collect());
        let (well, case, name) = (text("well")?, text("case")?, text("name")?);
        // The sequences are taken out of the table, not copied: they are
        // most of it.
        let mut sequence = None;
        for (column_name, column) in frame.into_columns() {
            if column_name == "genomic_sequence" {
                sequence = Some(match column {
                    Column::Str(cells) => cells.into_iter().flatten().collect::<Vec<String>>(),
                    other => {
                        return Err(Error::ColumnType {
                            column: "genomic_sequence".to_string(),
                            expected: "String",
                            found: other.type_name(),
                        })
                    }
                });
            }
        }
        Ok(DemuxTable {
            well,
            case,
            name,
            sequence: sequence.expect("the column was checked to be there"),
            expected_errors,
        })
    }

    /// First `n` reads.
    pub fn head(&self, n: usize) -> Result<Self> {
        let n = n.min(self.len());
        Ok(DemuxTable {
            well: self.well[..n].to_vec(),
            case: self.case[..n].to_vec(),
            name: self.name[..n].to_vec(),
            sequence: self.sequence[..n].to_vec(),
            expected_errors: self
                .expected_errors
                .as_ref()
                .map(|errors| errors[..n].to_vec()),
        })
    }
}

/// The demultiplexed reads as an input to check before work starts.
pub fn reads_input(path: &Path) -> Input<'_> {
    Input::table(path, "reads of the plate")
        .columns(&REQUIRED_COLUMNS)
        .written_by("preprocess demultiplex")
}

/// Load a demultiplexed TSV (`well`, `case`, `name`, `genomic_sequence`).
pub fn load_demultiplex(path: &Path, limit: Option<usize>) -> Result<DemuxTable> {
    let options = ReadOptions::tsv().text_column("case").limit(limit);
    let table = DemuxTable::from_frame(read_table(path, &options)?)?;
    info!("Reading {}.", path.display());
    Ok(table)
}
