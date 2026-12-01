//! The demultiplexed read table shared by all search and discovery commands.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::frame::{infer_column, Column, Frame};
use crate::info;
use crate::io::inputs::Input;
use crate::io::tsv::{for_each_piece, read_table, ReadOptions};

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

/// The reads of a plate for the commands that go through them once: who
/// every read belongs to is held, its bases are not. They are read from
/// the file a portion at a time ([`Reads::for_each_portion`]), so that a
/// plate need not fit into memory.
#[derive(Debug, Clone)]
pub struct Reads {
    path: PathBuf,
    limit: Option<usize>,
    /// Well of every read, as text (`string(well)`).
    pub well: Vec<Arc<str>>,
    /// Donor of every read; always text, never a number.
    pub case: Vec<Arc<str>>,
    /// The expected errors of every read (column `expected_errors`), if
    /// the table has them.
    pub expected_errors: Option<Vec<Option<f64>>>,
}

impl Reads {
    /// Read who the reads of the table at `path` belong to; with `limit`,
    /// of the first reads only.
    pub fn open(path: &Path, limit: Option<usize>) -> Result<Self> {
        let options = ReadOptions::tsv().limit(limit);
        let origin = path.display().to_string();
        // Where the columns stand: well, case and sequence, and the
        // expected errors if the table has them.
        let mut columns: Option<([usize; 3], Option<usize>)> = None;
        let mut wells: Vec<Option<String>> = Vec::new();
        let mut errors: Vec<Option<String>> = Vec::new();
        let mut case: Vec<Arc<str>> = Vec::new();
        let mut known: HashMap<String, Arc<str>> = HashMap::new();
        let mut rows = 0usize;
        let check = |names: &[String]| -> Result<([usize; 3], Option<usize>)> {
            // A missing column is reported with the file the table came from.
            let mut header =
                Frame::from_columns(names.iter().map(|n| (n.as_str(), Column::Str(Vec::new()))))?;
            header.set_origin(&origin);
            for column in REQUIRED_COLUMNS {
                header.index_of(column)?;
            }
            Ok((
                [
                    header.index_of("well")?,
                    header.index_of("case")?,
                    header.index_of("genomic_sequence")?,
                ],
                names.iter().position(|n| n == "expected_errors"),
            ))
        };
        for_each_piece(path, &options, |names, mut cells| {
            let ([well_at, case_at, sequence_at], errors_at) = match columns {
                Some(at) => at,
                None => *columns.insert(check(names)?),
            };
            if let Some(row) = cells[sequence_at].iter().position(Option::is_none) {
                return Err(Error::invalid(format!(
                    "{origin}: line {} has no sequence in the column genomic_sequence",
                    rows + row + 2
                )));
            }
            rows += cells[sequence_at].len();
            wells.append(&mut cells[well_at]);
            if let Some(at) = errors_at {
                errors.append(&mut cells[at]);
            }
            for value in Column::Str(std::mem::take(&mut cells[case_at])).iter() {
                let text = value.julia_string();
                let shared = match known.get(&text) {
                    Some(shared) => shared.clone(),
                    None => {
                        let shared: Arc<str> = Arc::from(text.as_str());
                        known.insert(text, shared.clone());
                        shared
                    }
                };
                case.push(shared);
            }
            Ok(())
        })?;
        let errors_at = match columns {
            Some((_, errors_at)) => errors_at,
            // No rows: the header alone says whether the columns are there.
            None => check(&crate::io::tsv::column_names(path)?)?.1,
        };
        // The types of the two columns are those the whole table gives.
        let mut known: HashMap<String, Arc<str>> = HashMap::new();
        let well = infer_column(wells, false)
            .iter()
            .map(|value| {
                let text = value.julia_string();
                match known.get(&text) {
                    Some(shared) => shared.clone(),
                    None => {
                        let shared: Arc<str> = Arc::from(text.as_str());
                        known.insert(text, shared.clone());
                        shared
                    }
                }
            })
            .collect();
        let expected_errors = errors_at.map(|_| {
            infer_column(errors, false)
                .iter()
                .map(|value| value.as_f64())
                .collect()
        });
        info!("Reading {}.", path.display());
        Ok(Reads {
            path: path.to_path_buf(),
            limit,
            well,
            case,
            expected_errors,
        })
    }

    pub fn len(&self) -> usize {
        self.case.len()
    }

    pub fn is_empty(&self) -> bool {
        self.case.is_empty()
    }

    /// Go through the bases of the reads in the order of the table, a
    /// portion at a time: `each` is given the number of the first read of
    /// the portion (from 0) and the sequences.
    pub fn for_each_portion(
        &self,
        mut each: impl FnMut(usize, &[String]) -> Result<()>,
    ) -> Result<()> {
        let options = ReadOptions::tsv().limit(self.limit);
        let mut at: Option<usize> = None;
        let mut first = 0usize;
        for_each_piece(&self.path, &options, |names, mut cells| {
            let at = *at.get_or_insert_with(|| {
                names
                    .iter()
                    .position(|n| n == "genomic_sequence")
                    .expect("the column was there when the table was opened")
            });
            let sequences: Vec<String> = std::mem::take(&mut cells[at])
                .into_iter()
                .flatten()
                .collect();
            drop(cells);
            each(first, &sequences)?;
            first += sequences.len();
            Ok(())
        })
    }
}
