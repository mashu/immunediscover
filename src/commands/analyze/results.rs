//! The table of sequences per donor, as the `analyze` commands read it.
//!
//! `analyze genotype`, `analyze chimera` and `analyze haplotypes` read
//! the table that `search exact` and `discover alleles` write: one row
//! for every donor, well and sequence (or version of its flanks, or
//! name). This is the one place that reads it. Every cell a command
//! needs is checked here, before any work is done: a donor, an allele
//! and a gene are named, a number of reads is a whole number of nought
//! or more, and with an index sheet a well is the number of its row in
//! the sheet. A cell that is empty or holds anything else is refused
//! with the file, the line and the column.

use std::path::Path;

use crate::error::{Error, Result};
use crate::frame::{Frame, Value};
use crate::io::tsv::{read_table, ReadOptions};

/// The columns a command reads.
#[derive(Debug, Clone, Copy)]
pub struct Needs<'a> {
    /// The column that names the donor.
    pub donor: &'a str,
    /// The column that names the allele.
    pub allele: &'a str,
    /// The column of the gene, where the command takes the gene from a
    /// column.
    pub gene: Option<&'a str>,
    /// Whether every row has to have a sequence.
    pub sequence: bool,
    /// Whether the command reads the reads of a sequence, `count`.
    pub count: bool,
    /// Whether the wells are the numbers of the rows of an index sheet,
    /// and not only names that tell the wells apart.
    pub numbered_wells: bool,
}

impl<'a> Needs<'a> {
    /// The donor and the allele of every row, and nothing else.
    pub fn names(donor: &'a str, allele: &'a str) -> Self {
        Needs {
            donor,
            allele,
            gene: None,
            sequence: false,
            count: false,
            numbered_wells: false,
        }
    }

    /// The columns of text that every row has to fill. The numbers are
    /// checked by [`whole_numbers`], which says what a row needs there.
    fn filled(&self) -> Vec<&'a str> {
        let mut filled = vec![self.donor, self.allele];
        filled.extend(self.gene);
        if self.sequence {
            filled.push(SEQUENCE);
        }
        filled
    }

    /// How the table is read: names and bases as they are written. Donors
    /// 1.1 and 1.10 are two, and so are 1e2 and 100; read as numbers they
    /// are one.
    fn as_text(&self) -> ReadOptions {
        let names = [self.donor, self.allele, SEQUENCE];
        // A well that is a number is checked as one.
        let well = (!self.numbered_wells).then_some(WELL);
        names
            .into_iter()
            .chain(self.gene)
            .chain(well)
            .fold(ReadOptions::tsv(), |options, name| {
                options.text_column(name)
            })
    }
}

/// The reads of a sequence in a well.
pub const COUNT: &str = "count";
/// The well of a row: a name that tells the wells of a donor apart.
pub const WELL: &str = "well";
/// The bases of the sequence of a row.
pub const SEQUENCE: &str = "sequence";

/// One row of the table, as far as the command reads it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Row {
    pub donor: String,
    pub allele: String,
    /// Empty where the command does not read a gene.
    pub gene: String,
    /// Empty in a table without wells: every donor is then one well.
    pub well: String,
    /// The bases in capitals; empty in a table without sequences.
    pub sequence: String,
    /// The reads of the sequence in the well; 0 where the command does
    /// not read them.
    pub count: i64,
}

/// Read the table at `path` with the cells the command needs, checked.
/// The table is handed back too, for a command that adds columns to it.
pub fn read(path: &Path, needs: &Needs<'_>) -> Result<(Frame, Vec<Row>)> {
    let table = read_table(path, &needs.as_text())?;
    let rows = rows(&table, path, needs).map_err(where_it_comes_from)?;
    Ok((table, rows))
}

/// A column that is missing is said with the commands that write the
/// table, so that a table of another kind is told apart from one that
/// lost a column.
fn where_it_comes_from(error: Error) -> Error {
    match error {
        Error::MissingColumn { .. } => Error::invalid(format!(
            "{error}. This command reads the table that `{0} search exact` or `{0} discover alleles` writes",
            crate::logging::program::name()
        )),
        other => other,
    }
}

/// The rows of a table that was read from `file`, with the cells the
/// command needs, checked.
pub fn rows(table: &Frame, file: &Path, needs: &Needs<'_>) -> Result<Vec<Row>> {
    table.require_cells(&needs.filled())?;
    let donors = texts(table, needs.donor)?;
    let alleles = texts(table, needs.allele)?;
    let genes = match needs.gene {
        Some(gene) => texts(table, gene)?,
        None => vec![String::new(); table.nrows()],
    };
    let wells = if needs.numbered_wells {
        whole_numbers(table, file, WELL)?
            .iter()
            .map(i64::to_string)
            .collect()
    } else if table.has_column(WELL) {
        texts(table, WELL)?
    } else {
        vec![String::new(); table.nrows()]
    };
    let sequences = if table.has_column(SEQUENCE) {
        texts(table, SEQUENCE)?
            .into_iter()
            .map(|sequence| sequence.to_ascii_uppercase())
            .collect()
    } else {
        vec![String::new(); table.nrows()]
    };
    let counts = if needs.count {
        whole_numbers(table, file, COUNT)?
    } else {
        vec![0; table.nrows()]
    };
    Ok(donors
        .into_iter()
        .zip(alleles)
        .zip(genes)
        .zip(wells)
        .zip(sequences)
        .zip(counts)
        .map(|(((((donor, allele), gene), well), sequence), count)| Row {
            donor,
            allele,
            gene,
            well,
            sequence,
            count,
        })
        .collect())
}

/// The cells of a column as text, whatever they hold; a missing one is
/// empty.
pub fn texts(table: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(table
        .column(column)?
        .iter()
        .map(|value| {
            if value.is_missing() {
                String::new()
            } else {
                value.text().trim().to_string()
            }
        })
        .collect())
}

/// The cells of a column of numbers of reads (or of wells), each a whole
/// number of nought or more (`500` or `500.0`). A cell that is empty, or
/// holds text, a fraction or a number below nought, is refused with the
/// file, the line and the column.
pub fn whole_numbers(table: &Frame, file: &Path, column: &str) -> Result<Vec<i64>> {
    /// The largest whole number a cell with a fraction holds exactly.
    const EXACT: f64 = 9_007_199_254_740_992.0;
    table
        .column(column)?
        .iter()
        .enumerate()
        .map(|(row, cell)| {
            let number = match cell {
                Value::Int(number) => Some(number),
                Value::Float(number) if number.fract() == 0.0 && number.abs() <= EXACT => {
                    Some(number as i64)
                }
                Value::Str(text) => text.trim().parse::<i64>().ok(),
                _ => None,
            };
            number
                .filter(|&number| number >= 0)
                .ok_or_else(|| refused(file, row, column, cell.text().trim()))
        })
        .collect()
}

/// The error for a cell of `column` in `row` that is no whole number.
fn refused(file: &Path, row: usize, column: &str, cell: &str) -> Error {
    let line = row + 2;
    let what = if column == WELL {
        "the number of the row of its well in the index sheet"
    } else {
        "its number of reads"
    };
    if cell.is_empty() {
        Error::parse(file, format!(
            "line {line} has nothing in the column {column}. Every row needs {what}, a whole number: fill in the cell, or remove the line"
        ))
    } else {
        Error::parse(file, format!(
            "line {line} has '{cell}' in the column {column}, which is not a whole number of nought or more. Every row needs {what}: correct the cell, or remove the line"
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn table(counts: &[&str], wells: &[&str]) -> Frame {
        let table = Frame::from_columns([
            ("donor", Column::from_strings(counts.iter().map(|_| "D1"))),
            (
                "allele_name",
                Column::from_strings(counts.iter().map(|_| "G*01")),
            ),
            (
                "sequence",
                Column::from_strings(counts.iter().map(|_| "acgt")),
            ),
            ("count", Column::from_strings(counts.iter().copied())),
            ("well", Column::from_strings(wells.iter().copied())),
        ])
        .expect("the columns have one length");
        table
    }

    fn rows_of(table: &Frame, needs: &Needs<'_>) -> Result<Vec<Row>> {
        rows(table, Path::new("found.tsv"), needs)
    }

    fn needs(numbered_wells: bool) -> Needs<'static> {
        Needs {
            count: true,
            numbered_wells,
            ..Needs::names("donor", "allele_name")
        }
    }

    #[test]
    fn a_count_is_a_whole_number_of_nought_or_more() {
        let rows = rows_of(
            &table(&["500", "0", " 7 "], &["A1", "A1", "B2"]),
            &needs(false),
        )
        .expect("every count is a whole number");
        assert_eq!(
            rows.iter().map(|row| row.count).collect::<Vec<_>>(),
            [500, 0, 7]
        );
        // The sequence in capitals, the well as it is written.
        assert_eq!(rows[0].sequence, "ACGT");
        assert_eq!(rows[2].well, "B2");
        for cell in ["many", "20.9", "-1", "5 reads"] {
            let error = rows_of(&table(&["5", cell], &["A1", "A1"]), &needs(false))
                .expect_err("the cell is no whole number")
                .to_string();
            assert!(
                error.contains(&format!(
                    "found.tsv: line 3 has '{cell}' in the column count"
                )),
                "{error}"
            );
        }
        let error = rows_of(&table(&["", "5"], &["A1", "A1"]), &needs(false))
            .expect_err("the cell is empty")
            .to_string();
        assert!(
            error.contains("line 2 has nothing in the column count"),
            "{error}"
        );
    }

    #[test]
    fn a_count_written_with_a_fraction_of_nought_is_a_whole_number() {
        let mut table = table(&["5", "6"], &["A1", "A1"]);
        table
            .set_column("count", Column::from_floats([500.0, 0.0]))
            .expect("the column is there");
        let rows = rows_of(&table, &needs(false)).expect("500.0 is a whole number");
        assert_eq!(rows[0].count, 500);
        table
            .set_column("count", Column::from_floats([500.0, 20.9]))
            .expect("the column is there");
        let error = rows_of(&table, &needs(false)).expect_err("20.9 is not");
        assert!(error.to_string().contains("line 3 has '20.9'"), "{error}");
    }

    #[test]
    fn with_an_index_sheet_a_well_is_a_number() {
        let rows = rows_of(&table(&["5", "6"], &["1", "12"]), &needs(true))
            .expect("the wells are numbers");
        assert_eq!(rows[1].well, "12");
        let error = rows_of(&table(&["5", "6"], &["1", "A2"]), &needs(true))
            .expect_err("a well is no number")
            .to_string();
        assert!(
            error.contains("line 3 has 'A2' in the column well"),
            "{error}"
        );
        // Without a sheet, a well is only a name.
        assert!(rows_of(&table(&["5", "6"], &["1", "A2"]), &needs(false)).is_ok());
    }

    #[test]
    fn a_command_that_reads_no_counts_does_not_look_at_them() {
        let rows = rows_of(
            &table(&["many", ""], &["A1", "A1"]),
            &Needs::names("donor", "allele_name"),
        )
        .expect("the counts are not read");
        assert_eq!(rows[0].count, 0);
    }

    #[test]
    fn a_table_without_a_column_it_needs_says_where_such_a_table_comes_from() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("other.tsv");
        std::fs::write(&path, "donor\tallele_name\nD1\tG*01\n").unwrap();
        let needs = Needs {
            count: true,
            ..Needs::names("donor", "allele_name")
        };
        let error = read(&path, &needs)
            .expect_err("there is no count")
            .to_string();
        assert!(error.contains("there is no column 'count'"), "{error}");
        assert!(
            error.contains("This command reads the table that `"),
            "{error}"
        );
        assert!(error.contains(" search exact` or `"), "{error}");
    }
}
