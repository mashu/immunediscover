//! `table filter`: keep the rows in which a column holds a pattern, or a
//! number on one side of a threshold.

use std::path::PathBuf;
use std::str::FromStr;

use super::common::{load, number, save_gz, Pattern};
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::info;
use crate::logging::{counted, with_thousands};

/// How a number is compared with the threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Comparison {
    Less,
    LessEqual,
    GreaterEqual,
    Greater,
}

impl Comparison {
    /// The comparison as it is written on the command line.
    fn sign(self) -> &'static str {
        match self {
            Comparison::Less => "<",
            Comparison::LessEqual => "<=",
            Comparison::GreaterEqual => ">=",
            Comparison::Greater => ">",
        }
    }

    fn holds(self, value: f64, threshold: f64) -> bool {
        match self {
            Comparison::Less => value < threshold,
            Comparison::LessEqual => value <= threshold,
            Comparison::GreaterEqual => value >= threshold,
            Comparison::Greater => value > threshold,
        }
    }
}

impl FromStr for Comparison {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self> {
        match s {
            "<" => Ok(Comparison::Less),
            "<=" => Ok(Comparison::LessEqual),
            ">=" => Ok(Comparison::GreaterEqual),
            ">" => Ok(Comparison::Greater),
            other => Err(Error::invalid(format!(
                "'{other}' is not a comparison; use one of <, <=, >=, > and put it in quotes, for example --operator '>='"
            ))),
        }
    }
}

/// What `table filter` is asked for; an option is named in the field of
/// its name. Rows are kept by `pattern`, or by `operator` together with
/// `threshold`, and not by both.
#[derive(Debug, Clone)]
pub struct FilterParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// The column to look at.
    pub column: String,
    /// Keep the rows in which the column holds this pattern.
    pub pattern: Option<String>,
    /// Keep the rows in which the column is a number that stands in this
    /// relation to `threshold`.
    pub operator: Option<Comparison>,
    /// The number the column is compared with.
    pub threshold: Option<f64>,
}

/// Which rows to keep.
#[derive(Debug, Clone)]
pub enum RowCondition {
    /// The rows whose cell holds the pattern.
    Pattern(String),
    /// The rows whose cell is a number on this side of the threshold.
    Numeric(Comparison, f64),
}

impl RowCondition {
    /// The condition that the options of the command line give: a
    /// pattern, or a comparison with its threshold, and not both.
    pub fn from_options(
        pattern: Option<String>,
        operator: Option<Comparison>,
        threshold: Option<f64>,
    ) -> Result<Self> {
        match (pattern, operator, threshold) {
            (Some(_), Some(_), _) | (Some(_), _, Some(_)) => Err(Error::invalid(
                "--pattern chooses rows by their text, and --operator with --threshold by their number: give one of the two",
            )),
            (Some(pattern), None, None) => Ok(RowCondition::Pattern(pattern)),
            (None, Some(operator), Some(threshold)) => Ok(RowCondition::Numeric(operator, threshold)),
            _ => Err(Error::invalid(
                "Say which rows to keep: give --pattern for a column of text, or --operator together with --threshold for a column of numbers",
            )),
        }
    }
}

/// Which rows pass the comparison with a number. An empty cell never
/// passes; a cell that is no number stops the command, because the
/// column is then no column of numbers.
fn numeric_mask(
    table: &Frame,
    column: &str,
    comparison: Comparison,
    threshold: f64,
) -> Result<Vec<bool>> {
    table
        .strs(column)?
        .iter()
        .enumerate()
        .map(|(row, cell)| match cell.as_deref().map(str::trim) {
            None | Some("") => Ok(false),
            Some(text) => match number(text) {
                Some(x) => Ok(comparison.holds(x.as_f64(), threshold)),
                None => Err(Error::invalid(format!(
                    "the column '{column}' holds text ({} holds \"{text}\", which is no number), so it cannot be compared with a number; use --pattern to filter text",
                    table.place_of(row)
                ))),
            },
        })
        .collect()
}

/// Which rows hold the pattern in the column. A pattern sees the cell as
/// it stands in the file (`1.50`, not 1.5), and an empty cell as the
/// empty text: `^$` keeps the rows without a value, `.` those with one.
fn pattern_mask(table: &Frame, column: &str, pattern: &Pattern) -> Result<Vec<bool>> {
    table
        .strs(column)?
        .iter()
        .enumerate()
        .map(|(row, cell)| {
            pattern.found_in(cell.as_deref().unwrap_or(""), &|| {
                format!("{}, column '{column}'", table.place_of(row))
            })
        })
        .collect()
}

/// Filter rows of `input` on `column` and write the result.
pub fn run(params: &FilterParams) -> Result<Frame> {
    let condition =
        RowCondition::from_options(params.pattern.clone(), params.operator, params.threshold)?;
    let (output, column) = (&params.output, params.column.as_str());
    let table = load(&params.input, output)?;
    let mask: Vec<bool> = match &condition {
        RowCondition::Pattern(pattern) => {
            info!("Keeping the rows in which the column '{column}' holds the pattern {pattern}");
            pattern_mask(&table, column, &Pattern::new(pattern)?)?
        }
        RowCondition::Numeric(comparison, threshold) => {
            info!(
                "Keeping the rows in which the column '{column}' is {} {threshold}",
                comparison.sign()
            );
            numeric_mask(&table, column, *comparison, *threshold)?
        }
    };
    let filtered = table.filter(&mask);
    let saved = save_gz(output, &filtered)?;
    info!(
        "{} of {} kept, {} removed: {}",
        with_thousands(filtered.nrows()),
        counted(table.nrows(), "row", "rows"),
        with_thousands(table.nrows() - filtered.nrows()),
        saved.display()
    );
    Ok(filtered)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn table(cells: &[&str]) -> Frame {
        let mut table = Frame::new();
        let cells = cells
            .iter()
            .map(|cell| (!cell.is_empty()).then(|| cell.to_string()));
        table
            .push_column("v", Column::Str(cells.collect()))
            .unwrap();
        table.set_origin_with_lines("t.tsv", 2, Vec::new());
        table
    }

    #[test]
    fn a_comparison_is_written_as_it_is_read() {
        for sign in ["<", "<=", ">=", ">"] {
            assert_eq!(sign.parse::<Comparison>().unwrap().sign(), sign);
        }
        assert!("=".parse::<Comparison>().is_err());
    }

    /// 2 < 10 as numbers, whatever the text looks like; an empty cell is
    /// on neither side of a threshold.
    #[test]
    fn cells_are_compared_as_the_numbers_they_stand_for() {
        let cells = table(&["2", "10", "", " 07 ", "1e1", "-3.5"]);
        let above = numeric_mask(&cells, "v", Comparison::Greater, 5.0).unwrap();
        assert_eq!(above, [false, true, false, true, true, false]);
        let at_most = numeric_mask(&cells, "v", Comparison::LessEqual, 2.0).unwrap();
        assert_eq!(at_most, [true, false, false, false, false, true]);
    }

    #[test]
    fn a_cell_that_is_no_number_stops_the_comparison_with_its_line() {
        // The third row of the table stands in line 4 of the file.
        let error = numeric_mask(&table(&["1", "2", "high"]), "v", Comparison::Less, 5.0)
            .unwrap_err()
            .to_string();
        assert_eq!(
            error,
            "the column 'v' holds text (t.tsv: line 4 holds \"high\", which is no number), so it cannot be compared with a number; use --pattern to filter text"
        );
    }

    #[test]
    fn an_empty_cell_is_the_empty_text_for_a_pattern() {
        let cells = table(&["x", "", "1.50"]);
        let mask =
            |pattern: &str| pattern_mask(&cells, "v", &Pattern::new(pattern).unwrap()).unwrap();
        assert_eq!(mask("^$"), [false, true, false]);
        assert_eq!(mask("."), [true, false, true]);
        assert_eq!(mask(r"^1\.50$"), [false, false, true]);
    }

    /// The first cell matches the second branch of the pattern, but the
    /// engine gives up on it: the command stops and says where, and the
    /// row is not dropped as if the pattern were not found.
    #[test]
    fn a_pattern_that_cannot_be_decided_stops_the_command() {
        let long = format!("{}b", "a".repeat(40));
        let cells = table(&["ab", &long, "zz"]);
        let pattern = Pattern::new(r"^(?:(a+)+\1!|a+b)$").unwrap();
        let error = pattern_mask(&cells, "v", &pattern).unwrap_err().to_string();
        assert!(
            error.starts_with(
                "t.tsv: line 3, column 'v': the pattern '^(?:(a+)+\\1!|a+b)$' cannot be decided"
            ),
            "{error}"
        );
    }
}
