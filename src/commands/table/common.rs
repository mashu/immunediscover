//! What the table commands share.
//!
//! A table command passes cells on: it writes every cell as the text
//! that stands in the file it read. `1.50` stays `1.50`, and two cells
//! are the same when their text is the same. Numbers are read only where
//! a command asks for them, the order of `table sort` and the comparison
//! of `table filter` ([`number`]). A pattern is looked for in the text
//! of a cell, and an empty cell is the empty text ([`Pattern`]).

use std::path::{Path, PathBuf};

use fancy_regex::{Captures, Regex, RuntimeError};

use crate::error::{Error, Result};
use crate::frame::{Frame, Number};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_table, write_tsv_gz, ReadOptions};
use crate::logging::counted;

/// How many names a message lists before it counts the rest.
pub const LISTED: usize = 20;

/// Longest piece of a cell quoted in a message.
const QUOTED: usize = 60;

/// The number a cell stands for, where a command reads numbers
/// ([`Number`]): `7`, `07`, `+7`, `7.0` and `7e0` are all seven. Blanks
/// around the number do not count here: no cell is rewritten by reading
/// it, so nothing is lost. `None` for a cell that is no number.
pub fn number(cell: &str) -> Option<Number> {
    Number::read(cell.trim())
}

/// Split a comma-separated option value.
pub fn split_list(list: &str) -> Vec<String> {
    list.split(',').map(str::to_string).collect()
}

/// `names` in a message: all of them when they are few, else the first
/// and how many follow.
pub fn listed(names: &[String]) -> String {
    match names.get(..LISTED) {
        Some(first) if names.len() > LISTED => {
            format!("{} and {} more", first.join(", "), names.len() - LISTED)
        }
        _ => names.join(", "),
    }
}

/// Check that `path` is a table before it is read; `role` says what the
/// table is for. A table without rows is accepted.
pub fn check_table(path: &Path, role: &str) -> Result<()> {
    inputs::check(&[Input::table(path, role).may_be_empty()])
}

/// The file a table command writes for the result named `output`: `.gz`
/// is added to the name. It is refused before any work starts when it
/// cannot be written, or is one of the files that are read.
pub fn result_path(output: &Path, inputs: &[&Path]) -> Result<PathBuf> {
    let written = always_gz(output);
    check_result(&written, inputs)?;
    Ok(written)
}

/// Check that the file `written` can take a result: it is no folder, its
/// folder is there, and it is none of the files that are read. The file
/// that is written counts, not the name that was given: `t.tsv` names
/// the result `t.tsv.gz`, which may be the table that is read.
pub fn check_result(written: &Path, inputs: &[&Path]) -> Result<()> {
    let problem = |text: String| Error::Inputs {
        problems: vec![format!("{} (output): {text}", written.display())],
        misplaced: false,
    };
    if written.is_dir() {
        return Err(problem(
            "this is a folder; give the name of the file to write".to_string(),
        ));
    }
    let folder = match written.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    };
    if !folder.is_dir() {
        return Err(problem(format!(
            "the folder {} does not exist; create it first",
            folder.display()
        )));
    }
    if inputs.iter().any(|input| same_file(input, written)) {
        return Err(problem(
            "this is also an input file and would be overwritten; choose another name".to_string(),
        ));
    }
    // The run hears of the file it writes: its log is not written there.
    inputs::check_written(written)
}

/// Whether two names stand for one file.
pub fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => a == b,
    }
}

/// Check the table `path` and the result named `output` of a command,
/// before its first message.
pub fn check(path: &Path, output: &Path) -> Result<()> {
    check_table(path, "table")?;
    result_path(output, &[path]).map(|_| ())
}

/// Read a table with every cell as the text that stands in the file.
pub fn read_cells(path: &Path) -> Result<Frame> {
    read_table(path, &ReadOptions::tsv().all_text())
}

/// Load the table `path` of a command that writes its result to
/// `output`, and say how large it is. Both are checked first. Every cell
/// is the text that stands in the file.
pub fn load(path: &Path, output: &Path) -> Result<Frame> {
    check(path, output)?;
    info!("Loading input file: {}", path.display());
    let table = read_cells(path)?;
    info!(
        "Input file: {}, {}",
        counted(table.nrows(), "row", "rows"),
        counted(table.ncols(), "column", "columns")
    );
    Ok(table)
}

/// Fail early with the list of available columns.
pub fn require_columns(table: &Frame, columns: &[String]) -> Result<()> {
    columns
        .iter()
        .try_for_each(|c| table.index_of(c).map(|_| ()))
}

/// Write gzip-compressed, adding `.gz` to the name when missing.
pub fn save_gz(path: &Path, table: &Frame) -> Result<PathBuf> {
    let output = always_gz(path);
    write_tsv_gz(&output, table)?;
    Ok(output)
}

/// A pattern of the command line: a regular expression that is looked
/// for in the text of a cell or of a name.
///
/// A pattern is found in a text or it is not. The engine that looks for
/// it has a third way out: on some texts a pattern takes more steps than
/// the engine allows (a repeat inside a repeat, followed by a reference
/// back, is such a pattern), and it gives up. That is no answer, and it
/// is not taken for one: the command stops and names the pattern and
/// the text, so that no row is kept or dropped on a guess.
#[derive(Debug)]
pub struct Pattern {
    written: String,
    regex: Regex,
}

impl Pattern {
    /// The pattern that is written as `written`; refused when that is no
    /// regular expression.
    pub fn new(written: &str) -> Result<Self> {
        let regex = Regex::new(written).map_err(|e| Error::Regex {
            pattern: written.to_string(),
            message: e.to_string(),
        })?;
        Ok(Pattern {
            written: written.to_string(),
            regex,
        })
    }

    /// The pattern as it was given.
    pub fn as_str(&self) -> &str {
        &self.written
    }

    /// How many parts in brackets the pattern has.
    pub fn groups(&self) -> usize {
        self.regex.captures_len().saturating_sub(1)
    }

    /// Whether the pattern is found in `text`. `place` says where the
    /// text stands (`plate.tsv: line 7, column 'case'`), for the message
    /// when the engine gives up.
    pub fn found_in(&self, text: &str, place: &dyn Fn() -> String) -> Result<bool> {
        self.regex
            .is_match(text)
            .map_err(|e| self.undecided(text, place, &e))
    }

    /// Every place where the pattern is found in `text`, from left to
    /// right; no two of them overlap.
    pub fn matches<'t>(
        &self,
        text: &'t str,
        place: &dyn Fn() -> String,
    ) -> Result<Vec<Captures<'t>>> {
        self.regex
            .captures_iter(text)
            .collect::<std::result::Result<Vec<_>, _>>()
            .map_err(|e| self.undecided(text, place, &e))
    }

    /// `text` with every match of the pattern replaced by what
    /// `substitute` gives for it; what stands between the matches stays.
    pub fn replaced_in(
        &self,
        text: &str,
        place: &dyn Fn() -> String,
        mut substitute: impl FnMut(&Captures<'_>) -> String,
    ) -> Result<String> {
        let mut out = String::with_capacity(text.len());
        let mut done = 0;
        for found in self.matches(text, place)? {
            let Some(whole) = found.get(0) else { continue };
            out.push_str(text.get(done..whole.start()).unwrap_or_default());
            out.push_str(&substitute(&found));
            done = whole.end();
        }
        out.push_str(text.get(done..).unwrap_or_default());
        Ok(out)
    }

    /// `text` without what the pattern finds in it: every match is taken
    /// out.
    pub fn removed_from(&self, text: &str, place: &dyn Fn() -> String) -> Result<String> {
        self.replaced_in(text, place, |_| String::new())
    }

    /// The error for a text on which the engine gave up.
    fn undecided(
        &self,
        text: &str,
        place: &dyn Fn() -> String,
        error: &fancy_regex::Error,
    ) -> Error {
        let why = match error {
            fancy_regex::Error::RuntimeError(RuntimeError::BacktrackLimitExceeded) => {
                "looking for it took more steps than are allowed".to_string()
            }
            fancy_regex::Error::RuntimeError(RuntimeError::StackOverflow) => {
                "looking for it went deeper than is allowed".to_string()
            }
            other => other.to_string(),
        };
        let mut quoted: String = text.chars().take(QUOTED).collect();
        if text.chars().count() > QUOTED {
            quoted.push_str("...");
        }
        Error::invalid(format!(
            "{}: the pattern '{}' cannot be decided for the text \"{quoted}\": {why}. Whether the pattern is found there is not known, and nothing is done on a guess. Write the pattern so that it takes fewer steps: a repeat inside a repeat, as in (a+)+, is what costs them",
            place(),
            self.written
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nowhere() -> String {
        "t.tsv: line 2, column 'name'".to_string()
    }

    #[test]
    fn a_cell_is_read_as_a_number_whatever_stands_around_it() {
        for (cell, value) in [
            ("7", 7.0),
            (" 07 ", 7.0),
            ("+7", 7.0),
            ("7e0", 7.0),
            ("\t7.0", 7.0),
        ] {
            assert_eq!(number(cell).map(Number::as_f64), Some(value), "{cell:?}");
        }
        for cell in ["", " ", "seven", "7 8", "1e400"] {
            assert_eq!(number(cell), None, "{cell:?}");
        }
    }

    #[test]
    fn few_names_are_listed_and_many_are_counted() {
        let names =
            |count: usize| -> Vec<String> { (1..=count).map(|n| format!("n{n}")).collect() };
        assert_eq!(listed(&names(0)), "");
        assert_eq!(listed(&names(2)), "n1, n2");
        assert_eq!(listed(&names(LISTED)).matches(", ").count(), LISTED - 1);
        let many = listed(&names(LISTED + 3));
        assert!(many.starts_with("n1, n2, "), "{many}");
        assert!(many.ends_with(&format!("n{LISTED} and 3 more")), "{many}");
    }

    #[test]
    fn a_pattern_is_found_replaced_and_removed_at_every_place() {
        let underscore = Pattern::new("_").unwrap();
        assert!(underscore.found_in("Donor_1_a", &nowhere).unwrap());
        assert!(!underscore.found_in("Donor", &nowhere).unwrap());
        assert_eq!(
            underscore.removed_from("IG_HV_1", &nowhere).unwrap(),
            "IGHV1"
        );
        assert_eq!(underscore.removed_from("IGHV1", &nowhere).unwrap(), "IGHV1");
        let digits = Pattern::new(r"(\d)(\d)?").unwrap();
        assert_eq!(digits.groups(), 2);
        let spans: Vec<(usize, usize)> = digits
            .matches("a12b3", &nowhere)
            .unwrap()
            .iter()
            .filter_map(|found| found.get(0))
            .map(|whole| (whole.start(), whole.end()))
            .collect();
        assert_eq!(spans, [(1, 3), (4, 5)]);
        let turned = digits
            .replaced_in("a12b3", &nowhere, |found| {
                let part = |group| found.get(group).map_or("", |part| part.as_str());
                format!("<{}{}>", part(2), part(1))
            })
            .unwrap();
        assert_eq!(turned, "a<21>b<3>");
        // A pattern that is found in the empty text is found between all
        // letters, as in every program that replaces by pattern.
        let nothing = Pattern::new("x*").unwrap();
        assert_eq!(
            nothing
                .replaced_in("ab", &nowhere, |_| "-".to_string())
                .unwrap(),
            "-a-b-"
        );
        // Letters of several bytes are kept whole.
        let e = Pattern::new("é").unwrap();
        assert_eq!(e.removed_from("café é", &nowhere).unwrap(), "caf ");
    }

    #[test]
    fn what_is_no_pattern_is_refused_with_its_text() {
        let error = Pattern::new("(open").unwrap_err().to_string();
        assert!(
            error.starts_with("'(open' is not a valid pattern"),
            "{error}"
        );
    }

    /// The text matches the second branch of the pattern (`a+b`), but the
    /// engine has to give up on the first before it gets there. The
    /// answer is "found", and "not found" would be a guess: the pattern
    /// is said not to be decided, with the pattern, the text and where
    /// the text stands.
    #[test]
    fn a_pattern_the_engine_gives_up_on_is_an_error_and_no_answer() {
        let costly = Pattern::new(r"^(?:(a+)+\1!|a+b)$").unwrap();
        let text = format!("{}b", "a".repeat(40));
        // On a short text the same pattern is decided.
        assert!(costly.found_in("ab", &nowhere).unwrap());
        assert!(!costly.found_in("zz", &nowhere).unwrap());
        for said in [
            costly.found_in(&text, &nowhere).map(|_| ()),
            costly.matches(&text, &nowhere).map(|_| ()),
            costly.removed_from(&text, &nowhere).map(|_| ()),
        ] {
            let said = said.unwrap_err().to_string();
            assert!(
                said.starts_with("t.tsv: line 2, column 'name': the pattern '^(?:(a+)+\\1!|a+b)$' cannot be decided for the text \"aaaa"),
                "{said}"
            );
            assert!(said.contains("took more steps than are allowed"), "{said}");
        }
    }
}
