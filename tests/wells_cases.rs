//! The files that the page in the browser reads by itself, read here by
//! the program.
//!
//! Page and program must make the same of a file both read. The cases
//! in `tests/data/` are such files with what they must give, written by
//! hand: this file holds the readers of the program to them, and
//! `web/test/cases.test.mjs` the readers of the page.
//!
//! - `tests/data/wells/`: an index sheet and its wells
//!   (`<case>.wells.json`), or that it is refused.
//! - `tests/data/alleles/`: a FASTA file of known alleles and the
//!   alleles in it (`<case>.alleles.json`), or that it is refused.
//! - `tests/data/tables/`: a table as the program writes it, with its
//!   columns and the text of its cells (`<case>.table.json`), or that it
//!   is refused.
//! - `tests/data/cells/numbers.json`: cells of a table, and the number
//!   each is, or that it is none.
//!
//! A case that is refused says why with a word of its own (`"cause"`),
//! and the message of the program must name that cause: page and program
//! refuse a file for the same reason, each in its own words.
//!
//! Every case is tried, and a test lists all cases that fail, not only
//! the first.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use immunediscover::frame::{infer_column, Column, Value as Cell};
use immunediscover::io::index_sheet::read_sheet;
use immunediscover::io::tsv::{read_table, ReadOptions};
use immunediscover::seq::load_database;
use immunediscover::Error;
use serde_json::Value;

/// The causes for which the program refuses a table, and words of its
/// message that name each (`src/io/tsv/fault.rs`).
const TABLE_CAUSES: &[(&str, &str)] = &[
    ("empty-file", "the file is empty"),
    ("first-line-empty", "the first line is empty"),
    ("column-without-name", "is empty. Give every column a name"),
    ("column-name-twice", "the first line names two columns"),
    ("cells", "but the first line names"),
    ("empty-line", "is empty. In a table of"),
    (
        "carriage-return",
        "holds a carriage return that no line feed follows",
    ),
    ("not-utf8", "is not written in UTF-8"),
];

/// The causes for which the program refuses an index sheet beyond those
/// of every table: the cells of a comma-separated sheet
/// (`src/io/tsv/fault.rs`) and what a row of the sheet must hold
/// (`src/io/index_sheet.rs`).
const SHEET_CAUSES: &[(&str, &str)] = &[
    (
        "open-quote",
        "starts with a double quote and does not end with one",
    ),
    ("after-quote", "goes on after its closing double quote"),
    (
        "tab-in-comma-sheet",
        "although the cells of the file are separated by commas",
    ),
    (
        "sheet-columns",
        "the index sheet must have exactly the columns",
    ),
    ("not-a-base", "is no base"),
    ("half-a-pair", "index but no"),
    ("no-donor", "has indices but no donor"),
    (
        "renamed-column",
        "The column 'case' is called 'donor' since immunediscover 0.18.0",
    ),
    (
        "blank-beside",
        "which differ only in blanks before or after the name",
    ),
    ("same-pair", "have the same pair of indices"),
    (
        "not-told-apart",
        "cannot be told apart: a read that carries",
    ),
];

/// The causes for which the program refuses a FASTA file of known
/// alleles (`src/io/fasta.rs`, `src/seq/database.rs`).
const FASTA_CAUSES: &[(&str, &str)] = &[
    (
        "carriage-return",
        "a carriage return stands inside this line",
    ),
    ("not-fasta", "this is not a FASTA file"),
    ("blank-before-mark", "a blank stands before the '>'"),
    ("mark-inside", "a '>' stands inside a line of a sequence"),
    ("not-text", "this line is no text"),
    ("no-name", "this entry has no name"),
    ("no-gene", "names no gene"),
    ("no-sequence", "has no sequence"),
    ("not-a-base", "which is no base"),
    ("name-twice", "stands a second time"),
];

/// What failed in the cases of one test, collected so that every failing
/// case is reported at once.
#[derive(Default)]
struct Failures(Vec<String>);

impl Failures {
    fn add(&mut self, name: &str, checked: Result<(), String>) {
        if let Err(why) = checked {
            self.0.push(format!("{name}: {why}"));
        }
    }

    /// Fail the test if any case failed, with all of them.
    fn none(self, of: &str) {
        assert!(
            self.0.is_empty(),
            "{} of the {of} fail:\n- {}",
            self.0.len(),
            self.0.join("\n- ")
        );
    }
}

/// A case: the file, and what is expected of it.
struct Case {
    name: String,
    file: PathBuf,
    expected: Value,
}

/// The cases of a folder: for every `<case><ending>` the file of the
/// case (the other file of that name before the first dot) and what is
/// expected of it. A case that is not laid out so is a failure.
fn cases(folder: &str, ending: &str, failures: &mut Failures) -> Vec<Case> {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(folder);
    let mut names: Vec<String> = std::fs::read_dir(&folder)
        .unwrap_or_else(|e| panic!("{}: {e}", folder.display()))
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    let stem = |name: &str| name.split('.').next().unwrap_or("").to_string();
    let mut files: BTreeMap<String, Vec<&String>> = BTreeMap::new();
    for name in names.iter().filter(|name| !name.ends_with(ending)) {
        files.entry(stem(name)).or_default().push(name);
    }
    let mut found = Vec::new();
    for name in names.iter().filter(|name| name.ends_with(ending)) {
        let case = || -> Result<Case, String> {
            let of_case = files.get(&stem(name)).cloned().unwrap_or_default();
            let [file] = of_case.as_slice() else {
                return Err(format!("{} files for the case, not one", of_case.len()));
            };
            let text = std::fs::read_to_string(folder.join(name)).map_err(|e| e.to_string())?;
            let expected: Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
            if !expected["about"].is_string() {
                return Err("the case does not say what it is about".to_string());
            }
            Ok(Case {
                name: file.to_string(),
                file: folder.join(file),
                expected,
            })
        };
        match case() {
            Ok(case) => found.push(case),
            Err(why) => failures.add(name, Err(why)),
        }
    }
    found
}

/// What a reader made of the file of a case, held to what the case says
/// of a refusal: `Ok(Some(read))` for a file that is to be taken and
/// was, `Ok(None)` for one that is to be refused and was refused for the
/// cause the case names (one of `causes`).
fn taken_or_refused<T>(
    expected: &Value,
    causes: &[&[(&str, &str)]],
    read: Result<T, Error>,
) -> Result<Option<T>, String> {
    let about = &expected["about"];
    match (&expected["refused"], read) {
        (Value::Null, Ok(read)) => Ok(Some(read)),
        (Value::Null, Err(error)) => Err(format!("refused ({error}), and must be taken: {about}")),
        (Value::Bool(true), Ok(_)) => Err(format!("taken, and must be refused: {about}")),
        (Value::Bool(true), Err(error)) => {
            let cause = expected["cause"]
                .as_str()
                .ok_or("the case does not name the cause of its refusal")?;
            let words = causes
                .iter()
                .flat_map(|of| of.iter())
                .find(|(name, _)| *name == cause)
                .map(|(_, words)| *words)
                .ok_or_else(|| format!("the cause {cause:?} is none of this folder"))?;
            let said = error.to_string();
            if said.contains(words) {
                Ok(None)
            } else {
                Err(format!(
                    "refused, but not for the cause {cause:?} ({words:?}): {said}"
                ))
            }
        }
        (other, _) => Err(format!(
            "\"refused\" is {other}: a case says \"refused\": true, or nothing"
        )),
    }
}

/// The texts of a list in a case.
fn texts(of: &Value, key: &str) -> Result<Vec<String>, String> {
    of.as_array()
        .ok_or_else(|| format!("{key} is no list"))?
        .iter()
        .map(|cell| {
            cell.as_str()
                .map(str::to_string)
                .ok_or_else(|| format!("{key} holds {cell}, which is no text"))
        })
        .collect()
}

#[test]
fn an_index_sheet_gives_the_wells_of_the_shared_cases() {
    let mut failures = Failures::default();
    let cases = cases("wells", ".wells.json", &mut failures);
    assert!(cases.len() >= 30, "only {} cases were found", cases.len());
    for Case {
        name,
        file,
        expected,
    } in cases
    {
        let checked = || -> Result<(), String> {
            let Some(rows) =
                taken_or_refused(&expected, &[TABLE_CAUSES, SHEET_CAUSES], read_sheet(&file))?
            else {
                return Ok(());
            };
            let read: Vec<(u64, &str, &str, &str)> = rows
                .iter()
                .zip(1..)
                .map(|(row, well)| {
                    (
                        well,
                        row.forward_index.as_str(),
                        row.reverse_index.as_str(),
                        row.donor.as_str(),
                    )
                })
                .collect();
            let wells = expected["wells"]
                .as_array()
                .ok_or("the case names its wells, or says that it is refused")?;
            let wanted = wells
                .iter()
                .map(|well| {
                    let text = |key: &str| well[key].as_str().ok_or(format!("{key} is no text"));
                    Ok((
                        well["well"].as_u64().ok_or("well is no number")?,
                        text("forward_index")?,
                        text("reverse_index")?,
                        text("donor")?,
                    ))
                })
                .collect::<Result<Vec<_>, String>>()?;
            if read == wanted {
                Ok(())
            } else {
                Err(format!(
                    "{}\n  read:   {read:?}\n  wanted: {wanted:?}",
                    expected["about"]
                ))
            }
        };
        failures.add(&name, checked());
    }
    failures.none("index sheets");
}

#[test]
fn a_fasta_file_gives_the_known_alleles_of_the_shared_cases() {
    let mut failures = Failures::default();
    let cases = cases("alleles", ".alleles.json", &mut failures);
    assert!(cases.len() >= 21, "only {} cases were found", cases.len());
    for Case {
        name,
        file,
        expected,
    } in cases
    {
        let checked = || -> Result<(), String> {
            let Some(alleles) = taken_or_refused(&expected, &[FASTA_CAUSES], load_database(&file))?
            else {
                return Ok(());
            };
            let read: Vec<(&str, &str)> = alleles
                .iter()
                .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
                .collect();
            let wanted = expected["alleles"]
                .as_array()
                .ok_or("the case names its alleles, or says that it is refused")?
                .iter()
                .map(|allele| {
                    let text = |key: &str| allele[key].as_str().ok_or(format!("{key} is no text"));
                    Ok((text("name")?, text("sequence")?))
                })
                .collect::<Result<Vec<_>, String>>()?;
            if read == wanted {
                Ok(())
            } else {
                Err(format!(
                    "{}\n  read:   {read:?}\n  wanted: {wanted:?}",
                    expected["about"]
                ))
            }
        };
        failures.add(&name, checked());
    }
    failures.none("FASTA files");
}

#[test]
fn a_table_gives_the_cells_of_the_shared_cases() {
    let mut failures = Failures::default();
    let cases = cases("tables", ".table.json", &mut failures);
    assert!(cases.len() >= 8, "only {} cases were found", cases.len());
    for Case {
        name,
        file,
        expected,
    } in cases
    {
        let checked = || -> Result<(), String> {
            // Every cell as the text that stands in the file, as the page shows it.
            let read = read_table(&file, &ReadOptions::tsv().all_text());
            let Some(table) = taken_or_refused(&expected, &[TABLE_CAUSES], read)? else {
                return Ok(());
            };
            let columns = texts(&expected["columns"], "columns")?;
            let rows: Vec<Vec<String>> = (0..table.nrows())
                .map(|row| {
                    table
                        .columns()
                        .iter()
                        .map(|column| match column.get(row) {
                            Cell::Missing => String::new(),
                            cell => cell.text(),
                        })
                        .collect()
                })
                .collect();
            let wanted = expected["rows"]
                .as_array()
                .ok_or("rows is no list")?
                .iter()
                .map(|row| texts(row, "rows"))
                .collect::<Result<Vec<_>, String>>()?;
            if table.names() == columns && rows == wanted {
                Ok(())
            } else {
                Err(format!(
                    "{}\n  read:   {:?} {rows:?}\n  wanted: {columns:?} {wanted:?}",
                    expected["about"],
                    table.names()
                ))
            }
        };
        failures.add(&name, checked());
    }
    failures.none("tables");
}

#[test]
fn a_cell_is_the_number_of_the_shared_cases() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cells/numbers.json");
    let expected: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    assert!(expected["about"].is_string());
    let cells = expected["cells"].as_array().unwrap();
    assert!(cells.len() >= 46, "only {} cells were found", cells.len());
    let mut failures = Failures::default();
    for case in cells {
        let Some(cell) = case["cell"].as_str() else {
            failures.add(&case.to_string(), Err("the cell is no text".to_string()));
            continue;
        };
        // The number a column holds that has this one cell; an empty cell holds nothing.
        let column = infer_column(vec![(!cell.is_empty()).then(|| cell.to_string())], false);
        let read: Option<f64> = match column {
            Column::Int(values) => values[0].map(|whole| whole as f64),
            Column::Float(values) => values[0].filter(|number| number.is_finite()),
            _ => None,
        };
        let wanted = case["number"].as_f64();
        let checked = if read == wanted {
            Ok(())
        } else {
            Err(format!("read as {read:?}, and is {wanted:?}"))
        };
        failures.add(&format!("the cell {cell:?}"), checked);
    }
    failures.none("cells");
}
