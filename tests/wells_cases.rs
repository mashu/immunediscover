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
//!   columns and the text of its cells (`<case>.table.json`).
//! - `tests/data/cells/numbers.json`: cells of a table, and the number
//!   each is, or that it is none.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use immunediscover::frame::{infer_column, Column, Value as Cell};
use immunediscover::io::index_sheet::read_sheet;
use immunediscover::io::tsv::{read_table, ReadOptions};
use immunediscover::seq::load_database;
use serde_json::Value;

/// The cases of a folder: for every `<case><ending>` the file of the
/// case (the other file of that name before the first dot) and what is
/// expected of it.
fn cases(folder: &str, ending: &str) -> Vec<(PathBuf, Value)> {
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
    names
        .iter()
        .filter(|name| name.ends_with(ending))
        .map(|name| {
            let of_case = files.get(&stem(name)).cloned().unwrap_or_default();
            assert_eq!(of_case.len(), 1, "{name}: one file for the case");
            let expected = std::fs::read_to_string(folder.join(name)).unwrap();
            let expected: Value =
                serde_json::from_str(&expected).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert!(
                expected["about"].is_string(),
                "{name} says what it is about"
            );
            (folder.join(of_case[0]), expected)
        })
        .collect()
}

#[test]
fn an_index_sheet_gives_the_wells_of_the_shared_cases() {
    let cases = cases("wells", ".wells.json");
    assert!(cases.len() >= 30, "only {} cases were found", cases.len());
    for (sheet, expected) in cases {
        let name = sheet.file_name().unwrap().to_string_lossy().to_string();
        let read = read_sheet(&sheet);
        if expected["refused"] == Value::Bool(true) {
            assert!(
                read.is_err(),
                "{name} is taken, and must be refused: {}",
                expected["about"]
            );
            continue;
        }
        let rows = read.unwrap_or_else(|e| panic!("{name} is refused: {e}"));
        let wells = expected["wells"].as_array().unwrap_or_else(|| {
            panic!("{name}: the case names its wells, or says that it is refused")
        });
        let read: Vec<(usize, &str, &str, &str)> = rows
            .iter()
            .enumerate()
            .map(|(at, row)| {
                (
                    at + 1,
                    row.forward_index.as_str(),
                    row.reverse_index.as_str(),
                    row.case.as_str(),
                )
            })
            .collect();
        let wanted: Vec<(usize, &str, &str, &str)> = wells
            .iter()
            .map(|well| {
                let text = |key: &str| {
                    well[key]
                        .as_str()
                        .unwrap_or_else(|| panic!("{name}: {key}"))
                };
                (
                    well["well"]
                        .as_u64()
                        .unwrap_or_else(|| panic!("{name}: well")) as usize,
                    text("forward_index"),
                    text("reverse_index"),
                    text("case"),
                )
            })
            .collect();
        assert_eq!(read, wanted, "{name}: {}", expected["about"]);
    }
}

#[test]
fn a_fasta_file_gives_the_known_alleles_of_the_shared_cases() {
    let cases = cases("alleles", ".alleles.json");
    assert!(cases.len() >= 21, "only {} cases were found", cases.len());
    for (file, expected) in cases {
        let name = file.file_name().unwrap().to_string_lossy().to_string();
        let read = load_database(&file);
        if expected["refused"] == Value::Bool(true) {
            assert!(
                read.is_err(),
                "{name} is taken, and must be refused: {}",
                expected["about"]
            );
            continue;
        }
        let alleles = read.unwrap_or_else(|e| panic!("{name} is refused: {e}"));
        let read: Vec<(&str, &str)> = alleles
            .iter()
            .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
            .collect();
        let wanted: Vec<(&str, &str)> = expected["alleles"]
            .as_array()
            .unwrap_or_else(|| {
                panic!("{name}: the case names its alleles, or says that it is refused")
            })
            .iter()
            .map(|allele| {
                let text = |key: &str| {
                    allele[key]
                        .as_str()
                        .unwrap_or_else(|| panic!("{name}: {key}"))
                };
                (text("name"), text("sequence"))
            })
            .collect();
        assert_eq!(read, wanted, "{name}: {}", expected["about"]);
    }
}

#[test]
fn a_table_gives_the_cells_of_the_shared_cases() {
    let cases = cases("tables", ".table.json");
    assert!(cases.len() >= 8, "only {} cases were found", cases.len());
    for (file, expected) in cases {
        let name = file.file_name().unwrap().to_string_lossy().to_string();
        // Every cell as the text that stands in the file, as the page shows it.
        let table = read_table(&file, &ReadOptions::tsv().all_text())
            .unwrap_or_else(|e| panic!("{name} is refused: {e}"));
        let texts = |key: &str, of: &Value| -> Vec<String> {
            of.as_array()
                .unwrap_or_else(|| panic!("{name}: {key}"))
                .iter()
                .map(|cell| {
                    cell.as_str()
                        .unwrap_or_else(|| panic!("{name}: {key}"))
                        .to_string()
                })
                .collect()
        };
        assert_eq!(
            table.names(),
            texts("columns", &expected["columns"]),
            "{name}: {}",
            expected["about"]
        );
        let read: Vec<Vec<String>> = (0..table.nrows())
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
        let wanted: Vec<Vec<String>> = expected["rows"]
            .as_array()
            .unwrap_or_else(|| panic!("{name}: rows"))
            .iter()
            .map(|row| texts("rows", row))
            .collect();
        assert_eq!(read, wanted, "{name}: {}", expected["about"]);
    }
}

#[test]
fn a_cell_is_the_number_of_the_shared_cases() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cells/numbers.json");
    let expected: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    assert!(expected["about"].is_string());
    let cells = expected["cells"].as_array().unwrap();
    assert!(cells.len() >= 46, "only {} cells were found", cells.len());
    for case in cells {
        let cell = case["cell"].as_str().unwrap();
        // The number a column holds that has this one cell; an empty cell holds nothing.
        let column = infer_column(vec![(!cell.is_empty()).then(|| cell.to_string())], false);
        let read: Option<f64> = match column {
            Column::Int(values) => values[0].map(|whole| whole as f64),
            Column::Float(values) => values[0].filter(|number| number.is_finite()),
            _ => None,
        };
        assert_eq!(read, case["number"].as_f64(), "the cell {cell:?}");
    }
}
