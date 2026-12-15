//! The tables of `--allele-thresholds` and `--gene-thresholds`: a
//! threshold of their own for the alleles and genes that are named.
//!
//! A table a user writes is checked like an option the user types,
//! before any read is gone through. Every line names an allele or a gene
//! of the database, once, and gives a share: a line that does not is
//! refused with its number. The rule for the share is the one the
//! command line has for a share typed as an option, and is handed in by
//! the command line ([`ShareRule`]), so that it is written once.

use std::collections::HashMap;
use std::path::Path;

use super::frequencies::Thresholds;
use super::messages::thresholds_message;
use crate::commands::search::text;
use crate::error::{Error, Result};
use crate::info;
use crate::io::tsv::{read_table, ReadOptions};
use crate::seq::{gene_of, Allele};

/// The rule for a share that is given as text: its value, or what is
/// wrong with it, in words that follow the text that was given.
pub type ShareRule = fn(&str) -> std::result::Result<f64, String>;

/// Read the table of `option` at `path`: the columns `name` and `ratio`.
/// The names are those of `db`, the database of the run.
pub fn load(path: &Path, option: &str, db: &[Allele], rule: ShareRule) -> Result<Thresholds> {
    // Every cell as it is written, and every line of the file a row, so
    // that a row can be named by its line: row 0 stands in line 2.
    let table = read_table(path, &ReadOptions::tsv().all_text().blank_lines_as_rows())?;
    let names = text(&table, "name")?;
    let ratios = text(&table, "ratio")?;
    let mut thresholds = Thresholds::new();
    let mut line_of: HashMap<&str, usize> = HashMap::new();
    for (row, (name, ratio)) in names.iter().zip(&ratios).enumerate() {
        let (name, ratio) = (name.trim(), ratio.trim());
        if name.is_empty() && ratio.is_empty() {
            continue;
        }
        let value = threshold_of(name, ratio, row, &mut line_of, db, rule).map_err(|fault| {
            Error::parse(
                path,
                format!("line {} of the table of {option}: {fault}", row + 2),
            )
        })?;
        thresholds.insert(name.to_string(), value);
    }
    if !thresholds.is_empty() {
        info!("{}", thresholds_message(option, thresholds.len()));
    }
    Ok(thresholds)
}

/// The threshold of the line of row `row`, or what is wrong with it.
/// `line_of` holds the rows of the names met before.
fn threshold_of<'t>(
    name: &'t str,
    ratio: &str,
    row: usize,
    line_of: &mut HashMap<&'t str, usize>,
    db: &[Allele],
    rule: ShareRule,
) -> std::result::Result<f64, String> {
    if name.is_empty() {
        return Err(
            "no name stands in the column name. Give the allele or the gene the threshold is for"
                .to_string(),
        );
    }
    if let Some(first) = line_of.insert(name, row) {
        return Err(format!(
            "{name} stands a second time; line {} gives it a threshold already. Name every allele and gene once: of two thresholds neither is the one that was meant",
            first + 2
        ));
    }
    if !db
        .iter()
        .any(|allele| allele.name == name || gene_of(&allele.name) == name)
    {
        return Err(format!(
            "{name} is neither an allele nor a gene of the database. A name is written as in the database: the whole name of an allele (IGHV1-2*02), or the name of a gene as it stands before the '*' (IGHV1-2)"
        ));
    }
    if ratio.is_empty() {
        return Err(format!(
            "no threshold stands in the column ratio for {name}. Give a share between 0 and 1"
        ));
    }
    rule(ratio)
        .map_err(|fault| format!("the threshold '{ratio}' of {name} in the column ratio: {fault}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rule as the command line has it for a share: a number from 0
    /// to 1. (The command hands in the rule of the command line itself;
    /// `tests/search_exact.rs` holds the two against each other.)
    fn share(text: &str) -> std::result::Result<f64, String> {
        match text.parse::<f64>() {
            Ok(value) if (0.0..=1.0).contains(&value) => Ok(value),
            Ok(value) if value.is_finite() => Err("it is outside 0 to 1".to_string()),
            _ => Err("this is not a number".to_string()),
        }
    }

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHV1-2*02", "ACGT"),
            Allele::new("IGHV1-2*04", "ACGA"),
            Allele::new("IGHV3-9*01", "TTTT"),
        ]
    }

    fn loaded(content: &str) -> Result<Thresholds> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("limits.tsv");
        std::fs::write(&path, content).unwrap();
        load(&path, "--allele-thresholds", &db(), share)
    }

    fn refused(content: &str) -> String {
        let said = loaded(content).unwrap_err().to_string();
        let at = said
            .find("limits.tsv: ")
            .expect("the message names the file");
        said[at + "limits.tsv: ".len()..].to_string()
    }

    #[test]
    fn every_line_gives_an_allele_or_a_gene_its_threshold() {
        let table = loaded("name\tratio\nIGHV1-2*02\t0.2\n\nIGHV3-9\t0\n").unwrap();
        assert_eq!(table.len(), 2);
        assert_eq!(table["IGHV1-2*02"], 0.2);
        assert_eq!(table["IGHV3-9"], 0.0);
        // A table with its heading alone names nothing.
        assert!(loaded("name\tratio\n").unwrap().is_empty());
        // The columns may stand in any order, beside others.
        let table = loaded("note\tratio\tname\nx\t1\tIGHV1-2\n").unwrap();
        assert_eq!(table["IGHV1-2"], 1.0);
    }

    /// Of two thresholds for one name the last line won, so the order of
    /// the lines decided the result. Neither is taken.
    #[test]
    fn a_name_that_stands_twice_is_refused_with_both_lines() {
        let said = refused("name\tratio\nIGHV1-2*02\t0.6\nIGHV3-9\t0.1\nIGHV1-2*02\t0.2\n");
        assert!(
            said.starts_with("line 4 of the table of --allele-thresholds: IGHV1-2*02 stands a second time; line 2 gives it a threshold already."),
            "{said}"
        );
        // The same threshold twice is still a name twice.
        assert!(refused("name\tratio\nIGHV3-9\t0.1\nIGHV3-9\t0.1\n").starts_with("line 3 of"));
        // The lines are those of the file, also after an empty one.
        assert!(refused("name\tratio\nIGHV3-9\t0.1\n\n\nIGHV3-9\t0.3\n").starts_with("line 5 of"),);
    }

    #[test]
    fn a_threshold_that_is_no_share_is_refused_by_the_rule_for_shares() {
        let said = refused("name\tratio\nIGHV1-2*02\t0.2\nIGHV3-9\t1.5\n");
        assert_eq!(
            said,
            "line 3 of the table of --allele-thresholds: the threshold '1.5' of IGHV3-9 in the column ratio: it is outside 0 to 1"
        );
        for (cell, fault) in [
            ("nan", "this is not a number"),
            ("NaN", "this is not a number"),
            ("inf", "this is not a number"),
            ("-0.1", "it is outside 0 to 1"),
            ("half", "this is not a number"),
        ] {
            let said = refused(&format!("name\tratio\nIGHV3-9\t{cell}\n"));
            assert!(said.starts_with("line 2 of"), "{said}");
            assert!(said.ends_with(fault), "{cell}: {said}");
        }
        let said = refused("name\tratio\nIGHV3-9\t\n");
        assert!(
            said.starts_with("line 2 of the table of --allele-thresholds: no threshold stands in the column ratio for IGHV3-9."),
            "{said}"
        );
    }

    #[test]
    fn a_name_the_database_does_not_hold_is_refused() {
        let said = refused("name\tratio\nIGHV1-2*02\t0.2\nIGHV1-2*03\t0.2\n");
        assert!(
            said.starts_with("line 3 of the table of --allele-thresholds: IGHV1-2*03 is neither an allele nor a gene of the database."),
            "{said}"
        );
        // The start of a gene's name is no gene.
        assert!(
            refused("name\tratio\nIGHV1\t0.2\n").contains("IGHV1 is neither an allele nor a gene")
        );
        let said = refused("name\tratio\n\t0.2\n");
        assert!(
            said.starts_with(
                "line 2 of the table of --allele-thresholds: no name stands in the column name."
            ),
            "{said}"
        );
    }
}
