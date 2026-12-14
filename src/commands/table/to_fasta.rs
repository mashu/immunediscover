//! `table to-fasta`: write the sequences of a table as a FASTA file.
//!
//! The file can be used as a database: every sequence stands in it once,
//! and every name stands for one sequence. What the table says of a
//! sequence in several rows (its names, its donors) is put together by
//! the sequence, so the order of the rows decides nothing.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use super::common::{check_result, is_match, regex, remove_matches};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress;
use crate::io::inputs::{self, Input};
use crate::io::tsv::{read_table, ReadOptions};
use crate::logging::counted;
use crate::seq::dna::only_bases;
use crate::seq::{load_alleles, Allele, Names};
use crate::{info, warn};

#[derive(Debug, Clone)]
pub struct ToFastaParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Column with sequence names.
    pub name_column: String,
    /// Sequence column, or comma-separated columns to concatenate.
    pub sequence_columns: String,
    /// Column appended to the FASTA header as description.
    pub description_column: Option<String>,
    /// Keep rows whose name matches. Names are exported unchanged; use
    /// `cleanup` to remove text from them.
    pub filter: Option<String>,
    /// Regex removed from names.
    pub cleanup: Option<String>,
    /// Keep rows whose description matches; capture group 1, if any,
    /// becomes the exported description.
    pub description_filter: Option<String>,
    pub sort_by_name: bool,
    /// Minimum number of donors carrying the sequence.
    pub min_cases: usize,
    pub case_column: String,
    /// A FASTA file whose sequences are not written: the database, when
    /// the sequences that are not in it are wanted.
    pub not_in: Option<PathBuf>,
}

/// How many names are listed in a message before the rest is counted.
const LISTED: usize = 20;

fn require(table: &Frame, column: &str, context: &str) -> Result<()> {
    match table.index_of(column) {
        Ok(_) => Ok(()),
        Err(error) => Err(Error::invalid(format!("{error}{context}"))),
    }
}

/// What the rows of the table say of one sequence.
#[derive(Debug, Default)]
struct Found {
    /// The names its rows give it, each with its number of rows.
    names: BTreeMap<String, usize>,
    /// The descriptions of its rows, each with its number of rows.
    descriptions: BTreeMap<String, usize>,
    /// The donors it was found in.
    donors: HashSet<String>,
    /// The first row it stands in.
    first_row: usize,
}

/// The entry most rows have; of several with as many rows, the first in
/// the order of the alphabet. The order of the rows decides nothing.
fn most_rows(entries: &BTreeMap<String, usize>) -> Option<&str> {
    let mut best: Option<(&str, usize)> = None;
    for (entry, rows) in entries {
        if best.is_none_or(|(_, most)| *rows > most) {
            best = Some((entry, *rows));
        }
    }
    best.map(|(entry, _)| entry)
}

/// A record of the file: one sequence under one name.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Record {
    /// The name: the first word of the header line.
    name: String,
    /// What follows the name in the header line, if anything.
    rest: String,
    sequence: String,
    first_row: usize,
}

/// The name of a record and what follows it: a name is one word, as
/// every reader of FASTA takes it.
fn name_and_rest(text: &str) -> (&str, &str) {
    let text = text.trim();
    match text.split_once(char::is_whitespace) {
        Some((name, rest)) => (name, rest.trim_start()),
        None => (text, ""),
    }
}

/// Give every record a name of its own, and none that the database has
/// for another sequence.
///
/// A name that stands for one sequence stays as it is. A name that
/// stands for several sequences, of the records or of the database,
/// stays with the database if it is a name of the database and with no
/// record otherwise: every record that had it is named after it, with
/// `_S` and digits that stand for its sequence ([`Names`]). Returns the
/// earlier and the new name of every record that was renamed.
fn make_names_unique(records: &mut [Record], database: &[Allele]) -> Vec<(String, String)> {
    let mut holders: HashMap<&str, usize> = HashMap::new();
    for record in records.iter() {
        *holders.entry(record.name.as_str()).or_default() += 1;
    }
    let of_database: HashSet<&str> = database.iter().map(|allele| allele.name.as_str()).collect();
    let its_own: Vec<bool> = records
        .iter()
        .map(|record| {
            holders[record.name.as_str()] == 1 && !of_database.contains(record.name.as_str())
        })
        .collect();
    // The names that are in use: those of the database, and those of the
    // records that keep theirs.
    let mut in_use: Vec<Allele> = database.to_vec();
    in_use.extend(
        records
            .iter()
            .zip(&its_own)
            .filter(|(_, own)| **own)
            .map(|(record, _)| Allele::new(record.name.as_str(), record.sequence.as_str())),
    );
    let mut names = Names::of_database(&in_use);
    let renamed: Vec<usize> = (0..records.len()).filter(|at| !its_own[*at]).collect();
    let given = names.name_all(
        renamed
            .iter()
            .map(|at| (records[*at].name.as_str(), records[*at].sequence.as_str())),
    );
    let mut changes = Vec::new();
    for (at, new) in renamed.into_iter().zip(given) {
        if records[at].name != new {
            changes.push((std::mem::replace(&mut records[at].name, new.clone()), new));
        }
    }
    changes
}

/// `names` in a message: all of them when they are few, else the first
/// and how many follow.
fn listed(names: &[String]) -> String {
    if names.len() <= LISTED {
        names.join(", ")
    } else {
        format!(
            "{} and {} more",
            names[..LISTED].join(", "),
            names.len() - LISTED
        )
    }
}

/// The text of every cell of a column; an empty cell is `None`.
fn cells(table: &Frame, column: &str) -> Result<Vec<Option<String>>> {
    Ok(match table.column(column)? {
        Column::Str(cells) => cells.clone(),
        other => other
            .iter()
            .map(|value| (!value.is_missing()).then(|| value.text()))
            .collect(),
    })
}

/// Export the table as single-line FASTA.
pub fn run(params: &ToFastaParams) -> Result<()> {
    let mut needed = vec![Input::table(&params.input, "table with sequences").may_be_empty()];
    if let Some(known) = &params.not_in {
        needed
            .push(Input::fasta(known, "sequences that are not written (--not-in)").may_be_empty());
    }
    inputs::check(&needed)?;
    let mut read: Vec<&Path> = vec![&params.input];
    read.extend(params.not_in.as_deref());
    check_result(&params.output, &read)?;
    if params.description_filter.is_some() && params.description_column.is_none() {
        return Err(Error::invalid(
            "--description-pattern needs the column it looks at: name it with --description-column",
        ));
    }
    let name_pattern = params.filter.as_deref().map(regex).transpose()?;
    let cleanup = params.cleanup.as_deref().map(regex).transpose()?;
    let description_pattern = params
        .description_filter
        .as_deref()
        .map(regex)
        .transpose()?;

    info!("Exporting TSV to FASTA");
    info!("Extracting sequences to FASTA format");
    let sequence_columns: Vec<String> = params
        .sequence_columns
        .split(',')
        .map(|c| c.trim().to_string())
        .collect();
    // Names, sequences and donors are the text that stands in the table,
    // whatever it looks like: a donor 007 is not the donor 7.
    let mut options = ReadOptions::tsv()
        .text_column(&params.name_column)
        .text_column(&params.case_column);
    for column in sequence_columns.iter().chain(&params.description_column) {
        options = options.text_column(column);
    }
    let table = read_table(&params.input, &options)?;
    require(&table, &params.name_column, "")?;
    for column in &sequence_columns {
        require(&table, column, "")?;
    }
    if sequence_columns.len() > 1 {
        info!(
            "Using multiple sequence columns for concatenation: {}",
            sequence_columns.join(", ")
        );
    }
    if let Some(column) = &params.description_column {
        require(
            &table,
            column,
            " (the column named by --description-column)",
        )?;
        info!("Using {column} column for FASTA descriptions");
    }
    if params.min_cases > 1 {
        require(
            &table,
            &params.case_column,
            " (needed for --min-cases; name the column with --case-column)",
        )?;
    }
    info!(
        "Loaded {} from input file",
        counted(table.nrows(), "row", "rows")
    );

    let names = cells(&table, &params.name_column)?;
    let parts: Vec<Vec<Option<String>>> = sequence_columns
        .iter()
        .map(|column| cells(&table, column))
        .collect::<Result<_>>()?;
    let descriptions = params
        .description_column
        .as_ref()
        .map(|column| cells(&table, column))
        .transpose()?;
    let donors = if params.min_cases > 1 {
        Some(cells(&table, &params.case_column)?)
    } else {
        None
    };

    // What the rows say of every sequence.
    let mut found: HashMap<String, Found> = HashMap::new();
    let (mut by_name, mut by_description) = (0usize, 0usize);
    let (mut no_sequence, mut other_letters, mut no_name) = (0usize, 0usize, 0usize);
    for row in 0..table.nrows() {
        let name = names[row].as_deref().unwrap_or("");
        if let Some(pattern) = &name_pattern {
            if names[row].is_none() || !is_match(pattern, name) {
                by_name += 1;
                continue;
            }
        }
        // The description that is written: the cell, or with a pattern
        // the part of it that the brackets of the pattern enclose.
        let description = match (&descriptions, &description_pattern) {
            (None, _) => String::new(),
            (Some(cells), None) => cells[row].clone().unwrap_or_default(),
            (Some(cells), Some(pattern)) => {
                let captured = cells[row]
                    .as_deref()
                    .and_then(|text| pattern.captures(text).ok().flatten())
                    .map(|captures| {
                        captures
                            .get(1)
                            .map_or("", |group| group.as_str())
                            .to_string()
                    });
                match captured {
                    Some(description) => description,
                    None => {
                        by_description += 1;
                        continue;
                    }
                }
            }
        };
        let sequence: String = parts
            .iter()
            .filter_map(|column| column[row].as_deref())
            .collect::<String>()
            .to_ascii_uppercase();
        if sequence.is_empty() {
            no_sequence += 1;
            continue;
        }
        if !only_bases(&sequence) {
            other_letters += 1;
            continue;
        }
        let name = match cleanup.as_ref().filter(|pattern| is_match(pattern, name)) {
            Some(pattern) => remove_matches(pattern, name).trim().to_string(),
            None => name.trim().to_string(),
        };
        if name.is_empty() {
            no_name += 1;
            continue;
        }
        let rows = found.len();
        let of_sequence = found.entry(sequence).or_insert_with(|| Found {
            first_row: rows,
            ..Found::default()
        });
        *of_sequence.names.entry(name).or_default() += 1;
        *of_sequence
            .descriptions
            .entry(description.trim().to_string())
            .or_default() += 1;
        if let Some(donor) = donors.as_ref().and_then(|cells| cells[row].as_deref()) {
            of_sequence.donors.insert(donor.to_string());
        }
    }
    if let Some(pattern) = &params.filter {
        info!(
            "Filtering rows where {} matches regex pattern '{pattern}'",
            params.name_column
        );
        info!(
            "After filtering: {} rows remaining",
            table.nrows() - by_name
        );
    }
    if let (Some(pattern), Some(column)) = (&params.description_filter, &params.description_column)
    {
        info!("Filtering rows where {column} matches regex pattern '{pattern}'");
        info!(
            "After description filtering: {} rows remaining",
            table.nrows() - by_name - by_description
        );
    }
    if no_name > 0 {
        return Err(Error::parse(
            &params.input,
            format!(
                "{no_name} row(s) have a sequence but no name in the column '{}'{}. Every sequence of a FASTA file needs a name: fill in the names, or leave these rows out first (`table filter` with --pattern . on that column keeps the rows that have a name)",
                params.name_column,
                if params.cleanup.is_some() {
                    " after --strip-pattern took its part away"
                } else {
                    ""
                }
            ),
        ));
    }
    if no_sequence + other_letters > 0 {
        info!(
            "{} row(s) are not written: {no_sequence} without a sequence, {other_letters} with a sequence that holds letters other than A, C, G and T",
            no_sequence + other_letters
        );
    }

    // The sequences that are asked for.
    let database = match &params.not_in {
        Some(known) => load_alleles(known)?,
        None => Vec::new(),
    };
    if let Some(known) = &params.not_in {
        let before = found.len();
        for allele in &database {
            found.remove(allele.sequence.as_str());
        }
        info!(
            "{} of {before} sequences are in {} and are not written (--not-in); {} are not in it",
            before - found.len(),
            known.display(),
            found.len()
        );
    }
    if params.min_cases > 1 {
        info!(
            "Filtering sequences present in at least {} donors",
            params.min_cases
        );
        found.retain(|_, of_sequence| of_sequence.donors.len() >= params.min_cases);
        info!(
            "After mincase filtering (≥{} donors): {} sequences remaining",
            params.min_cases,
            found.len()
        );
    }

    // One record for every sequence, under the name most of its rows have.
    let mut several_names: Vec<String> = Vec::new();
    let mut records: Vec<Record> = found
        .into_iter()
        .map(|(sequence, of_sequence)| {
            let kept = most_rows(&of_sequence.names).unwrap_or("").to_string();
            let (name, rest) = name_and_rest(&kept);
            let others: Vec<&str> = of_sequence
                .names
                .keys()
                .map(String::as_str)
                .filter(|other| name_and_rest(other).0 != name)
                .collect();
            if !others.is_empty() {
                several_names.push(format!("{name} (also named {})", others.join(", ")));
            }
            let description = most_rows(&of_sequence.descriptions).unwrap_or("");
            Record {
                name: name.to_string(),
                rest: [rest, description]
                    .iter()
                    .filter(|text| !text.is_empty())
                    .copied()
                    .collect::<Vec<_>>()
                    .join(" "),
                sequence,
                first_row: of_sequence.first_row,
            }
        })
        .collect();
    if !several_names.is_empty() {
        several_names.sort();
        info!(
            "{} sequence(s) have more than one name in the table. Each is written once, under the name most of its rows have (of names with as many rows, the first in the order of the alphabet); the other names are not written: {}",
            several_names.len(),
            listed(&several_names)
        );
    }
    // The order of the sequences decides which of two keeps a name: it
    // must not be the order of the rows.
    records.sort_by(|a, b| a.sequence.cmp(&b.sequence));
    let mut renamed: Vec<String> = make_names_unique(&mut records, &database)
        .into_iter()
        .map(|(before, after)| format!("{before} as {after}"))
        .collect();
    if !renamed.is_empty() {
        renamed.sort();
        warn!(
            "{} sequence(s) had a name that stands for another sequence as well{}. A name must stand for one sequence, so each of them is written under a name of its own, made of the earlier name, _S and digits that stand for the sequence: {}",
            renamed.len(),
            if params.not_in.is_some() {
                ", in the table or in the file given with --not-in"
            } else {
                " in the table"
            },
            listed(&renamed)
        );
    }
    if params.sort_by_name {
        info!("Sorting alleles by name");
        records.sort_by(|a, b| a.name.cmp(&b.name));
    } else {
        records.sort_by_key(|record| record.first_row);
    }

    info!(
        "Writing {} sequences to {}",
        records.len(),
        params.output.display()
    );
    if records.is_empty() {
        warn!(
            "No sequence is left to write: {} holds no record",
            params.output.display()
        );
    }
    let mut out = compress::create(&params.output, false)?;
    for record in &records {
        let header = if record.rest.is_empty() {
            record.name.clone()
        } else {
            format!("{} {}", record.name, record.rest)
        };
        writeln!(out, ">{header}\n{}", record.sequence)
            .map_err(|e| Error::io(&params.output, e))?;
    }
    out.finish()?;
    info!(
        "Successfully extracted {} unique sequences to {}",
        records.len(),
        params.output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::unique_name;

    fn record(name: &str, sequence: &str) -> Record {
        Record {
            name: name.to_string(),
            rest: String::new(),
            sequence: sequence.to_string(),
            first_row: 0,
        }
    }

    fn names_of(records: &[Record]) -> Vec<&str> {
        records.iter().map(|record| record.name.as_str()).collect()
    }

    #[test]
    fn the_entry_of_most_rows_is_taken_whatever_the_order() {
        let entries = |pairs: &[(&str, usize)]| -> BTreeMap<String, usize> {
            pairs
                .iter()
                .map(|(entry, rows)| (entry.to_string(), *rows))
                .collect()
        };
        assert_eq!(most_rows(&entries(&[("b", 1), ("a", 1)])), Some("a"));
        assert_eq!(most_rows(&entries(&[("a", 1), ("b", 2)])), Some("b"));
        assert_eq!(most_rows(&entries(&[])), None);
    }

    #[test]
    fn a_name_is_the_first_word() {
        assert_eq!(name_and_rest("IGHV1-2*02"), ("IGHV1-2*02", ""));
        assert_eq!(
            name_and_rest(" IGHV1-2*02  Novel x "),
            ("IGHV1-2*02", "Novel x")
        );
        assert_eq!(name_and_rest("A\tb"), ("A", "b"));
    }

    /// A name that stands for one sequence stays; a name of two sequences
    /// stays with neither, and both are named after it.
    #[test]
    fn one_name_stands_for_one_sequence() {
        let mut records = [
            record("IGHV1-2*02", "ACGTAA"),
            record("IGHV1-18*01_S0050", "CAGGTT"),
            record("IGHV1-18*01_S0050", "CAGGTA"),
        ];
        let changes = make_names_unique(&mut records, &[]);
        assert_eq!(changes.len(), 2);
        assert_eq!(
            names_of(&records),
            [
                "IGHV1-2*02",
                unique_name("IGHV1-18*01", "CAGGTT").as_str(),
                unique_name("IGHV1-18*01", "CAGGTA").as_str(),
            ]
        );
        let distinct: HashSet<&str> = names_of(&records).into_iter().collect();
        assert_eq!(distinct.len(), 3);
        // The same records in another order get the same names.
        let mut turned = [
            record("IGHV1-18*01_S0050", "CAGGTA"),
            record("IGHV1-18*01_S0050", "CAGGTT"),
            record("IGHV1-2*02", "ACGTAA"),
        ];
        make_names_unique(&mut turned, &[]);
        assert_eq!(turned[0].name, records[2].name);
        assert_eq!(turned[1].name, records[1].name);
    }

    /// A name of the database stays with the database: a record that has
    /// it for another sequence gets a name of its own, and so does a
    /// record whose new name the database already has.
    #[test]
    fn a_name_of_the_database_is_given_to_no_other_sequence() {
        let truncated = "ACGTA";
        let taken = unique_name("IGHV3-15*01", truncated);
        let database = [
            Allele::new("IGHV3-15*01", "ACGTAC"),
            Allele::new(taken.as_str(), "GGGGGG"),
        ];
        let mut records = [record("IGHV3-15*01", truncated), record("other", "TTTT")];
        let changes = make_names_unique(&mut records, &database);
        assert_eq!(changes.len(), 1);
        assert_eq!(changes[0].0, "IGHV3-15*01");
        assert!(
            records[0].name.starts_with("IGHV3-15*01_S"),
            "{}",
            records[0].name
        );
        assert_ne!(records[0].name, taken);
        assert_eq!(records[1].name, "other");
    }
}
