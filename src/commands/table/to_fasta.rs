//! `table to-fasta`: write the sequences of a table as a FASTA file.
//!
//! The file can be used as a database: every sequence stands in it once,
//! and every name stands for one sequence. What the table says of a
//! sequence in several rows (its names, its donors) is put together by
//! the sequence, so the order of the rows decides nothing.
//!
//! A table in which no sequence is left gives a FASTA file without
//! sequences: an ordinary result (a plate on which nothing new was
//! found), which the commands that read FASTA files take as that
//! ([`records`]).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::{Path, PathBuf};

use super::common::{listed, read_cells, split_list, Pattern};
use crate::columns::evidence::SEGREGATES;
use crate::commands::fasta::records::{self, name_and_rest};
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::io::inputs::{self, Input};
use crate::logging::counted;
use crate::seq::dna::only_bases;
use crate::seq::{Allele, Names};
use crate::{info, warn};

/// What `table to-fasta` is asked for; an option is named in the field
/// of its name.
#[derive(Debug, Clone)]
pub struct ToFastaParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Column with the names of the sequences.
    pub name_column: String,
    /// Column with the sequences, or several, comma-separated, whose
    /// cells are joined in the order given.
    pub sequence_column: String,
    /// Column whose text is written after the name.
    pub description_column: Option<String>,
    /// Only the rows whose name holds this pattern are used.
    pub name_pattern: Option<String>,
    /// What this pattern finds is taken out of the names.
    pub strip_pattern: Option<String>,
    /// Only the rows whose description holds this pattern are used. With
    /// brackets in the pattern, what the first pair encloses is the
    /// description that is written; without, the whole description.
    pub description_pattern: Option<String>,
    /// Keep the order of the table instead of sorting by name.
    pub no_sort: bool,
    /// Minimum number of donors carrying the sequence.
    pub min_donors: usize,
    pub donor_column: String,
    /// A FASTA file whose sequences are not written: the database, when
    /// the sequences that are not in it are wanted.
    pub not_in: Option<PathBuf>,
}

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
    /// The rows that say that the donors carry it as an allele is
    /// carried, and those that say that they do not.
    segregates: (usize, usize),
    /// Its place among the sequences of the table, in the order of
    /// their first rows.
    order: usize,
}

/// The entry most rows have; of several with as many rows, the first in
/// the order of the alphabet. The order of the rows decides nothing.
fn most_rows<T>(entries: &BTreeMap<T, usize>) -> Option<&T> {
    let mut best: Option<(&T, usize)> = None;
    for (entry, rows) in entries {
        if best.is_none_or(|(_, most)| *rows > most) {
            best = Some((entry, *rows));
        }
    }
    best.map(|(entry, _)| entry)
}

/// The name most rows of a sequence have, and what follows it in those
/// rows. A name is the first word of its cell: rows whose cells say
/// something else behind the same name are rows of one name.
fn name_of_most_rows(cells: &BTreeMap<String, usize>) -> (&str, &str) {
    let mut names: BTreeMap<&str, usize> = BTreeMap::new();
    for (cell, rows) in cells {
        *names.entry(name_and_rest(cell).0).or_default() += rows;
    }
    let name = most_rows(&names).copied().unwrap_or("");
    let rests: BTreeMap<&str, usize> = cells
        .iter()
        .map(|(cell, rows)| (name_and_rest(cell), *rows))
        .filter(|((of, _), _)| *of == name)
        .map(|((_, rest), rows)| (rest, rows))
        .collect();
    (name, most_rows(&rests).copied().unwrap_or(""))
}

/// How many sequences of the table every name is given to, by any of
/// their rows. Counted before any sequence is left out: a name that
/// stands for two sequences of the table is no name of either, also
/// where only one of them is written.
fn holders_of_names(found: &HashMap<String, Found>) -> HashMap<String, usize> {
    let mut holders: HashMap<String, usize> = HashMap::new();
    for of_sequence in found.values() {
        let names: BTreeSet<&str> = of_sequence
            .names
            .keys()
            .map(|cell| name_and_rest(cell).0)
            .collect();
        for name in names {
            *holders.entry(name.to_string()).or_default() += 1;
        }
    }
    holders
}

/// A record of the file: one sequence under one name.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Record {
    /// The name: the first word of the header line.
    name: String,
    /// What follows the name in the header line, if anything.
    rest: String,
    sequence: String,
    /// The place of the sequence in the table ([`Found::order`]).
    order: usize,
}

/// Give every record a name of its own, and none that the database has
/// for another sequence.
///
/// A name that stands for one sequence stays as it is. A name that
/// stands for several sequences, of the table (`holders`, by
/// [`holders_of_names`]) or of the database, stays with the database if
/// it is a name of the database and with no record otherwise: every
/// record that had it is named after it, with `_S` and digits that stand
/// for its sequence ([`Names`]). Returns the earlier and the new name of
/// every record that was renamed.
fn make_names_unique(
    records: &mut [Record],
    holders: &HashMap<String, usize>,
    database: &[Allele],
) -> Vec<(String, String)> {
    let of_database: HashSet<&str> = database.iter().map(|allele| allele.name.as_str()).collect();
    let its_own: Vec<bool> = records
        .iter()
        .map(|record| {
            let name = record.name.as_str();
            holders.get(name).is_none_or(|held| *held <= 1) && !of_database.contains(name)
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

/// The patterns of the command line.
struct Patterns {
    name: Option<Pattern>,
    strip: Option<Pattern>,
    description: Option<Pattern>,
}

impl Patterns {
    fn of(params: &ToFastaParams) -> Result<Self> {
        let pattern = |written: &Option<String>| written.as_deref().map(Pattern::new).transpose();
        Ok(Patterns {
            name: pattern(&params.name_pattern)?,
            strip: pattern(&params.strip_pattern)?,
            description: pattern(&params.description_pattern)?,
        })
    }

    /// The description that is written for a row whose description cell
    /// holds `text`, or `None` when the row is not used: the pattern is
    /// not found in it. With brackets in the pattern the description is
    /// what the first pair encloses; without, it is the cell as it is.
    fn description(&self, text: &str, place: &dyn Fn() -> String) -> Result<Option<String>> {
        let Some(pattern) = &self.description else {
            return Ok(Some(text.to_string()));
        };
        let found = pattern.matches(text, place)?;
        let Some(first) = found.first() else {
            return Ok(None);
        };
        Ok(Some(if pattern.groups() == 0 {
            text.to_string()
        } else {
            first
                .get(1)
                .map_or_else(String::new, |part| part.as_str().to_string())
        }))
    }
}

/// The rows that give no record, each kind counted.
#[derive(Debug, Default)]
struct LeftOut {
    /// Rows whose name does not hold `--name-pattern`.
    by_name: usize,
    /// Rows whose description does not hold `--description-pattern`.
    by_description: usize,
    no_sequence: usize,
    other_letters: usize,
    /// Rows with a sequence and no name, and where the first stands.
    no_name: usize,
    first_without_name: Option<String>,
}

/// The columns of the table that the command reads, as the text that
/// stands in the file: a donor 007 is not the donor 7.
struct Cells<'t> {
    table: &'t Frame,
    names: &'t [Option<String>],
    /// The columns whose cells make up the sequence, in their order.
    sequences: Vec<&'t [Option<String>]>,
    descriptions: Option<(&'t str, &'t [Option<String>])>,
    donors: Option<&'t [Option<String>]>,
    segregates: Option<&'t [Option<String>]>,
}

impl<'t> Cells<'t> {
    fn of(
        table: &'t Frame,
        params: &'t ToFastaParams,
        sequence_columns: &[String],
    ) -> Result<Self> {
        require(table, &params.name_column, "")?;
        for column in sequence_columns {
            require(table, column, "")?;
        }
        if let Some(column) = &params.description_column {
            require(table, column, " (the column named by --description-column)")?;
        }
        if params.min_donors > 1 {
            require(
                table,
                &params.donor_column,
                " (needed for --min-donors; name the column with --donor-column)",
            )?;
        }
        Ok(Cells {
            table,
            names: table.strs(&params.name_column)?,
            sequences: sequence_columns
                .iter()
                .map(|column| table.strs(column))
                .collect::<Result<_>>()?,
            descriptions: match &params.description_column {
                Some(column) => Some((column.as_str(), table.strs(column)?)),
                None => None,
            },
            donors: match params.min_donors > 1 {
                true => Some(table.strs(&params.donor_column)?),
                false => None,
            },
            segregates: match table.has_column(SEGREGATES) {
                true => Some(table.strs(SEGREGATES)?),
                false => None,
            },
        })
    }

    /// What the rows say of every sequence, and the rows that say
    /// nothing.
    fn gather(
        &self,
        params: &ToFastaParams,
        patterns: &Patterns,
    ) -> Result<(HashMap<String, Found>, LeftOut)> {
        let mut found: HashMap<String, Found> = HashMap::new();
        let mut left_out = LeftOut::default();
        for row in 0..self.table.nrows() {
            let cell = |cells: &'t [Option<String>]| cells.get(row).and_then(Option::as_deref);
            let in_column =
                |column: &str| format!("{}, column '{column}'", self.table.place_of(row));
            let name = cell(self.names).unwrap_or("");
            let in_names = || in_column(&params.name_column);
            if let Some(pattern) = &patterns.name {
                if !pattern.found_in(name, &in_names)? {
                    left_out.by_name += 1;
                    continue;
                }
            }
            let description = match self.descriptions {
                None => String::new(),
                Some((column, cells)) => {
                    let text = cell(cells).unwrap_or("");
                    match patterns.description(text, &|| in_column(column))? {
                        Some(description) => description,
                        None => {
                            left_out.by_description += 1;
                            continue;
                        }
                    }
                }
            };
            // Small letters are the same bases as capitals.
            let sequence: String = self
                .sequences
                .iter()
                .filter_map(|cells| cell(cells))
                .collect::<String>()
                .to_ascii_uppercase();
            if sequence.is_empty() {
                left_out.no_sequence += 1;
                continue;
            }
            if !only_bases(&sequence) {
                left_out.other_letters += 1;
                continue;
            }
            let name = match &patterns.strip {
                Some(pattern) => pattern.removed_from(name, &in_names)?,
                None => name.to_string(),
            };
            let name = name.trim();
            if name.is_empty() {
                left_out.no_name += 1;
                left_out
                    .first_without_name
                    .get_or_insert_with(|| self.table.place_of(row));
                continue;
            }
            let sequences = found.len();
            let of_sequence = found.entry(sequence).or_insert_with(|| Found {
                order: sequences,
                ..Found::default()
            });
            *of_sequence.names.entry(name.to_string()).or_default() += 1;
            *of_sequence
                .descriptions
                .entry(description.trim().to_string())
                .or_default() += 1;
            if let Some(donor) = self.donors.and_then(cell) {
                of_sequence.donors.insert(donor.to_string());
            }
            match self.segregates.and_then(cell) {
                Some("true") => of_sequence.segregates.0 += 1,
                Some("false") => of_sequence.segregates.1 += 1,
                _ => {}
            }
        }
        Ok((found, left_out))
    }
}

/// Say which rows were not used, and refuse a table in which a sequence
/// has no name.
fn report(left_out: &LeftOut, rows: usize, params: &ToFastaParams) -> Result<()> {
    if let Some(pattern) = &params.name_pattern {
        info!(
            "{} of {} have the pattern '{pattern}' in the column {} (--name-pattern)",
            rows - left_out.by_name,
            counted(rows, "row", "rows"),
            params.name_column
        );
    }
    if let (Some(pattern), Some(column)) = (&params.description_pattern, &params.description_column)
    {
        info!(
            "{} of them have the pattern '{pattern}' in the column {column} (--description-pattern)",
            rows - left_out.by_name - left_out.by_description
        );
    }
    if let Some(first) = &left_out.first_without_name {
        return Err(Error::parse(
            &params.input,
            format!(
                "{} a sequence but no name in the column '{}'{} (the first: {first}). Every sequence of a FASTA file needs a name: fill in the names, or leave these rows out first (`table filter` with --pattern . on that column keeps the rows that have a name)",
                match left_out.no_name {
                    1 => "1 row has".to_string(),
                    rows => format!("{rows} rows have"),
                },
                params.name_column,
                if params.strip_pattern.is_some() {
                    " after --strip-pattern took its part away"
                } else {
                    ""
                }
            ),
        ));
    }
    if left_out.no_sequence + left_out.other_letters > 0 {
        info!(
            "{} not written: {} without a sequence, {} with a sequence that holds letters other than A, C, G and T",
            match left_out.no_sequence + left_out.other_letters {
                1 => "1 row is".to_string(),
                rows => format!("{rows} rows are"),
            },
            left_out.no_sequence,
            left_out.other_letters
        );
    }
    Ok(())
}

/// Warn of new sequences that the donors do not carry as they carry an
/// allele. The table says so in a column, but the FASTA file does not, and
/// the next step takes every sequence of it for an allele.
fn say_which_are_no_alleles(found: &HashMap<String, Found>) {
    let mut names: Vec<String> = (found.values())
        .filter(|of_sequence| of_sequence.segregates.1 > of_sequence.segregates.0)
        .map(|of_sequence| {
            let (name, _) = name_of_most_rows(&of_sequence.names);
            name.to_string()
        })
        .collect();
    if names.is_empty() {
        return;
    }
    names.sort();
    warn!(
        "{} not carried the way an allele is (`{SEGREGATES}` is false): nearly every donor has it, or it goes with another sequence in a fixed share: {}. It is probably a gene that the database lacks, a second copy of a gene, or an error that comes again and again. Named after the nearest allele, it makes a genotype of that gene wrong in nearly every donor. Look at it before it is used as an allele: give it the name of its own gene, or leave it out (`table exclude` with --alleles)",
        match names.len() {
            1 => "1 of the sequences written is".to_string(),
            sequences => format!("{sequences} of the sequences written are"),
        },
        listed(&names)
    );
}

/// One record for every sequence, under the name most of its rows have.
fn records_of(found: HashMap<String, Found>) -> Vec<Record> {
    let mut several_names: Vec<String> = Vec::new();
    let records: Vec<Record> = found
        .into_iter()
        .map(|(sequence, of_sequence)| {
            let (name, rest) = name_of_most_rows(&of_sequence.names);
            let others: Vec<&str> = of_sequence
                .names
                .keys()
                .map(String::as_str)
                .filter(|other| name_and_rest(other).0 != name)
                .collect();
            if !others.is_empty() {
                several_names.push(format!("{name} (also named {})", others.join(", ")));
            }
            let description = most_rows(&of_sequence.descriptions).map_or("", String::as_str);
            Record {
                name: name.to_string(),
                rest: [rest, description]
                    .iter()
                    .filter(|text| !text.is_empty())
                    .copied()
                    .collect::<Vec<_>>()
                    .join(" "),
                sequence,
                order: of_sequence.order,
            }
        })
        .collect();
    if !several_names.is_empty() {
        several_names.sort();
        info!(
            "{} more than one name in the table. Each is written once, under the name most of its rows have (of names with as many rows, the first in the order of the alphabet); the other names are not written: {}",
            match several_names.len() {
                1 => "1 sequence has".to_string(),
                sequences => format!("{sequences} sequences have"),
            },
            listed(&several_names)
        );
    }
    records
}

/// Write the sequences of the table as a FASTA file.
pub fn run(params: &ToFastaParams) -> Result<()> {
    let mut needed = vec![Input::table(&params.input, "table with sequences").may_be_empty()];
    if let Some(known) = &params.not_in {
        needed
            .push(Input::fasta(known, "sequences that are not written (--not-in)").may_be_empty());
    }
    inputs::check(&needed)?;
    let mut read: Vec<&Path> = vec![&params.input];
    read.extend(params.not_in.as_deref());
    inputs::check_result_file(&params.output, &read)?;
    if params.description_pattern.is_some() && params.description_column.is_none() {
        return Err(Error::invalid(
            "--description-pattern needs the column it looks at: name it with --description-column",
        ));
    }
    let patterns = Patterns::of(params)?;
    let sequence_columns = split_list(&params.sequence_column);

    let table = read_cells(&params.input)?;
    let cells = Cells::of(&table, params, &sequence_columns)?;
    info!(
        "{}: {}",
        params.input.display(),
        counted(table.nrows(), "row", "rows")
    );
    if sequence_columns.len() > 1 {
        info!(
            "A sequence is the cells of the columns {} of a row, one after the other",
            sequence_columns.join(", ")
        );
    }
    let (mut found, left_out) = cells.gather(params, &patterns)?;
    report(&left_out, table.nrows(), params)?;
    let holders = holders_of_names(&found);

    // The sequences that are asked for.
    let database = match &params.not_in {
        Some(known) => records::alleles(known)?,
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
    if params.min_donors > 1 {
        let before = found.len();
        found.retain(|_, of_sequence| of_sequence.donors.len() >= params.min_donors);
        info!(
            "{} of {before} sequences were found in at least {} donors (--min-donors)",
            found.len(),
            params.min_donors
        );
        if params.not_in.is_some() && found.len() < before {
            info!(
                "  Of the others some may be alleles that few donors have. Such a donor shows only its other allele of the gene when `search exact` counts with this file, and `analyze genotype` calls it homozygous, with `copies` near 1"
            );
        }
    }

    if params.not_in.is_some() {
        say_which_are_no_alleles(&found);
    }

    let mut records = records_of(found);
    // The order of the sequences decides which of two keeps a name: it
    // must not be the order of the rows.
    records.sort_by(|a, b| a.sequence.cmp(&b.sequence));
    let mut renamed: Vec<String> = make_names_unique(&mut records, &holders, &database)
        .into_iter()
        .map(|(before, after)| format!("{before} as {after}"))
        .collect();
    if !renamed.is_empty() {
        renamed.sort();
        warn!(
            "{} a name that stands for another sequence as well{}. A name must stand for one sequence, so each of them is written under a name of its own, made of the earlier name, _S and digits that stand for the sequence: {}",
            match renamed.len() {
                1 => "1 sequence had".to_string(),
                sequences => format!("{sequences} sequences had"),
            },
            if params.not_in.is_some() {
                ", in the table or in the file given with --not-in"
            } else {
                " in the table"
            },
            listed(&renamed)
        );
    }
    if params.no_sort {
        records.sort_by_key(|record| record.order);
    } else {
        records.sort_by(|a, b| a.name.cmp(&b.name));
    }

    let headers: Vec<String> = records
        .iter()
        .map(|record| records::header(&record.name, &record.rest))
        .collect();
    records::write(
        &params.output,
        headers
            .iter()
            .zip(&records)
            .map(|(header, record)| (header.as_str(), record.sequence.as_str())),
    )?;
    if records.is_empty() {
        warn!(
            "No sequence is left to write: {} is a FASTA file without sequences. The commands that read FASTA files take it as that: `fasta merge` adds nothing from it",
            params.output.display()
        );
    } else {
        info!(
            "{} written to {}{}",
            counted(records.len(), "unique sequence", "unique sequences"),
            params.output.display(),
            if params.no_sort {
                ", in the order in which they first stand in the table"
            } else {
                ", sorted by name"
            }
        );
    }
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
            order: 0,
        }
    }

    /// The sequences of a table, each with the cells of its name column.
    fn table_of(rows: &[(&str, &[(&str, usize)])]) -> HashMap<String, Found> {
        rows.iter()
            .map(|(sequence, names)| {
                let names = names.iter().map(|(name, rows)| (name.to_string(), *rows));
                let found = Found {
                    names: names.collect(),
                    ..Found::default()
                };
                (sequence.to_string(), found)
            })
            .collect()
    }

    /// How many of the records have every name: none has another one.
    fn holders_of(records: &[Record]) -> HashMap<String, usize> {
        let mut holders = HashMap::new();
        for record in records {
            *holders.entry(record.name.clone()).or_default() += 1;
        }
        holders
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
        assert_eq!(
            most_rows(&entries(&[("b", 1), ("a", 1)])),
            Some(&"a".to_string())
        );
        assert_eq!(
            most_rows(&entries(&[("a", 1), ("b", 2)])),
            Some(&"b".to_string())
        );
        assert_eq!(most_rows(&entries(&[])), None);
    }

    /// Four rows are named A and three B. (The cells were counted: `A x`
    /// and `A y` have two rows each, fewer than `B`, and B was written.)
    #[test]
    fn a_name_is_the_first_word_of_its_cell_also_when_rows_are_counted() {
        let cells = |pairs: &[(&str, usize)]| -> BTreeMap<String, usize> {
            let pairs = pairs.iter();
            pairs
                .map(|(cell, rows)| (cell.to_string(), *rows))
                .collect()
        };
        let several = cells(&[("A x", 2), ("A y", 2), ("B", 3)]);
        assert_eq!(name_of_most_rows(&several), ("A", "x"));
        // What follows the name is what most rows of that name have.
        let rests = cells(&[("A y", 3), ("A x", 1), ("B z", 3)]);
        assert_eq!(name_of_most_rows(&rests), ("A", "y"));
        assert_eq!(name_of_most_rows(&cells(&[])), ("", ""));
    }

    fn patterns(description: &str) -> Patterns {
        Patterns {
            name: None,
            strip: None,
            description: Some(Pattern::new(description).unwrap()),
        }
    }

    /// `--description-pattern` chooses rows. What is written after the
    /// name is the description itself, or the part of it that brackets
    /// in the pattern enclose: never nothing because the pattern has no
    /// brackets.
    #[test]
    fn a_description_pattern_without_brackets_keeps_the_description() {
        let nowhere = String::new;
        let said =
            |pattern: &str, text: &str| patterns(pattern).description(text, &nowhere).unwrap();
        assert_eq!(
            said("novel", "a novel allele"),
            Some("a novel allele".to_string())
        );
        assert_eq!(said("novel", "known"), None);
        assert_eq!(
            said("(novel) allele", "a novel allele"),
            Some("novel".to_string())
        );
        assert_eq!(said("a (novel)?", "a known allele"), Some(String::new()));
        // An empty cell is the empty text.
        assert_eq!(said("^$", ""), Some(String::new()));
        assert_eq!(said("x", ""), None);
        // Without the option every description is written as it is.
        let none = Patterns {
            name: None,
            strip: None,
            description: None,
        };
        assert_eq!(
            none.description("as it is", &nowhere).unwrap(),
            Some("as it is".to_string())
        );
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
        let holders = holders_of(&records);
        let changes = make_names_unique(&mut records, &holders, &[]);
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
        make_names_unique(&mut turned, &holders, &[]);
        assert_eq!(turned[0].name, records[2].name);
        assert_eq!(turned[1].name, records[1].name);
    }

    /// Most rows call the first sequence A, one row calls the second A as
    /// well, though it is written as B: a row named A may mean either, so
    /// A is written for neither.
    #[test]
    fn a_name_that_some_rows_give_another_sequence_is_written_for_none() {
        let found = table_of(&[
            ("ACGT", &[("A", 3)]),
            ("ACGC", &[("A x", 1), ("B", 2)]),
            ("GGGG", &[("C", 1), ("C again", 1)]),
        ]);
        let holders = holders_of_names(&found);
        assert_eq!((holders["A"], holders["B"], holders["C"]), (2, 1, 1));
        let mut records = records_of(found);
        records.sort_by(|a, b| a.name.cmp(&b.name));
        let changes = make_names_unique(&mut records, &holders, &[]);
        assert_eq!(changes, [("A".to_string(), unique_name("A", "ACGT"))]);
        assert_eq!(names_of(&records)[1..], ["B", "C"]);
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
        let holders = holders_of(&records);
        let changes = make_names_unique(&mut records, &holders, &database);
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
