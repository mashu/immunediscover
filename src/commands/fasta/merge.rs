//! `fasta merge`: merge FASTA files into one that can be used as a
//! database: every distinct sequence once, and every name for one
//! sequence.
//!
//! The name of a record is the first word of its header line, as every
//! command reads it; what follows the name is carried along and decides
//! nothing.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use crate::commands::table::common::{is_match, regex, remove_matches};
use crate::error::{Error, Result};
use crate::io::fasta::{
    allele_name_of, identifier_of, named_by_field_message, read_fasta, write_fasta,
    DEFAULT_LINE_WIDTH,
};
use crate::io::inputs::{self, Input};
use crate::{info, warn};

#[derive(Debug, Clone)]
pub struct MergeParams {
    pub output: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub sort_by_name: bool,
    /// Regex removed from sequence names.
    pub cleanup: Option<String>,
    /// Of records that belong together the first counts: a sequence
    /// under several names keeps the first name. Else the last counts,
    /// also where a name stands for several sequences.
    pub prefer_first: bool,
    /// Prefix names with the source file name.
    pub add_source_prefix: bool,
}

/// One distinct sequence and where its name came from.
#[derive(Debug)]
struct Entry {
    sequence: String,
    /// The name: the first word of the header line.
    name: String,
    /// What follows the name in the header line.
    rest: String,
    /// The file the name came from.
    source: String,
    /// The place of the record the name came from, among all records.
    place: usize,
    /// Every `(name, file)` this sequence was seen under, if more than one.
    duplicates: Vec<(String, String)>,
}

impl Entry {
    fn header(&self) -> String {
        record_name(&self.name, &self.rest)
    }
}

fn file_stem(path: &Path) -> String {
    path.file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn file_name(source: &str) -> String {
    Path::new(source)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// Name given to a record: its identifier, followed by the rest of the
/// header line when there is one.
fn record_name(identifier: &str, comment: &str) -> String {
    if comment.is_empty() {
        identifier.to_string()
    } else {
        format!("{identifier} {comment}")
    }
}

/// The name of a record and what follows it in its header line. The
/// name is that of the allele ([`allele_name_of`]): the first word, or,
/// of a first word made of fields separated by `|` (the headers of
/// IMGT/GENE-DB), the field of the form `GENE*ALLELE`. Such a header is
/// kept whole after the name, so that nothing of it is lost.
fn name_and_rest(header: &str) -> (&str, &str) {
    let header = header.trim();
    let name = allele_name_of(header);
    if name.len() != identifier_of(header).len() {
        return (name, header);
    }
    match header.split_once(char::is_whitespace) {
        Some((name, rest)) => (name, rest.trim_start()),
        None => (header, ""),
    }
}

/// A name that stands for several sequences: the entries that have it,
/// in the order in which their records were read.
struct Conflict {
    name: String,
    entries: Vec<usize>,
}

/// The names that stand for more than one of the entries.
fn conflicts(entries: &[Entry]) -> Vec<Conflict> {
    let mut by_name: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (at, entry) in entries.iter().enumerate() {
        by_name.entry(entry.name.as_str()).or_default().push(at);
    }
    by_name
        .into_iter()
        .filter(|(_, entries)| entries.len() > 1)
        .map(|(name, mut holders)| {
            holders.sort_by_key(|at| entries[*at].place);
            Conflict {
                name: name.to_string(),
                entries: holders,
            }
        })
        .collect()
}

/// How many conflicts a message lists.
const LISTED: usize = 20;

/// The message that refuses names with several sequences.
fn refusal(found: &[Conflict], entries: &[Entry], prefixed: bool) -> Error {
    let mut lines: Vec<String> = found
        .iter()
        .take(LISTED)
        .map(|conflict| {
            let mut files: Vec<String> = Vec::new();
            for at in &conflict.entries {
                if !files.contains(&entries[*at].source) {
                    files.push(entries[*at].source.clone());
                }
            }
            match &files[..] {
                [one] => format!(
                    "  - {}: {} different sequences in {one}",
                    conflict.name,
                    conflict.entries.len()
                ),
                many => format!("  - {}: in {}", conflict.name, many.join(" and ")),
            }
        })
        .collect();
    if found.len() > LISTED {
        lines.push(format!("  - and {} more", found.len() - LISTED));
    }
    let way_out = if prefixed {
        "Rename the records so that every sequence has a name of its own, or give --prefer-last to keep of the records of one name only the last"
    } else {
        "Rename the records so that every sequence has a name of its own. Or give --prefer-last to keep of the records of one name only the last (a later file counts more), or --add-source-prefix to keep them all, each under the name of its file followed by its name"
    };
    Error::invalid(format!(
        "{} {} for different sequences, and a name must stand for one sequence: results are reported by name.\n{}\n{way_out}",
        found.len(),
        if found.len() == 1 {
            "name stands"
        } else {
            "names stand"
        },
        lines.join("\n")
    ))
}

/// Merge the inputs and write the result; returns the number of distinct
/// sequences. Output keeps first-seen order unless sorted by name.
pub fn run(params: &MergeParams) -> Result<usize> {
    let inputs: Vec<Input> = params
        .inputs
        .iter()
        .map(|input| Input::fasta(input, "FASTA file to merge").may_be_empty())
        .collect();
    inputs::check(&inputs)?;
    inputs::check_output(
        &params.output,
        &params
            .inputs
            .iter()
            .map(|p| p.as_path())
            .collect::<Vec<_>>(),
    )?;
    info!(
        "Merging {} FASTA files into {}",
        params.inputs.len(),
        params.output.display()
    );
    let cleanup = params.cleanup.as_deref().map(regex).transpose()?;
    let mut entries: Vec<Entry> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut total = 0usize;

    for (i, input) in params.inputs.iter().enumerate() {
        info!(
            "Processing file {}/{}: {}",
            i + 1,
            params.inputs.len(),
            input.display()
        );
        let source = input.display().to_string();
        let records = read_fasta(input)?;
        let count = records.len();
        let mut without_sequence = 0usize;
        // Records named by a field of their header, and the first of them.
        let mut by_field: (usize, Option<(String, String)>) = (0, None);
        for (number, record) in records.into_iter().enumerate() {
            let mut header = record_name(record.identifier(), record.comment());
            if let Some(regex) = cleanup.as_ref().filter(|r| is_match(r, &header)) {
                header = remove_matches(regex, &header).trim().to_string();
            }
            let (name, rest) = name_and_rest(&header);
            if name.len() != identifier_of(header.trim()).len() {
                by_field.0 += 1;
                by_field.1.get_or_insert_with(|| {
                    (identifier_of(header.trim()).to_string(), name.to_string())
                });
            }
            if name.is_empty() {
                return Err(Error::parse(
                    input,
                    format!(
                        "record {} has no name{}. Every sequence needs one, written after '>' (for example >IGHV1-69*01)",
                        number + 1,
                        if cleanup.is_some() {
                            " after --strip-pattern took its part away"
                        } else {
                            ""
                        }
                    ),
                ));
            }
            if record.sequence.is_empty() {
                without_sequence += 1;
                continue;
            }
            let name = if params.add_source_prefix {
                format!("{}_{name}", file_stem(input))
            } else {
                name.to_string()
            };
            let rest = rest.to_string();
            match index.get(&record.sequence) {
                Some(&slot) => {
                    let entry = &mut entries[slot];
                    if entry.duplicates.is_empty() {
                        entry
                            .duplicates
                            .push((entry.name.clone(), entry.source.clone()));
                    }
                    entry.duplicates.push((name.clone(), source.clone()));
                    if !params.prefer_first {
                        entry.name = name;
                        entry.rest = rest;
                        entry.source = source.clone();
                        entry.place = total;
                    }
                }
                None => {
                    index.insert(record.sequence.clone(), entries.len());
                    entries.push(Entry {
                        sequence: record.sequence,
                        name,
                        rest,
                        source: source.clone(),
                        place: total,
                        duplicates: Vec::new(),
                    });
                }
            }
            total += 1;
        }
        info!("  Loaded {count} sequences from {}", input.display());
        let first = by_field
            .1
            .as_ref()
            .map(|(word, name)| (word.as_str(), name.as_str()));
        if let Some(message) = named_by_field_message(input, by_field.0, count, first) {
            info!("  {message}");
        }
        if without_sequence > 0 {
            warn!(
                "{}: {without_sequence} record(s) have a name but no sequence and are left out",
                input.display()
            );
        }
    }
    info!("Total sequences processed: {total}");
    info!("Unique sequences found: {}", entries.len());
    let duplicates = total - entries.len();

    // A name must stand for one sequence.
    let found = conflicts(&entries);
    if !found.is_empty() {
        if params.prefer_first {
            return Err(refusal(&found, &entries, params.add_source_prefix));
        }
        let mut dropped = vec![false; entries.len()];
        for conflict in &found {
            let (last, earlier) = conflict
                .entries
                .split_last()
                .expect("a conflict has two entries or more");
            for at in earlier {
                dropped[*at] = true;
                warn!(
                    "The name {} stands for different sequences: the one of {} is kept, the one of {} is left out (--prefer-last)",
                    conflict.name,
                    file_name(&entries[*last].source),
                    file_name(&entries[*at].source)
                );
            }
        }
        let mut keep = dropped.iter().map(|dropped| !dropped);
        entries.retain(|_| keep.next().unwrap_or(true));
        info!(
            "Sequences left after the names with several sequences were settled: {}",
            entries.len()
        );
    }

    let mut order: Vec<usize> = (0..entries.len()).collect();
    if params.sort_by_name {
        info!("Sorting sequences by name");
        order.sort_by(|&a, &b| entries[a].name.cmp(&entries[b].name));
    }
    info!(
        "Writing {} unique sequences to {}",
        entries.len(),
        params.output.display()
    );
    let headers: Vec<String> = entries.iter().map(Entry::header).collect();
    write_fasta(
        &params.output,
        order
            .iter()
            .map(|&i| (headers[i].as_str(), entries[i].sequence.as_str())),
        Some(DEFAULT_LINE_WIDTH),
    )?;
    info!("Successfully merged FASTA files: {duplicates} duplicates removed");

    if entries.iter().any(|e| !e.duplicates.is_empty()) {
        info!("Duplicate sequences found:");
        for entry in entries.iter().filter(|e| !e.duplicates.is_empty()) {
            info!(
                "  Sequence with {} duplicates, written as {}:",
                entry.duplicates.len(),
                entry.name
            );
            for (name, source) in &entry.duplicates {
                info!("    - {name} (from {})", file_name(source));
            }
        }
    }
    Ok(entries.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_text_is_kept_once() {
        assert_eq!(record_name("A*01", ""), "A*01");
        assert_eq!(record_name("A*01", "functional"), "A*01 functional");
    }

    #[test]
    fn the_name_is_the_first_word_of_the_header() {
        assert_eq!(
            name_and_rest("A*01 functional, 2019"),
            ("A*01", "functional, 2019")
        );
        assert_eq!(name_and_rest("A*01\tx"), ("A*01", "x"));
        assert_eq!(name_and_rest("  A*01  "), ("A*01", ""));
        assert_eq!(name_and_rest(""), ("", ""));
    }

    fn entry(name: &str, sequence: &str, source: &str, place: usize) -> Entry {
        Entry {
            sequence: sequence.to_string(),
            name: name.to_string(),
            rest: String::new(),
            source: source.to_string(),
            place,
            duplicates: Vec::new(),
        }
    }

    #[test]
    fn a_name_with_two_sequences_is_a_conflict() {
        let entries = [
            entry("A*01", "ACGT", "one.fasta", 0),
            entry("B*01", "GGGG", "one.fasta", 1),
            entry("A*01", "ACGA", "two.fasta", 2),
        ];
        let found = conflicts(&entries);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].name, "A*01");
        assert_eq!(found[0].entries, [0, 2]);
        let said = refusal(&found, &entries, false).to_string();
        assert!(
            said.contains("1 name stands for different sequences"),
            "{said}"
        );
        assert!(
            said.contains("  - A*01: in one.fasta and two.fasta"),
            "{said}"
        );
        assert!(
            said.contains("--prefer-last") && said.contains("--add-source-prefix"),
            "{said}"
        );
        assert!(conflicts(&entries[..2]).is_empty());
    }
}
