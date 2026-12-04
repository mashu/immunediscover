//! `table exclude`: drop rows whose sequence contains, or is contained in,
//! a sequence of a FASTA file, and say for each whether the names agree.

use std::collections::HashSet;
use std::path::Path;

use memchr::memmem;

use super::common::save_gz;
use crate::error::{Error, Result};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::tsv::read_tsv;
use crate::seq::load_database;

pub fn run(
    input: &Path,
    output: &Path,
    fasta: &Path,
    name_column: &str,
    sequence_column: &str,
) -> Result<()> {
    inputs::check(&[
        Input::table(input, "table")
            .columns(&[name_column, sequence_column])
            .may_be_empty(),
        Input::fasta(fasta, "sequences to exclude").may_be_empty(),
    ])?;
    info!("Exclude");
    let db = load_database(fasta)?;
    let table = read_tsv(input)?;
    let names: Vec<String> = table
        .column(name_column)?
        .iter()
        .map(|v| v.julia_string())
        .collect();
    let sequences: Vec<String> = table
        .column(sequence_column)?
        .iter()
        .map(|v| {
            if v.is_missing() {
                Err(Error::invalid(format!(
                    "Column '{sequence_column}' has an empty value"
                )))
            } else {
                Ok(v.julia_string())
            }
        })
        .collect::<Result<_>>()?;

    let first_word = |name: &str| name.split_whitespace().next().unwrap_or("").to_string();
    let fasta_names: HashSet<String> = db.iter().map(|allele| first_word(&allele.name)).collect();

    // Every distinct name and sequence of the table is judged once, in the
    // order of the table.
    let mut judged: HashSet<(&str, &str)> = HashSet::new();
    let mut discard: HashSet<&str> = HashSet::new();
    let (mut same_name, mut other_name, mut name_only) = (0usize, 0usize, 0usize);
    for (name, sequence) in names.iter().zip(&sequences) {
        if !judged.insert((name.as_str(), sequence.as_str())) {
            continue;
        }
        let found: Vec<(&str, &str)> = db
            .iter()
            .filter_map(|allele| {
                let how = if allele.sequence == *sequence {
                    "the same as"
                } else if memmem::find(allele.sequence.as_bytes(), sequence.as_bytes()).is_some() {
                    "part of"
                } else if memmem::find(sequence.as_bytes(), allele.sequence.as_bytes()).is_some() {
                    "longer than, and holds,"
                } else {
                    return None;
                };
                Some((how, allele.name.as_str()))
            })
            .collect();
        if found.is_empty() {
            if fasta_names.contains(&first_word(name)) {
                name_only += 1;
                info!("Kept {name}: the FASTA file has this name, but with another sequence");
            }
            continue;
        }
        discard.insert(sequence);
        let by_name = found
            .iter()
            .any(|(_, known)| first_word(known) == first_word(name));
        if by_name {
            same_name += 1;
        } else {
            other_name += 1;
        }
        for (how, known) in &found {
            let names_agree = if first_word(known) == first_word(name) {
                "the names agree"
            } else {
                "the names differ"
            };
            info!("Removed {name}: its sequence is {how} {known} ({names_agree})");
        }
    }
    let keep: Vec<bool> = sequences
        .iter()
        .map(|s| !discard.contains(s.as_str()))
        .collect();
    let removed = keep.iter().filter(|kept| !**kept).count();
    info!(
        "{removed} of {} rows removed: {} sequences found in the FASTA file, {same_name} under the same name and {other_name} under another name",
        keep.len(),
        same_name + other_name
    );
    if name_only > 0 {
        info!(
            "Sequences kept although the FASTA file has their name, with another sequence: {name_only}"
        );
    }
    save_gz(output, &table.filter(&keep))?;
    Ok(())
}
