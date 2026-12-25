//! `fasta merge`: merge FASTA files into one that can be used as a
//! database: every distinct sequence once, and every name for one
//! sequence.
//!
//! The files to merge are named first and the result last, as for every
//! command. All of them are FASTA files and their number is free, so
//! nothing in a file tells a result from a file to merge. What tells
//! them apart is the record of a run ([`crate::io::record`]): the result
//! is written over a file that is there only when the record beside it
//! says that `fasta merge` wrote it. A file to merge that was named last
//! by mistake (the database, a file of new alleles) is kept that way.
//!
//! The records are checked when they are read ([`records`]). The name of
//! a record is the name of its allele, as every command reads it; what
//! follows the name is carried along and decides nothing.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use super::records::{self, name_and_rest};
use crate::commands::table::common::{same_file, Pattern, LISTED};
use crate::error::{Error, Result};
use crate::io::fasta::note_names_by_field;
use crate::io::inputs::{self, Input};
use crate::io::record;
use crate::logging::counted;
use crate::{info, warn};

/// What `fasta merge` is asked for; an option is named in the field of
/// its name.
#[derive(Debug, Clone)]
pub struct MergeParams {
    /// The files to merge, in the order in which they were given.
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    /// What this pattern finds is taken out of the header lines before
    /// the names are read.
    pub strip_pattern: Option<String>,
    /// Keep the order in which the sequences first stand in the files
    /// instead of sorting by name.
    pub no_sort: bool,
    /// Of records that belong together the last counts: a sequence under
    /// several names takes the last name, and of the sequences of one
    /// name only the last is kept. Else the first name of a sequence
    /// counts, and a name with several sequences stops the command.
    pub prefer_last: bool,
    /// Put the name of its file before every name.
    pub add_source_prefix: bool,
}

/// One distinct sequence and where its name came from.
#[derive(Debug)]
struct Entry {
    sequence: String,
    /// The name of the allele.
    name: String,
    /// What follows the name in the header line.
    rest: String,
    /// The file the name came from, as it was given.
    source: String,
    /// The place of the record the name came from, among all records.
    place: usize,
    /// Every record that has the sequence, in the order in which they
    /// were read.
    read_as: Vec<ReadAs>,
}

/// A record of a sequence: its name, its file and its place among all
/// records.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ReadAs {
    name: String,
    source: String,
    place: usize,
}

/// What `--add-source-prefix` puts before the names of the file `path`:
/// the name of the file without `.gz` and without its ending, so
/// `novel.fasta` and `novel.fasta.gz` both give `novel`.
fn prefix_of(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    let unpacked = match name.strip_suffix(".gz") {
        Some(rest) if !rest.is_empty() => rest,
        _ => name.as_str(),
    };
    match unpacked.rsplit_once('.') {
        Some((before, _)) if !before.is_empty() => before.to_string(),
        _ => unpacked.to_string(),
    }
}

/// The prefix of every file, in the order of the files. Two different
/// files that would give the same prefix are refused: the prefix is
/// there to keep the names of the files apart.
fn prefixes_of(files: &[PathBuf]) -> Result<Vec<String>> {
    let mut given: Vec<(String, &Path)> = Vec::new();
    for file in files {
        let prefix = prefix_of(file);
        let earlier = given
            .iter()
            .find(|(other, path)| *other == prefix && !same_file(path, file));
        if let Some((_, earlier)) = earlier {
            return Err(Error::invalid(format!(
                "{} and {} would both give their names the prefix {prefix}_ (--add-source-prefix puts the name of the file, without its ending, before every name), and the names of the two files could not be told apart. Give one of the files another name, or merge without --add-source-prefix",
                earlier.display(),
                file.display()
            )));
        }
        given.push((prefix, file));
    }
    Ok(given.into_iter().map(|(prefix, _)| prefix).collect())
}

/// Whether `output` is a result of `fasta merge` as that run left it
/// ([`record::written_unchanged_by`]).
fn written_by_merge(output: &Path) -> bool {
    record::written_unchanged_by(output, &["fasta", "merge"])
}

/// Refuse a result that would be written over a file that no run of
/// `fasta merge` is known to have written ([`self`]).
fn check_not_a_file_to_merge(output: &Path) -> Result<()> {
    let ordinary_file = std::fs::metadata(output).is_ok_and(|found| found.is_file());
    if !ordinary_file || written_by_merge(output) {
        return Ok(());
    }
    Err(Error::Inputs {
        problems: vec![format!(
            "{} (output): this file is there already, and it is no result of `fasta merge` (no record of such a run stands beside it, {}): it would be written over. The result is named last, after the files to merge. If this file is one of the files to merge, name the result after it; if it is an earlier result, remove it first or choose another name",
            output.display(),
            record::record_of(output).display()
        )],
        misplaced: true,
    })
}

/// A name that stands for several sequences: for each of them its entry
/// and the file it has the name in, in the order in which the records
/// were read.
struct Conflict {
    name: String,
    holders: Vec<(usize, String)>,
}

/// The names that stand for more than one of the entries.
///
/// Asked are the names of all records, also those that are not written
/// because their sequence goes by an earlier name: the rows of a table
/// that were named with such a file would be taken for the sequence that
/// is written under the name. Where the last record counts
/// (`last_counts`), it is what decides what a name stands for, and only
/// the names that are written are asked.
fn conflicts(entries: &[Entry], last_counts: bool) -> Vec<Conflict> {
    // name => place of the record => entry and file
    let mut by_name: BTreeMap<&str, BTreeMap<usize, (usize, &str)>> = BTreeMap::new();
    for (at, entry) in entries.iter().enumerate() {
        let mut names: Vec<&str> = Vec::new();
        for record in &entry.read_as {
            let asked = !last_counts || record.place == entry.place;
            if asked && !names.contains(&record.name.as_str()) {
                names.push(&record.name);
                by_name
                    .entry(&record.name)
                    .or_default()
                    .insert(record.place, (at, &record.source));
            }
        }
    }
    by_name
        .into_iter()
        .filter(|(_, holders)| holders.len() > 1)
        .map(|(name, holders)| Conflict {
            name: name.to_string(),
            holders: holders
                .into_values()
                .map(|(at, source)| (at, source.to_string()))
                .collect(),
        })
        .collect()
}

/// The message that refuses names with several sequences.
fn refusal(found: &[Conflict], prefixed: bool) -> Error {
    let mut lines: Vec<String> = found
        .iter()
        .take(LISTED)
        .map(|conflict| {
            let mut files: Vec<&str> = Vec::new();
            for (_, source) in &conflict.holders {
                if !files.contains(&source.as_str()) {
                    files.push(source);
                }
            }
            match files.as_slice() {
                [one] => format!(
                    "  - {}: {} different sequences in {one}",
                    conflict.name,
                    conflict.holders.len()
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

/// The distinct sequences of the files, each under the name that counts.
struct Merged {
    entries: Vec<Entry>,
    /// Where the entry of a sequence stands.
    by_sequence: HashMap<String, usize>,
    /// How many records were read.
    records: usize,
}

impl Merged {
    fn new() -> Self {
        Merged {
            entries: Vec::new(),
            by_sequence: HashMap::new(),
            records: 0,
        }
    }

    /// Take the record `name`, `rest` and `sequence` of the file
    /// `source`. A sequence that was read before keeps its entry, and
    /// takes the new name when the last name counts.
    fn take(
        &mut self,
        name: String,
        rest: &str,
        sequence: String,
        source: &str,
        last_counts: bool,
    ) {
        let place = self.records;
        self.records += 1;
        let read_as = ReadAs {
            name: name.clone(),
            source: source.to_string(),
            place,
        };
        let known = self
            .by_sequence
            .get(&sequence)
            .and_then(|at| self.entries.get_mut(*at));
        match known {
            Some(entry) => {
                entry.read_as.push(read_as);
                if last_counts {
                    entry.name = name;
                    entry.rest = rest.to_string();
                    entry.source = source.to_string();
                    entry.place = place;
                }
            }
            None => {
                self.by_sequence
                    .insert(sequence.clone(), self.entries.len());
                self.entries.push(Entry {
                    sequence,
                    name,
                    rest: rest.to_string(),
                    source: source.to_string(),
                    place,
                    read_as: vec![read_as],
                });
            }
        }
    }
}

/// Merge the files and write the result; returns the number of
/// sequences that were written.
pub fn run(params: &MergeParams) -> Result<usize> {
    // Before anything else: a file to merge that was named last would
    // be the result, and written over.
    check_not_a_file_to_merge(&params.output)?;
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
    let strip = params
        .strip_pattern
        .as_deref()
        .map(Pattern::new)
        .transpose()?;
    let prefixes = match params.add_source_prefix {
        true => Some(prefixes_of(&params.inputs)?),
        false => None,
    };

    let mut merged = Merged::new();
    for (file, input) in params.inputs.iter().enumerate() {
        let source = input.display().to_string();
        let read = records::read(input)?;
        note_names_by_field(input, &read);
        if !read.is_empty() {
            info!("{source} has {}", counted(read.len(), "record", "records"));
        }
        let prefix = prefixes.as_ref().and_then(|prefixes| prefixes.get(file));
        for (number, record) in read.into_iter().enumerate() {
            let header = records::header(record.identifier(), record.comment());
            let header = match &strip {
                Some(pattern) => pattern
                    .removed_from(&header, &|| format!("{source}: record {}", number + 1))?
                    .trim()
                    .to_string(),
                None => header,
            };
            let (name, rest) = name_and_rest(&header);
            if name.is_empty() {
                return Err(Error::parse(
                    input,
                    format!(
                        "record {} has no name after --strip-pattern took its part away. Every sequence needs a name: write the pattern so that it leaves one",
                        number + 1
                    ),
                ));
            }
            let name = match prefix {
                Some(prefix) => format!("{prefix}_{name}"),
                None => name.to_string(),
            };
            merged.take(name, rest, record.sequence, &source, params.prefer_last);
        }
    }
    let Merged {
        mut entries,
        records,
        ..
    } = merged;
    let repeats = records - entries.len();
    info!(
        "{} {}",
        match records {
            1 => "1 record holds".to_string(),
            records => format!("{records} records hold"),
        },
        counted(entries.len(), "different sequence", "different sequences")
    );

    // A name must stand for one sequence.
    let found = conflicts(&entries, params.prefer_last);
    if !found.is_empty() {
        if !params.prefer_last {
            return Err(refusal(&found, params.add_source_prefix));
        }
        let mut left_out = vec![false; entries.len()];
        for conflict in &found {
            let Some(((_, kept), earlier)) = conflict.holders.split_last() else {
                continue;
            };
            for (at, source) in earlier {
                let Some(out) = left_out.get_mut(*at) else {
                    continue;
                };
                *out = true;
                warn!(
                    "The name {} stands for different sequences: the one of {kept} is kept, the one of {} is left out (--prefer-last)",
                    conflict.name,
                    source
                );
            }
        }
        let mut stays = left_out.iter().map(|out| !out);
        entries.retain(|_| stays.next().unwrap_or(true));
        info!(
            "{} left after the names with several sequences were settled",
            counted(entries.len(), "sequence is", "sequences are")
        );
    }

    if !params.no_sort {
        entries.sort_by(|a, b| a.name.cmp(&b.name));
    }
    let headers: Vec<String> = entries
        .iter()
        .map(|entry| records::header(&entry.name, &entry.rest))
        .collect();
    records::write(
        &params.output,
        headers
            .iter()
            .zip(&entries)
            .map(|(header, entry)| (header.as_str(), entry.sequence.as_str())),
    )?;
    if entries.is_empty() {
        warn!(
            "None of the files holds a sequence: {} is a FASTA file without sequences",
            params.output.display()
        );
    } else {
        info!(
            "{} written to {}, {}",
            counted(entries.len(), "sequence", "sequences"),
            params.output.display(),
            if params.no_sort {
                "in the order in which they first stand in the files"
            } else {
                "sorted by name"
            }
        );
    }

    if repeats > 0 {
        info!(
            "{} the sequence of an earlier record. Every sequence is written once, under the name of the {} record that has it:",
            match repeats {
                1 => "1 record repeats".to_string(),
                repeats => format!("{repeats} records repeat"),
            },
            if params.prefer_last { "last" } else { "first" }
        );
        for entry in entries.iter().filter(|entry| entry.read_as.len() > 1) {
            let read_as: Vec<String> = entry
                .read_as
                .iter()
                .map(|record| format!("{} (from {})", record.name, record.source))
                .collect();
            info!("  {} is written for {}", entry.name, read_as.join(", "));
        }
    }
    Ok(entries.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(name: &str, sequence: &str, source: &str, place: usize) -> Entry {
        Entry {
            sequence: sequence.to_string(),
            name: name.to_string(),
            rest: String::new(),
            source: source.to_string(),
            place,
            read_as: vec![read_as(name, source, place)],
        }
    }

    fn read_as(name: &str, source: &str, place: usize) -> ReadAs {
        ReadAs {
            name: name.to_string(),
            source: source.to_string(),
            place,
        }
    }

    fn holders(conflict: &Conflict) -> Vec<usize> {
        conflict.holders.iter().map(|(at, _)| *at).collect()
    }

    /// Of two sequences with the same four digits the second gets six in
    /// the run that finds both, and four in a run that finds it alone.
    /// The name with four digits then stands for the one in the first
    /// file and for the other in the second, though the second is written
    /// under its longer name. (The names that are not written were not
    /// asked, and rows of the second run were taken for the first
    /// sequence.)
    #[test]
    fn a_name_that_is_not_written_must_stand_for_one_sequence_too() {
        let mut long = entry("A*01_S123456", "GGGG", "one.fasta", 1);
        long.read_as.push(read_as("A*01_S1234", "two.fasta", 2));
        let entries = [entry("A*01_S1234", "ACGT", "one.fasta", 0), long];
        let found = conflicts(&entries, false);
        assert_eq!(found.len(), 1);
        assert_eq!(holders(&found[0]), [0, 1]);
        let said = refusal(&found, false).to_string();
        assert!(
            said.contains("  - A*01_S1234: in one.fasta and two.fasta"),
            "{said}"
        );
        // Where the last record of a name counts, the names that are
        // written decide.
        assert!(conflicts(&entries, true).is_empty());
        // One sequence twice under one name is no conflict.
        let mut twice = entry("A*01", "ACGT", "one.fasta", 0);
        twice.read_as.push(read_as("A*01", "two.fasta", 1));
        assert!(conflicts(&[twice], false).is_empty());
    }

    #[test]
    fn a_name_with_two_sequences_is_a_conflict() {
        let entries = [
            entry("A*01", "ACGT", "one.fasta", 0),
            entry("B*01", "GGGG", "one.fasta", 1),
            entry("A*01", "ACGA", "two.fasta", 2),
        ];
        let found = conflicts(&entries, false);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].name, "A*01");
        assert_eq!(holders(&found[0]), [0, 2]);
        let said = refusal(&found, false).to_string();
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
        assert!(conflicts(&entries[..2], false).is_empty());
    }

    /// The holders of a name are in the order in which their records
    /// were read, wherever their entries stand.
    #[test]
    fn the_last_holder_of_a_name_is_the_record_read_last() {
        let entries = [
            entry("A*01", "ACGT", "two.fasta", 5),
            entry("A*01", "ACGA", "one.fasta", 1),
        ];
        for last_counts in [false, true] {
            assert_eq!(holders(&conflicts(&entries, last_counts)[0]), [1, 0]);
        }
    }

    /// The prefix is the name of the file without what says how the file
    /// is written: `.gz`, and the ending before it.
    #[test]
    fn the_prefix_of_a_file_is_its_name_without_its_endings() {
        for (file, prefix) in [
            ("novel.fasta", "novel"),
            ("novel.fasta.gz", "novel"),
            ("plates/2024/novel.fa", "novel"),
            ("IGHV.v2.fasta", "IGHV.v2"),
            ("novel", "novel"),
            ("novel.gz", "novel"),
            (".hidden", ".hidden"),
            (".gz", ".gz"),
        ] {
            assert_eq!(prefix_of(Path::new(file)), prefix, "{file}");
        }
    }

    #[test]
    fn two_files_of_one_prefix_are_refused_with_their_names() {
        let files = |names: &[&str]| -> Vec<PathBuf> { names.iter().map(PathBuf::from).collect() };
        assert_eq!(
            prefixes_of(&files(&["a.fasta", "x/b.fasta.gz"])).unwrap(),
            ["a", "b"]
        );
        // The same file twice is one file.
        assert_eq!(
            prefixes_of(&files(&["a.fasta", "a.fasta"])).unwrap(),
            ["a", "a"]
        );
        for pair in [
            ["one/db.fasta", "two/db.fasta"],
            ["db.fasta", "db.fa"],
            ["db.fasta", "db.fasta.gz"],
        ] {
            let said = prefixes_of(&files(&pair)).unwrap_err().to_string();
            assert!(
                said.starts_with(&format!(
                    "{} and {} would both give their names the prefix db_",
                    pair[0], pair[1]
                )),
                "{said}"
            );
            assert!(
                said.contains("Give one of the files another name"),
                "{said}"
            );
        }
    }

    /// A sequence keeps its place; with `--prefer-last` it takes the name
    /// of the record that was read last.
    #[test]
    fn a_sequence_read_twice_is_one_entry() {
        for (last_counts, name, source) in [(false, "x1", "a.fasta"), (true, "y1", "b.fasta")] {
            let mut merged = Merged::new();
            merged.take(
                "x1".to_string(),
                "",
                "ACGT".to_string(),
                "a.fasta",
                last_counts,
            );
            merged.take(
                "x2".to_string(),
                "",
                "GGGG".to_string(),
                "a.fasta",
                last_counts,
            );
            merged.take(
                "y1".to_string(),
                "new",
                "ACGT".to_string(),
                "b.fasta",
                last_counts,
            );
            assert_eq!(merged.records, 3);
            assert_eq!(merged.entries.len(), 2);
            let first = &merged.entries[0];
            assert_eq!((first.name.as_str(), first.source.as_str()), (name, source));
            assert_eq!(first.rest, if last_counts { "new" } else { "" });
            assert_eq!(
                first.read_as,
                [read_as("x1", "a.fasta", 0), read_as("y1", "b.fasta", 2)]
            );
            assert_eq!(merged.entries[1].read_as, [read_as("x2", "a.fasta", 1)]);
        }
    }

    /// A file that is there is written over only when the record beside
    /// it says that `fasta merge` wrote it; a name that no file has is
    /// free.
    #[test]
    fn only_a_result_of_fasta_merge_is_written_over() {
        let dir = tempfile::tempdir().unwrap();
        let novel = dir.path().join("novel.fasta");
        assert!(check_not_a_file_to_merge(&novel).is_ok());
        std::fs::write(&novel, ">x\nACGT\n").unwrap();
        let refused = |path: &Path| {
            let said = check_not_a_file_to_merge(path).unwrap_err();
            assert!(said.is_misplaced_input());
            said.to_string()
        };
        let said = refused(&novel);
        assert!(
            said.contains("novel.fasta (output): this file is there already, and it is no result of `fasta merge`"),
            "{said}"
        );
        assert!(
            said.contains("The result is named last, after the files to merge"),
            "{said}"
        );
        // The record of another command, and a record that names no
        // command, say nothing of `fasta merge`.
        let record = record::record_of(&novel);
        for content in [
            "what\tvalue\tmd5\tbytes\ncommand\ttable to-fasta novel.tsv.gz novel.fasta\t\t\n",
            "what\tvalue\n",
            "not a table at all\tx\n\n",
        ] {
            std::fs::write(&record, content).unwrap();
            refused(&novel);
        }
        // A record of `fasta merge` that lists the file with the bytes it
        // holds now.
        let (md5, bytes) = record::md5_of(&novel).unwrap();
        let named = novel.to_str().unwrap();
        let of_merge = |md5: &str| {
            format!(
                "what\tvalue\tmd5\tbytes\nprogram\timmunediscover\t\t\ncommand\tfasta merge a.fasta {named}\t\t\nwrote\t{named}\t{md5}\t{bytes}\n"
            )
        };
        std::fs::write(&record, of_merge(&md5)).unwrap();
        assert!(check_not_a_file_to_merge(&novel).is_ok());
        // The file was changed since `fasta merge` wrote it.
        std::fs::write(&record, of_merge("0123456789abcdef0123456789abcdef")).unwrap();
        refused(&novel);
    }
}
