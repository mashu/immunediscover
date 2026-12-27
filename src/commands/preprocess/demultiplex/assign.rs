//! Every read of a file given to the donor whose pair of indices it
//! carries, in the order of the file. A read without a name, or with the
//! name of a read given before it, is refused.

use std::path::Path;

use crate::commands::preprocess::pattern::Index;
use crate::commands::preprocess::wells::{well_of, Well};
use crate::error::{Error, Result};
use crate::io::reads::{for_each_read, for_each_read_while};
use crate::pairs::expected::name_of_pair;
use crate::seq::dna::reverse_complement;

use super::counts::Counts;
use super::fate::{Fate, Rule};
use super::given::Given;
use super::read_files::ReadFiles;

/// How many of the first reads without a pair of indices are also looked
/// at in the other direction.
const DIRECTION_SAMPLE: usize = 5_000;

/// A file of reads of the run, with the array index its reads carry.
pub(super) struct ReadsOfRun<'a> {
    pub(super) path: &'a Path,
    pub(super) array_index: Option<&'a Index>,
}

/// The first read of the run that is given to a donor under `name`, the
/// name of its pair if it was merged ([`name_of_pair`]): the place of its
/// file among `files` and its number in that file (from 1). The files are read again from their start, which is only done
/// when a name seems to be met a second time.
fn first_given_as(
    name: &str,
    files: &[ReadsOfRun<'_>],
    rule: &Rule<'_>,
) -> Result<Option<(usize, usize)>> {
    for (place, file) in files.iter().enumerate() {
        let mut number = 0usize;
        let mut found = None;
        for_each_read_while(file.path, |record| {
            number += 1;
            if name_of_pair(record.identifier()) == name {
                let fate = rule.fate_of(record, number, file.path, file.array_index)?;
                if matches!(fate, Fate::Given { .. }) {
                    found = Some(number);
                }
            }
            Ok(found.is_none())
        })?;
        if let Some(number) = found {
            return Ok(Some((place, number)));
        }
    }
    Ok(None)
}

/// What is said of read `number` of `path` when a read before it (read
/// `first_number` of `first`) was given to a donor under the same name.
fn two_reads_of_one_name(
    path: &Path,
    number: usize,
    name: &str,
    first: &Path,
    first_number: usize,
) -> Error {
    let earlier = if first == path {
        "this file".to_string()
    } else {
        first.display().to_string()
    };
    Error::parse(
        path,
        format!(
            "read {number} has the name {name}, and so has read {first_number} of {earlier}. Reads are told apart by their names: every read needs a name of its own, and the commands that read the table refuse two reads under one name (what `preprocess merge-pairs` adds at the end of a name does not tell two reads apart). What to do depends on what the two reads are. If the same reads were given twice (a file and its copy, the same pairs merged twice, or a file put together from the same reads twice), give them once. If they are reads of two libraries or two runs that were numbered alike, give the reads of each library names of their own, for example with the name of the library before the name of the read. If they are the two reads of a pair, merge the pairs first (`preprocess merge-pairs`) and give the merged reads"
        ),
    )
}

/// What is said of read `number` of `path` when it has no name.
fn read_without_a_name(path: &Path, number: usize) -> Error {
    Error::parse(
        path,
        format!(
            "read {number} has no name: nothing stands at the start of its name line. Reads are told apart by their names: give every read a name of its own"
        ),
    )
}

/// A read that was given to a donor.
pub(super) struct AssignedRead<'a> {
    pub(super) well: &'a Well,
    pub(super) name: &'a str,
    pub(super) sequence: &'a str,
    pub(super) expected_errors: Option<f64>,
}

/// Give every read of file `place` of `files` to the donor whose pair
/// of indices it carries, in the order of the file: the reads given to
/// a donor go to `given`, those without a pair of indices to their
/// file. Nothing of the reads is kept. Returns what became of the reads.
pub(super) fn demultiplex(
    files: &[ReadsOfRun<'_>],
    place: usize,
    rule: &Rule<'_>,
    read_files: &mut ReadFiles,
    given: &mut Given,
) -> Result<Counts> {
    let mut counts = Counts::default();
    let Some(file) = files.get(place) else {
        return Ok(counts);
    };
    let earlier_and_this = files.get(..=place).unwrap_or(files);
    for_each_read(file.path, |record| {
        counts.reads += 1;
        let sequence = record.sequence.as_str();
        let fate = rule.fate_of(record, counts.reads, file.path, file.array_index)?;
        let (well, expected_errors) = match fate {
            Fate::NoIndices => {
                counts.unassigned += 1;
                if counts.direction_sample < DIRECTION_SAMPLE {
                    counts.direction_sample += 1;
                    let turned = reverse_complement(sequence);
                    counts.other_direction += usize::from(turned.is_some_and(|turned| {
                        well_of(rule.wells, turned.as_bytes(), file.array_index).is_some()
                    }));
                }
                if let Some(unassigned) = read_files.unassigned.as_mut() {
                    unassigned.write(record)?;
                }
                return Ok(());
            }
            // A donor that was not asked for: its reads are counted, and
            // nothing of them is written anywhere.
            Fate::DonorLeftOut => {
                counts.left_out += 1;
                return Ok(());
            }
            Fate::TooShort => {
                counts.too_short += 1;
                return Ok(());
            }
            Fate::TooManyErrors => {
                counts.too_many_errors += 1;
                return Ok(());
            }
            Fate::Given {
                well,
                expected_errors,
            } => (well, expected_errors),
        };
        // The table tells its reads apart by their names: a read needs
        // one, and one that no read before it has.
        let name = record.identifier();
        if name.trim().is_empty() {
            return Err(read_without_a_name(file.path, counts.reads));
        }
        // One pair merged twice, with other settings, gives two reads that
        // differ in what merging wrote behind their name: it is one read.
        let of_pair = name_of_pair(name);
        if given.names.may_have_met(of_pair) {
            // Looked up in the files, to be sure and to say which read.
            let first = first_given_as(of_pair, earlier_and_this, rule)?
                .filter(|first| *first != (place, counts.reads));
            if let Some((first_place, first_number)) = first {
                let first = files.get(first_place).map_or(file.path, |file| file.path);
                return Err(two_reads_of_one_name(
                    file.path,
                    counts.reads,
                    of_pair,
                    first,
                    first_number,
                ));
            }
        }
        counts.assigned += 1;
        given.add(&AssignedRead {
            well,
            name,
            sequence,
            expected_errors,
        })?;
        if let Some(writers) = read_files.split.as_mut() {
            writers.write(&well.donor, record)?;
        }
        Ok(())
    })?;
    Ok(counts)
}
