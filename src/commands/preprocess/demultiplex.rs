//! `preprocess demultiplex`: assign reads to plate wells and donors by
//! their forward and reverse index sequences.
//!
//! The table of the reads is written while the reads are read. Of the
//! reads that are given to donors the command keeps counts per well and
//! a sum of every name: the table never gives one name to two reads,
//! because the commands that read it tell the reads apart by their
//! names.

use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

use fancy_regex::Regex;

use super::array_index::{self, file_name, Requested};
use super::pattern::Index;
use super::wells::{well_of, wells_of, Well};
use super::{check_qualities, percent, same_file};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::io::compress;
use crate::io::fastq::FastqRecord;
use crate::io::index_sheet::{
    read_sheet, rows_turned_round, turned_round, SheetRow, INDEX_COLUMNS,
};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::reads::{for_each_read, for_each_read_while, write_read};
use crate::io::record;
use crate::io::tsv::{write_tsv, BlockedTable};
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::pairs::expected::{annotation_of, count_in, expected_errors, DECIMALS};
use crate::seq::demux::MetNames;
use crate::seq::dna::reverse_complement;
use crate::{info, warn};

/// Parameters of the demultiplex command.
#[derive(Debug, Clone)]
pub struct DemultiplexParams {
    /// The reads of the plate, one read per fragment: FASTQ, or FASTA
    /// when the qualities were not kept.
    pub reads: PathBuf,
    /// Further files of reads of the same plate, read after `reads` with
    /// the same index sheet. All reads go into the one table.
    pub more_reads: Vec<PathBuf>,
    pub indices: PathBuf,
    pub output: PathBuf,
    /// Reads shorter than this are dropped.
    pub min_length: usize,
    /// Also write one file of reads per donor next to the input.
    pub split: bool,
    /// The array index before the forward index of a well: none, the
    /// one given, or the one found out from the reads.
    pub array_index: Requested,
    /// Keep only donors in whose name this pattern is found.
    pub case_pattern: Option<Regex>,
    /// Write the reads that carry no pair of indices of the sheet to a
    /// file next to the output.
    pub save_unassigned: bool,
    /// Leave out reads with more expected errors than this.
    pub max_expected_errors: Option<f64>,
}

/// The files a run writes, all named after the OUTPUT it is given.
///
/// The table of the reads is always compressed, so OUTPUT with and
/// without `.gz` name the same table, and they name the same files
/// beside it: every name here is built from OUTPUT without that ending
/// (`demux.tsv.wells.tsv` for `demux.tsv` and for `demux.tsv.gz`).
/// Nothing else in the command makes up the name of a file it writes
/// next to the output.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Written {
    /// The name of the result: OUTPUT without `.gz`. The record of the
    /// run is named after it (`demux.tsv.run.tsv`) and lists the files
    /// whose names begin with it, all of those named here.
    pub result: PathBuf,
    /// The table of the reads: OUTPUT, ending in `.gz`.
    pub table: PathBuf,
    /// Where the blocks of the table start: the table followed by `.gzi`.
    pub table_index: PathBuf,
    /// `.wells.tsv`: the reads of every well.
    pub wells: PathBuf,
    /// `.reads.tsv`: what became of the reads.
    pub outcomes: PathBuf,
    /// `.array-indices.tsv`: what the detection of the array index found.
    pub array_indices: PathBuf,
    /// `.unassigned.fastq.gz` and `.unassigned.fasta.gz`: the reads
    /// without a pair of indices, with and without qualities.
    unassigned: [PathBuf; 2],
}

impl Written {
    pub fn of(output: &Path) -> Self {
        let table = always_gz(output);
        let named = match table.extension() {
            Some(ending) if ending == "gz" => table.with_extension(""),
            _ => table.clone(),
        };
        let beside = |ending: &str| {
            let mut name = named.clone().into_os_string();
            name.push(ending);
            PathBuf::from(name)
        };
        Written {
            result: named.clone(),
            table_index: BlockedTable::index_path(&table),
            wells: beside(".wells.tsv"),
            outcomes: beside(".reads.tsv"),
            array_indices: beside(".array-indices.tsv"),
            unassigned: [
                beside(".unassigned.fastq.gz"),
                beside(".unassigned.fasta.gz"),
            ],
            table,
        }
    }

    /// Where the reads without a pair of indices are written: as FASTQ,
    /// or as FASTA for reads without qualities.
    pub fn unassigned(&self, with_qualities: bool) -> &Path {
        let [fastq, fasta] = &self.unassigned;
        if with_qualities {
            fastq
        } else {
            fasta
        }
    }

    /// The table of the reads and its index.
    fn of_the_table(&self) -> [&Path; 2] {
        [&self.table, &self.table_index]
    }

    /// The files beside the table. Those of an earlier run are removed
    /// when a run begins to write, whether it writes such a file or not.
    fn beside_the_table(&self) -> [&Path; 5] {
        let [fastq, fasta] = &self.unassigned;
        [
            &self.wells,
            &self.outcomes,
            &self.array_indices,
            fastq,
            fasta,
        ]
    }

    /// Refuse the names when one of them is a file the run reads, which
    /// would be removed or written over, or the log of the run.
    fn check(&self, inputs: &[&Path]) -> Result<()> {
        let all = self
            .of_the_table()
            .into_iter()
            .chain(self.beside_the_table());
        for path in all {
            record::not_the_log(path)?;
            if inputs.iter().any(|input| same_file(input, path)) {
                return Err(Error::Inputs {
                    problems: vec![format!(
                        "{} (output): the command writes a file of this name, and it is also a file the command reads, which would be lost. Choose another name for OUTPUT",
                        path.display()
                    )],
                    misplaced: false,
                });
            }
        }
        Ok(())
    }

    /// Remove what an earlier run wrote beside the table. It would not
    /// belong to the result that is about to be written, whether this
    /// run writes such a file or not, and a run that stops would leave
    /// it beside nothing.
    fn remove_earlier_side_files(&self) -> Result<()> {
        for earlier in self.beside_the_table() {
            match std::fs::remove_file(earlier) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => return Err(Error::io(earlier, e)),
            }
        }
        Ok(())
    }
}

/// The expected number of errors of a read: from its qualities, or, for
/// a read without qualities, from `ee=` in its name (as `preprocess
/// merge-pairs` writes it). Either way it is the number counted to
/// [`DECIMALS`] decimal places ([`crate::pairs::expected`]).
fn expected_errors_of(record: &FastqRecord, number: usize, path: &Path) -> Result<Option<f64>> {
    if record.quality.is_empty() {
        return Ok(annotation_of(record.identifier()));
    }
    check_qualities(record, number, path)?;
    Ok(Some(expected_errors(record.quality.as_bytes())))
}

/// How many of the first reads without a pair of indices are also looked
/// at in the other direction.
const DIRECTION_SAMPLE: usize = 5_000;

/// What became of the reads of the run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts {
    /// Reads in the file.
    pub reads: usize,
    /// Reads given to a donor: the rows of the table.
    pub assigned: usize,
    /// Reads that carry the pair of indices of a donor that was not asked
    /// for (`--case-pattern`).
    pub left_out: usize,
    /// Reads that carry a pair of indices but are shorter than asked for.
    pub too_short: usize,
    /// Reads that carry a pair of indices and are long enough, but have
    /// more expected errors than asked for.
    pub too_many_errors: usize,
    /// Reads that carry no pair of indices of the sheet.
    pub unassigned: usize,
    /// Of the first unassigned reads, how many were looked at in the
    /// other direction, and how many carry a pair of indices there.
    pub direction_sample: usize,
    pub other_direction: usize,
}

/// The outcome of a read whose donor `--case-pattern` leaves out.
pub const DONOR_LEFT_OUT: &str = "donor left out";

impl Counts {
    /// What became of the reads, as a table: `outcome`, `reads`, `share`.
    /// The reads given to a donor first, then every reason that
    /// occurred.
    pub fn outcomes_table(&self) -> Result<Frame> {
        let mut rows = vec![("given to a donor", self.assigned)];
        for (reason, count) in [
            (DONOR_LEFT_OUT, self.left_out),
            ("too short", self.too_short),
            ("too many expected errors", self.too_many_errors),
            ("no pair of indices", self.unassigned),
        ] {
            if count > 0 {
                rows.push((reason, count));
            }
        }
        Frame::from_columns([
            (
                "outcome",
                Column::from_strings(rows.iter().map(|(outcome, _)| *outcome)),
            ),
            (
                "reads",
                Column::from_ints(rows.iter().map(|(_, reads)| *reads as i64)),
            ),
            (
                "share",
                Column::from_floats(
                    rows.iter().map(|(_, reads)| {
                        round_digits(*reads as f64 / self.reads.max(1) as f64, 4)
                    }),
                ),
            ),
        ])
    }

    /// Count the reads of a further file with these.
    fn add(&mut self, other: &Counts) {
        self.reads += other.reads;
        self.assigned += other.assigned;
        self.left_out += other.left_out;
        self.too_short += other.too_short;
        self.too_many_errors += other.too_many_errors;
        self.unassigned += other.unassigned;
        self.direction_sample += other.direction_sample;
        self.other_direction += other.other_direction;
    }
}

/// Write a read as it was read, in the layout of its file.
fn write_record(
    out: &mut compress::Output,
    path: &Path,
    record: &FastqRecord,
    with_qualities: bool,
) -> Result<()> {
    write_read(
        out,
        &record.description,
        record.sequence.as_bytes(),
        with_qualities.then_some(record.quality.as_bytes()),
    )
    .map_err(|e| Error::io(path, e))
}

/// Writer of the reads without a pair of indices; the file is only made
/// when there is such a read.
struct UnassignedWriter {
    path: PathBuf,
    with_qualities: bool,
    writer: Option<compress::Output>,
}

impl UnassignedWriter {
    fn new(written: &Written, with_qualities: bool) -> Self {
        UnassignedWriter {
            path: written.unassigned(with_qualities).to_path_buf(),
            with_qualities,
            writer: None,
        }
    }

    fn write(&mut self, record: &FastqRecord) -> Result<()> {
        let writer = match &mut self.writer {
            Some(writer) => writer,
            empty => empty.insert(compress::create(&self.path, true)?),
        };
        write_record(writer, &self.path, record, self.with_qualities)
    }

    fn finish(self) -> Result<()> {
        match self.writer {
            Some(writer) => writer.finish(),
            None => Ok(()),
        }
    }
}

/// Lazily opened per-donor writers of reads, in the layout of the input:
/// FASTQ, or FASTA when the reads have no qualities.
struct SplitWriters {
    directory: PathBuf,
    with_qualities: bool,
    writers: HashMap<String, (PathBuf, compress::Output)>,
}

/// The folder of the files per donor: the name of the first file of reads
/// followed by `_split`.
pub fn split_folder(reads: &Path) -> PathBuf {
    let mut directory = reads.as_os_str().to_os_string();
    directory.push("_split");
    PathBuf::from(directory)
}

/// The endings of the files per donor: with and without qualities.
const SPLIT_ENDINGS: [&str; 2] = ["fastq", "fasta"];

/// Why the name of a donor cannot be the name of a file, if it cannot.
fn not_a_file_name(case: &str) -> Option<&'static str> {
    if case == "." || case == ".." {
        Some("it is the name of a folder")
    } else if case.contains(['/', '\\']) {
        Some("it holds a slash")
    } else if case.contains('\0') {
        Some("it holds a character that no file name can hold")
    } else {
        None
    }
}

impl SplitWriters {
    /// The files per donor of an earlier run are removed first: with
    /// another index sheet they would be of other donors, and would lie
    /// among the files of this run as if they belonged to it.
    fn new(reads: &Path, with_qualities: bool) -> Result<Self> {
        let directory = split_folder(reads);
        let mut removed = 0usize;
        for entry in std::fs::read_dir(&directory)
            .into_iter()
            .flatten()
            .flatten()
        {
            let path = entry.path();
            let ours = path.is_file()
                && path
                    .extension()
                    .and_then(|ending| ending.to_str())
                    .is_some_and(|ending| SPLIT_ENDINGS.contains(&ending));
            if ours {
                std::fs::remove_file(&path).map_err(|e| Error::io(&path, e))?;
                removed += 1;
            }
        }
        if removed > 0 {
            info!(
                "Removed {removed} file(s) of reads of an earlier run from {}",
                directory.display()
            );
        }
        Ok(SplitWriters {
            directory,
            with_qualities,
            writers: HashMap::new(),
        })
    }

    fn write(&mut self, case: &str, record: &FastqRecord) -> Result<()> {
        let (path, writer) = match self.writers.entry(case.to_string()) {
            Entry::Occupied(open) => open.into_mut(),
            Entry::Vacant(new) => {
                std::fs::create_dir_all(&self.directory)
                    .map_err(|e| Error::io(&self.directory, e))?;
                let [fastq, fasta] = SPLIT_ENDINGS;
                let ending = if self.with_qualities { fastq } else { fasta };
                let path = self.directory.join(format!("{case}.{ending}"));
                let writer = compress::create(&path, false)?;
                new.insert((path, writer))
            }
        };
        write_record(writer, path, record, self.with_qualities)
    }

    fn finish(self) -> Result<()> {
        self.writers
            .into_values()
            .try_for_each(|(_, writer)| writer.finish())
    }
}

/// Where reads are written beside the table: those without a pair of
/// indices, and, when asked for, the reads of every donor. One set for
/// all files of reads of a run.
struct ReadFiles {
    unassigned: Option<UnassignedWriter>,
    split: Option<SplitWriters>,
}

impl ReadFiles {
    /// `reads` is the first file of reads: the files per donor are
    /// written next to it, and `with_qualities` says whether its reads
    /// have qualities. What an earlier run wrote to these places is
    /// removed, whether this run writes there or not.
    fn new(
        reads: &Path,
        with_qualities: bool,
        split: bool,
        save_unassigned: bool,
        written: &Written,
    ) -> Result<Self> {
        written.remove_earlier_side_files()?;
        Ok(ReadFiles {
            unassigned: save_unassigned.then(|| UnassignedWriter::new(written, with_qualities)),
            split: if split {
                Some(SplitWriters::new(reads, with_qualities)?)
            } else {
                None
            },
        })
    }

    fn finish(self) -> Result<()> {
        if let Some(writers) = self.split {
            writers.finish()?;
        }
        if let Some(unassigned) = self.unassigned {
            unassigned.finish()?;
        }
        Ok(())
    }
}

/// What decides what becomes of a read: the wells of the sheet and the
/// limits of the run.
struct Rule<'a> {
    wells: &'a [Well],
    min_length: usize,
    max_expected_errors: Option<f64>,
}

/// What becomes of a read, in the order in which it is decided.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Fate<'a> {
    /// The read carries no pair of indices of the sheet.
    NoIndices,
    /// It carries the pair of a donor that was not asked for
    /// (`--case-pattern`).
    DonorLeftOut,
    /// It is shorter than asked for (`--min-length`).
    TooShort,
    /// It has more expected errors than asked for
    /// (`--max-expected-errors`).
    TooManyErrors,
    /// It is given to the donor of this well; with its expected errors,
    /// where they are known.
    Given {
        well: &'a Well,
        expected_errors: Option<f64>,
    },
}

impl<'a> Rule<'a> {
    /// What becomes of `record`, read `number` of the file `path`, whose
    /// reads carry `array_index` before the forward index of their well
    /// (or none).
    fn fate_of(
        &self,
        record: &FastqRecord,
        number: usize,
        path: &Path,
        array_index: Option<&Index>,
    ) -> Result<Fate<'a>> {
        let Some(well) = well_of(self.wells, record.sequence.as_bytes(), array_index) else {
            return Ok(Fate::NoIndices);
        };
        if !well.kept {
            return Ok(Fate::DonorLeftOut);
        }
        if record.sequence.len() < self.min_length {
            return Ok(Fate::TooShort);
        }
        let expected_errors = expected_errors_of(record, number, path)?;
        if let Some(limit) = self.max_expected_errors {
            let Some(expected) = expected_errors else {
                return Err(Error::parse(
                    path,
                    format!(
                        "read {number}: --max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name. Give the reads with their qualities (FASTQ), or merge them with `preprocess merge-pairs` without --plain-names"
                    ),
                ));
            };
            if expected > limit {
                return Ok(Fate::TooManyErrors);
            }
        }
        Ok(Fate::Given {
            well,
            expected_errors,
        })
    }
}

/// A file of reads of the run, with the array index its reads carry.
struct ReadsOfRun<'a> {
    path: &'a Path,
    array_index: Option<&'a Index>,
}

/// The first read of the run that is given to a donor under `name`: the
/// place of its file among `files` and its number in that file (from
/// 1). The files are read again from their start, which is only done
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
            if record.identifier() == name {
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
            "read {number} has the name {name}, and so has read {first_number} of {earlier}. Reads are told apart by their names: every read needs a name of its own, and the commands that read the table refuse two reads under one name. What to do depends on what the two reads are. If the same reads were given twice (a file and its copy, or a file put together from the same reads twice), give them once. If they are reads of two libraries or two runs that were numbered alike, give the reads of each library names of their own, for example with the name of the library before the name of the read. If they are the two reads of a pair, merge the pairs first (`preprocess merge-pairs`) and give the merged reads"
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
struct AssignedRead<'a> {
    well: &'a Well,
    name: &'a str,
    sequence: &'a str,
    expected_errors: Option<f64>,
}

/// What is kept of the reads of a well: counts and sums, nothing of a
/// single read. How long the reads are, how sure they are, and, for
/// merged reads whose names say so, how their two reads lay on each
/// other.
#[derive(Debug, Clone, PartialEq, Eq)]
struct OfWell {
    /// The donor and the two indices of the row of the sheet.
    case: String,
    forward_index: String,
    reverse_index: String,
    /// The reads, the sum of their lengths and the sum of the squares
    /// of their lengths.
    reads: usize,
    length: u128,
    length_squared: u128,
    /// The reads that have expected errors, by that number in units of
    /// its last decimal place ([`DECIMALS`]).
    by_expected_errors: BTreeMap<u64, usize>,
    /// Reads whose names give an overlap and a number of differing
    /// bases; the sums of both; and the reads that differed at all.
    merged: usize,
    overlap: usize,
    differences: usize,
    differing: usize,
}

/// A number of expected errors in units of its last decimal place.
fn in_units(expected_errors: f64) -> u64 {
    (expected_errors * 10f64.powi(DECIMALS as i32)).round() as u64
}

impl OfWell {
    fn new(well: &Well) -> Self {
        OfWell {
            case: well.case.clone(),
            forward_index: well.forward.text(),
            reverse_index: well.reverse.text(),
            reads: 0,
            length: 0,
            length_squared: 0,
            by_expected_errors: BTreeMap::new(),
            merged: 0,
            overlap: 0,
            differences: 0,
            differing: 0,
        }
    }

    fn add(&mut self, read: &AssignedRead<'_>) {
        let length = read.sequence.len() as u128;
        self.reads += 1;
        self.length += length;
        self.length_squared += length * length;
        if let Some(expected) = read.expected_errors {
            *self
                .by_expected_errors
                .entry(in_units(expected))
                .or_default() += 1;
        }
        // For a merged read whose name says so: the bases its two reads
        // shared, and those on which they differed.
        if let (Some(overlap), Some(differences)) = (
            count_in(read.name, "overlap"),
            count_in(read.name, "differences"),
        ) {
            self.merged += 1;
            self.overlap += overlap;
            self.differences += differences;
            self.differing += usize::from(differences > 0);
        }
    }

    /// The mean length of the reads.
    fn mean_length(&self) -> Option<f64> {
        (self.reads > 0).then(|| self.length as f64 / self.reads as f64)
    }

    /// The standard deviation of the lengths of the reads, as that of a
    /// sample (with `n - 1`); not known for fewer than two reads.
    fn std_length(&self) -> Option<f64> {
        let reads = self.reads as u128;
        // n times the sum of the squared distances from the mean, in
        // whole numbers.
        let spread = (reads * self.length_squared).checked_sub(self.length * self.length)?;
        (reads > 1).then(|| (spread as f64 / (reads * (reads - 1)) as f64).sqrt())
    }

    /// The median of the expected errors of the reads that have them:
    /// the middle value, or the mean of the two middle values of an
    /// even number of reads.
    fn median_expected_errors(&self) -> Option<f64> {
        let reads: usize = self.by_expected_errors.values().sum();
        // The two middle reads in the order of their values, from 0;
        // one and the same read for an odd number.
        let (lower, upper) = (reads.checked_sub(1)? / 2, reads / 2);
        let mut seen = 0usize;
        let mut middle = [None, None];
        for (units, count) in &self.by_expected_errors {
            let reached = seen + count;
            for (wanted, found) in [lower, upper].into_iter().zip(&mut middle) {
                if found.is_none() && wanted < reached {
                    *found = Some(*units);
                }
            }
            seen = reached;
        }
        let [Some(lower), Some(upper)] = middle else {
            return None;
        };
        Some((lower + upper) as f64 / (2.0 * 10f64.powi(DECIMALS as i32)))
    }
}

/// The columns of the table of wells.
pub const WELL_COLUMNS: [&str; 11] = [
    "well",
    "case",
    "forward_index",
    "reverse_index",
    "count",
    "mean_length",
    "std_length",
    "expected_errors_median",
    "overlap_mean",
    "overlap_differences_mean",
    "reads_with_overlap_differences",
];

/// The wells that were given reads, sorted by well ([`WELL_COLUMNS`]):
/// `well`, the donor (`case`) and the two indices of its row of the
/// sheet, then `count`, `mean_length` and `std_length` of its reads,
/// the median of their expected errors, and for merged reads the mean
/// overlap of their two reads, the mean number of bases on which they
/// differed and the reads that differed at one base or more. What is
/// not known of the reads of a well is empty: the deviation of the
/// length of a single read, the expected errors of reads without
/// qualities. A run that gave no read to a donor has the columns and
/// no rows.
fn well_statistics(of_wells: &BTreeMap<usize, OfWell>) -> Result<Frame> {
    let wells = || of_wells.values();
    let per_merged = |sum: &dyn Fn(&OfWell) -> usize| {
        Column::Float(
            wells()
                .map(|of| {
                    (of.merged > 0).then(|| round_digits(sum(of) as f64 / of.merged as f64, 2))
                })
                .collect(),
        )
    };
    let table = Frame::from_columns([
        (
            "well",
            Column::from_ints(of_wells.keys().map(|well| *well as i64)),
        ),
        (
            "case",
            Column::from_strings(wells().map(|of| of.case.as_str())),
        ),
        (
            "forward_index",
            Column::from_strings(wells().map(|of| of.forward_index.as_str())),
        ),
        (
            "reverse_index",
            Column::from_strings(wells().map(|of| of.reverse_index.as_str())),
        ),
        (
            "count",
            Column::from_ints(wells().map(|of| of.reads as i64)),
        ),
        (
            "mean_length",
            Column::Float(
                wells()
                    .map(|of| of.mean_length().map(|mean| round_digits(mean, 1)))
                    .collect(),
            ),
        ),
        (
            "std_length",
            Column::Float(
                wells()
                    .map(|of| of.std_length().map(|deviation| round_digits(deviation, 1)))
                    .collect(),
            ),
        ),
        (
            "expected_errors_median",
            Column::Float(wells().map(OfWell::median_expected_errors).collect()),
        ),
        ("overlap_mean", per_merged(&|of| of.overlap)),
        ("overlap_differences_mean", per_merged(&|of| of.differences)),
        (
            "reads_with_overlap_differences",
            Column::Int(
                wells()
                    .map(|of| (of.merged > 0).then_some(of.differing as i64))
                    .collect(),
            ),
        ),
    ])?;
    debug_assert_eq!(table.names(), WELL_COLUMNS);
    Ok(table)
}

/// How many reads are gathered before they are written.
const PIECE: usize = 50_000;

/// Reads gathered to be written together.
#[derive(Default)]
struct Piece {
    wells: Vec<i64>,
    cases: Vec<String>,
    names: Vec<String>,
    sequences: Vec<String>,
    errors: Vec<Option<f64>>,
}

impl Piece {
    fn len(&self) -> usize {
        self.wells.len()
    }

    fn push(&mut self, read: &AssignedRead<'_>) {
        self.wells.push(read.well.number as i64);
        self.cases.push(read.well.case.clone());
        self.names.push(read.name.to_string());
        self.sequences.push(read.sequence.to_string());
        self.errors.push(read.expected_errors);
    }

    /// The rows of the reads table: `well`, `case`, `name`,
    /// `genomic_sequence`, `expected_errors`.
    fn into_frame(self) -> Result<Frame> {
        Frame::from_columns([
            ("well", Column::from_ints(self.wells)),
            ("case", Column::from_strings(self.cases)),
            ("name", Column::from_strings(self.names)),
            ("genomic_sequence", Column::from_strings(self.sequences)),
            ("expected_errors", Column::Float(self.errors)),
        ])
    }
}

/// What is made of the reads that are given to donors: the table,
/// written a piece at a time, and what the report says of the wells and
/// the donors. Of a single read only a sum of its name stays
/// ([`MetNames`]).
struct Given {
    table: BlockedTable,
    piece: Piece,
    names: MetNames,
    of_wells: BTreeMap<usize, OfWell>,
    /// Reads per donor, in the order in which the donors first occur.
    per_case: Vec<(String, usize)>,
    case_at: HashMap<String, usize>,
}

impl Given {
    fn new(table: &Path) -> Result<Self> {
        Ok(Given {
            table: BlockedTable::create(table)?,
            piece: Piece::default(),
            names: MetNames::default(),
            of_wells: BTreeMap::new(),
            per_case: Vec::new(),
            case_at: HashMap::new(),
        })
    }

    /// Write the read into the table and count it.
    fn add(&mut self, read: &AssignedRead<'_>) -> Result<()> {
        self.of_wells
            .entry(read.well.number)
            .or_insert_with(|| OfWell::new(read.well))
            .add(read);
        let place = match self.case_at.get(read.well.case.as_str()) {
            Some(&place) => place,
            None => {
                self.case_at
                    .insert(read.well.case.clone(), self.per_case.len());
                self.per_case.push((read.well.case.clone(), 0));
                self.per_case.len() - 1
            }
        };
        if let Some((_, reads)) = self.per_case.get_mut(place) {
            *reads += 1;
        }
        self.piece.push(read);
        if self.piece.len() >= PIECE {
            self.table
                .write(&std::mem::take(&mut self.piece).into_frame()?)?;
        }
        Ok(())
    }

    /// End the table, and give what was counted: of the wells, and the
    /// reads per donor.
    #[allow(clippy::type_complexity)]
    fn finish(mut self) -> Result<(BTreeMap<usize, OfWell>, Vec<(String, usize)>)> {
        // The last piece; an empty one still gives the header.
        self.table.write(&self.piece.into_frame()?)?;
        self.table.finish()?;
        Ok((self.of_wells, self.per_case))
    }
}

/// Give every read of file `place` of `files` to the donor whose pair
/// of indices it carries, in the order of the file: the reads given to
/// a donor go to `given`, those without a pair of indices to their
/// file. Nothing of the reads is kept. Returns what became of the reads.
fn demultiplex(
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
        if given.names.may_have_met(name) {
            // Looked up in the files, to be sure and to say which read.
            let first = first_given_as(name, earlier_and_this, rule)?
                .filter(|first| *first != (place, counts.reads));
            if let Some((first_place, first_number)) = first {
                let first = files.get(first_place).map_or(file.path, |file| file.path);
                return Err(two_reads_of_one_name(
                    file.path,
                    counts.reads,
                    name,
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
            writers.write(&well.case, record)?;
        }
        Ok(())
    })?;
    Ok(counts)
}

/// A donor with less than this share of the median number of reads is
/// marked as low.
const LOW_SHARE: f64 = 0.1;

/// Reads per donor as a chart, most reads first. Donors far below the
/// usual number are marked: their wells may have failed.
fn reads_per_donor(per_case: &[(String, usize)]) -> Bars {
    let reads: usize = per_case.iter().map(|(_, count)| count).sum();
    let bars = per_case
        .iter()
        .map(|(case, count)| Bar::new(case, *count))
        .collect();
    let chart = Bars::new(
        format!(
            "Reads per donor ({} donors, {} reads)",
            per_case.len(),
            with_thousands(reads)
        ),
        bars,
    )
    .mark_low(LOW_SHARE);
    if chart.low_count() > 0 {
        warn!(
            "{} of {} donors have less than {:.0} % of the usual number of reads (marked \"low\" in the chart); their results will be weak",
            chart.low_count(),
            per_case.len(),
            100.0 * LOW_SHARE
        );
    }
    chart
}

/// Say what became of the reads: how many were given to a donor, and how
/// many were not, by reason. `unassigned` is the file the reads without
/// a pair of indices were written to, if they were.
fn report_counts(counts: &Counts, params: &DemultiplexParams, unassigned: Option<&Path>) {
    if counts.reads == 0 {
        return;
    }
    info!(
        "Reads: {}; given to a donor: {} ({:.1} %)",
        with_thousands(counts.reads),
        with_thousands(counts.assigned),
        percent(counts.assigned, counts.reads)
    );
    if counts.too_short > 0 {
        info!(
            "  - {} ({:.1} %) carry a pair of indices but are shorter than {} bases (--min-length) and are left out",
            with_thousands(counts.too_short),
            percent(counts.too_short, counts.reads),
            params.min_length
        );
    }
    if let Some(limit) = params
        .max_expected_errors
        .filter(|_| counts.too_many_errors > 0)
    {
        info!(
            "  - {} ({:.1} %) carry a pair of indices but have more than {limit} expected errors (--max-expected-errors) and are left out",
            with_thousands(counts.too_many_errors),
            percent(counts.too_many_errors, counts.reads)
        );
    }
    if counts.left_out > 0 {
        info!(
            "  - {} ({:.1} %) carry the pair of indices of a donor that --case-pattern leaves out",
            with_thousands(counts.left_out),
            percent(counts.left_out, counts.reads)
        );
    }
    // Fewer than half of the reads belong to a donor of the sheet: say
    // so, whatever the reason. The reads of donors that were not asked
    // for are no sign of a fault.
    let of_donors = counts.assigned + counts.left_out;
    if 2 * of_donors < counts.reads {
        warn!(
            "Only {:.0} % of the reads were given to a donor{}.",
            percent(of_donors, counts.reads),
            if counts.left_out > 0 {
                ", those of the donors left out by --case-pattern included"
            } else {
                ""
            }
        );
    }
    if counts.unassigned == 0 {
        return;
    }
    let kept = unassigned
        .map(|file| format!("; they are written to {}", file.display()))
        .unwrap_or_default();
    info!(
        "  - {} ({:.1} %) carry no pair of indices of the sheet{kept}",
        with_thousands(counts.unassigned),
        percent(counts.unassigned, counts.reads)
    );
    // Worth a warning when it is more than a few stray reads.
    let turned = percent(counts.other_direction, counts.direction_sample);
    if counts.other_direction >= 20 && turned >= 20.0 {
        // What the first unassigned reads show is taken for all of them.
        let turned_reads = counts.unassigned as f64 * turned / 100.0;
        let explanation = if (of_donors as f64) < turned_reads / 10.0 {
            "Nearly all reads of the run lie this way: the two files may have been given to `preprocess merge-pairs` in the wrong order (the first reads, R1, come first), or the index sheet describes the reads from their other end".to_string()
        } else {
            format!(
                "The library holds fragments in both directions; about {:.0} % of the reads of the run lie the other way and are not used",
                100.0 * turned_reads / counts.reads as f64
            )
        };
        warn!(
            "Of the first {} reads without a pair of indices, {} ({turned:.0} %) carry one when read in the other direction. {explanation}",
            with_thousands(counts.direction_sample),
            with_thousands(counts.other_direction)
        );
    } else if 2 * counts.unassigned > counts.reads {
        warn!(
            "More than half of the reads carry no pair of indices of the sheet. Check the index sequences: the forward index as it stands at the start of a read, the reverse index as it stands at its end"
        );
    }
}

/// The files of reads that are given more than once, as problems of the
/// inputs. The reads of a file given twice would be counted twice, and
/// every allele of the plate with them.
fn given_twice(files: &[&Path]) -> Result<()> {
    let mut problems = Vec::new();
    for (at, file) in files.iter().enumerate() {
        let first = files
            .iter()
            .take(at)
            .all(|earlier| !same_file(earlier, file));
        let again = files
            .iter()
            .skip(at + 1)
            .any(|later| same_file(later, file));
        if first && again {
            problems.push(format!(
                "{}: this file of reads is given more than once, so every read of it would be counted more than once. Give every file of reads once: the first as READS, the others after --more-reads",
                file.display()
            ));
        }
    }
    if problems.is_empty() {
        Ok(())
    } else {
        Err(Error::Inputs {
            problems,
            misplaced: false,
        })
    }
}

/// A pattern of `--case-pattern` that is found in no donor of the sheet
/// is refused: the table would be empty. Says how many donors are kept.
fn some_donor_is_kept(pattern: &Regex, wells: &[Well], indices: &Path) -> Result<()> {
    let donors: HashSet<&str> = wells.iter().map(|well| well.case.as_str()).collect();
    let kept: HashSet<&str> = wells
        .iter()
        .filter(|well| well.kept)
        .map(|well| well.case.as_str())
        .collect();
    if kept.is_empty() {
        return Err(Error::invalid(format!(
            "--case-pattern: the pattern '{}' is found in the name of none of the {} donors of {}, so no read would be kept. The pattern is a regular expression that is looked for anywhere in the name: 'D1' keeps D1, D10 and AD1; '^D1$' keeps D1 alone. Capital and small letters differ",
            pattern.as_str(),
            donors.len(),
            indices.display()
        )));
    }
    info!(
        "--case-pattern '{}': {} of the {} donors of the index sheet are kept",
        pattern.as_str(),
        kept.len(),
        donors.len()
    );
    Ok(())
}

/// With `--split` the name of a donor becomes the name of a file: refuse
/// a sheet with a name that cannot be one. The files are written into a
/// folder of their own, from which those of an earlier run are removed:
/// refuse a file of reads that lies in it.
fn split_files_can_be_written(sheet: &[SheetRow], indices: &Path, files: &[&Path]) -> Result<()> {
    for (at, row) in sheet.iter().enumerate().filter(|(_, row)| row.is_used()) {
        if let Some(why) = not_a_file_name(&row.case) {
            return Err(Error::parse(
                indices,
                format!(
                    "row {} of the index sheet: with --split the reads of every donor are written to a file named after the donor, and the name of this donor cannot be the name of a file ({why}). Rename the donor, or leave --split out",
                    at + 1
                ),
            ));
        }
    }
    let Some(first) = files.first() else {
        return Ok(());
    };
    let folder = split_folder(first);
    for file in files {
        let inside = file
            .parent()
            .is_some_and(|parent| !parent.as_os_str().is_empty() && same_file(parent, &folder));
        if inside {
            return Err(Error::Inputs {
                problems: vec![format!(
                    "{}: with --split the reads of every donor are written into the folder {}, and files of reads that are already there are removed first; this file of reads lies in it and would be lost. Move the file to another folder, or leave --split out",
                    file.display(),
                    folder.display()
                )],
                misplaced: false,
            });
        }
    }
    Ok(())
}

/// Refuse a sheet in which two rows are each other turned round, for
/// reads that start with the forward index of their well
/// ([`rows_turned_round`]).
fn rows_are_told_apart_either_way(sheet: &[SheetRow], indices: &Path) -> Result<()> {
    match rows_turned_round(sheet) {
        Some((first, second)) => Err(turned_round(indices, first, second)),
        None => Ok(()),
    }
}

/// Run the command: demultiplex, report, and write the read table.
pub fn run(params: &DemultiplexParams) -> Result<()> {
    // The files of reads, in the order in which they are read.
    let files: Vec<&Path> = std::iter::once(&params.reads)
        .chain(&params.more_reads)
        .map(PathBuf::as_path)
        .collect();
    let mut needed: Vec<Input<'_>> = files
        .iter()
        .map(|file| Input::reads(file, "reads of the sequencing run"))
        .collect();
    needed.push(Input::table(&params.indices, "index sheet").columns(&INDEX_COLUMNS));
    inputs::check(&needed)?;
    given_twice(&files)?;
    // The reads without indices of all files go into one file, which is
    // FASTQ or FASTA: the files must be of one kind.
    let with_qualities = !inputs::is_fasta(&params.reads);
    if let Some(other) = files
        .iter()
        .find(|file| inputs::is_fasta(file) == with_qualities)
    {
        return Err(Error::invalid(format!(
            "{} and {} are of different kinds: one has qualities (FASTQ), the other has none (FASTA). Give the reads of all files in the same format",
            params.reads.display(),
            other.display()
        )));
    }
    // The sheet and the options are read before anything is written: a
    // sheet that cannot say where a read belongs is refused here.
    let sheet = read_sheet(&params.indices)?;
    if params.split {
        split_files_can_be_written(&sheet, &params.indices, &files)?;
    }
    let wells = wells_of(&sheet, params.case_pattern.as_ref())?;
    if params.array_index == Requested::None {
        rows_are_told_apart_either_way(&sheet, &params.indices)?;
    }
    let mut given: Vec<&Path> = files.clone();
    given.push(&params.indices);
    let written = Written::of(&params.output);
    inputs::check_output(&written.result, &given)?;
    // Every file the run writes: one that is also read, or is the log
    // of the run, is found now and not when the plate has been read.
    written.check(&given)?;

    info!("Demultiplexing");
    if files.len() > 1 {
        info!(
            "{} files of reads with one index sheet: their reads go into one table",
            files.len()
        );
    }
    info!("Loaded {} indices", sheet.len());
    let unused = sheet.iter().filter(|row| !row.is_used()).count();
    if unused > 0 {
        info!(
            "{unused} row(s) of the index sheet lack an index: these wells keep their place and take no read"
        );
    }
    if let Some(pattern) = &params.case_pattern {
        some_donor_is_kept(pattern, &wells, &params.indices)?;
    }
    let (array_indices, detected) =
        array_index::resolve(&params.array_index, &files, &wells, &params.indices)?;
    // What the reads of a file showed decides for that file.
    if params.array_index == Requested::Auto && array_indices.iter().any(Option::is_none) {
        rows_are_told_apart_either_way(&sheet, &params.indices)?;
    }

    let rule = Rule {
        wells: &wells,
        min_length: params.min_length,
        max_expected_errors: params.max_expected_errors,
    };
    let reads_of_run: Vec<ReadsOfRun<'_>> = files
        .iter()
        .zip(&array_indices)
        .map(|(path, array_index)| ReadsOfRun {
            path,
            array_index: array_index.as_ref(),
        })
        .collect();
    // The reads are written as they are given to their donors, a piece at
    // a time; of the whole plate only counts and the sums of the names
    // are kept.
    let mut read_files = ReadFiles::new(
        &params.reads,
        with_qualities,
        params.split,
        params.save_unassigned,
        &written,
    )?;
    let mut given = Given::new(&written.table)?;
    let mut counts = Counts::default();
    let mut per_file: Vec<Counts> = Vec::new();
    for place in 0..reads_of_run.len() {
        let of_file = demultiplex(&reads_of_run, place, &rule, &mut read_files, &mut given)?;
        counts.add(&of_file);
        per_file.push(of_file);
    }
    read_files.finish()?;
    if counts.assigned == 0 {
        warn!("No read was given to a donor.");
    }
    let (of_wells, mut per_case) = given.finish()?;
    let unassigned = (params.save_unassigned && counts.unassigned > 0)
        .then(|| written.unassigned(with_qualities));
    report_counts(&counts, params, unassigned);
    // Which file gave how much: a library that did not amplify shows here.
    if files.len() > 1 {
        info!("Per file of reads:");
        for (file, of_file) in files.iter().zip(&per_file) {
            info!(
                "  - {}: {} reads, {} given to a donor ({:.1} %)",
                file_name(file),
                with_thousands(of_file.reads),
                with_thousands(of_file.assigned),
                percent(of_file.assigned, of_file.reads)
            );
        }
    }
    info!("Demultiplexing summary:");
    info!("  - Total sequences: {}", counts.assigned);
    info!("  - Unique cases: {}", per_case.len());
    info!("  - Unique wells: {}", of_wells.len());

    // The tables beside the output, for a page or a script to read: the
    // reads of every well, what became of the reads, and what the
    // detection of the array index found.
    write_tsv(&written.wells, &well_statistics(&of_wells)?)?;
    write_tsv(&written.outcomes, &counts.outcomes_table()?)?;
    if let Some(detected) = &detected {
        write_tsv(&written.array_indices, detected)?;
    }

    per_case.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    reads_per_donor(&per_case).show();

    info!(
        "The table of the reads is written to {}, the reads of every well to {}",
        written.table.display(),
        written.wells.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `demux.tsv` and `demux.tsv.gz` name one result: one table, and
    /// one set of files beside it.
    #[test]
    fn the_files_of_a_run_are_named_after_the_output_without_gz() {
        let written = Written::of(Path::new("out/demux.tsv"));
        assert_eq!(written, Written::of(Path::new("out/demux.tsv.gz")));
        assert_eq!(written.table, Path::new("out/demux.tsv.gz"));
        assert_eq!(written.table_index, Path::new("out/demux.tsv.gz.gzi"));
        assert_eq!(written.wells, Path::new("out/demux.tsv.wells.tsv"));
        assert_eq!(written.outcomes, Path::new("out/demux.tsv.reads.tsv"));
        assert_eq!(
            written.array_indices,
            Path::new("out/demux.tsv.array-indices.tsv")
        );
        assert_eq!(
            written.unassigned(true),
            Path::new("out/demux.tsv.unassigned.fastq.gz")
        );
        assert_eq!(
            written.unassigned(false),
            Path::new("out/demux.tsv.unassigned.fasta.gz")
        );
        // Seven files, and no name twice. Every name begins with the name
        // of the result, after which the record of the run is named and
        // which it lists the files of.
        assert_eq!(written.result, Path::new("out/demux.tsv"));
        let all: HashSet<&Path> = written
            .of_the_table()
            .into_iter()
            .chain(written.beside_the_table())
            .collect();
        assert_eq!(all.len(), 7);
        assert!(all
            .iter()
            .all(|path| path.to_string_lossy().starts_with("out/demux.tsv.")));
        // A name without an ending, and one that is nothing but `.gz`.
        let plain = Written::of(Path::new("plate"));
        assert_eq!(plain, Written::of(Path::new("plate.gz")));
        assert_eq!(plain.table, Path::new("plate.gz"));
        assert_eq!(plain.wells, Path::new("plate.wells.tsv"));
        let hidden = Written::of(Path::new("out/.gz"));
        assert_eq!(hidden.table, Path::new("out/.gz"));
        assert_ne!(hidden.wells, hidden.table);
    }

    /// A file the run writes that is also a file it reads is refused
    /// before anything is removed or written: the reads without indices
    /// of an earlier run, given again under the same OUTPUT.
    #[test]
    fn a_name_that_is_also_read_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let earlier = dir.path().join("demux.tsv.unassigned.fastq.gz");
        std::fs::write(&earlier, "").unwrap();
        let sheet = dir.path().join("indices.tsv");
        std::fs::write(&sheet, "").unwrap();
        for output in ["demux.tsv", "demux.tsv.gz"] {
            let written = Written::of(&dir.path().join(output));
            let refused = written.check(&[&earlier, &sheet]).unwrap_err().to_string();
            assert!(
                refused.contains("demux.tsv.unassigned.fastq.gz (output): the command writes a file of this name, and it is also a file the command reads"),
                "{refused}"
            );
            assert!(written.check(&[&sheet]).is_ok());
        }
        // The table itself: OUTPUT named without the ending of the reads.
        let reads = dir.path().join("plate.gz");
        std::fs::write(&reads, "").unwrap();
        let refused = Written::of(&dir.path().join("plate"))
            .check(&[&reads, &sheet])
            .unwrap_err()
            .to_string();
        assert!(refused.contains("plate.gz (output)"), "{refused}");
    }

    fn well(number: usize, forward: &str, reverse: &str, case: &str, kept: bool) -> Well {
        Well {
            number,
            forward: Index::new(forward),
            reverse: Index::new(reverse),
            case: case.to_string(),
            kept,
        }
    }

    fn record(name: &str, sequence: &str, quality: &str) -> FastqRecord {
        FastqRecord {
            description: name.to_string(),
            sequence: sequence.to_string(),
            quality: quality.to_string(),
        }
    }

    /// What becomes of a read is decided in a fixed order: its indices,
    /// its donor, its length, its expected errors.
    #[test]
    fn what_becomes_of_a_read_follows_from_its_indices_and_the_limits() {
        let wells = [
            well(1, "AACG", "GGTA", "D1", true),
            well(2, "CCAA", "TTGG", "D2", false),
        ];
        let rule = |min_length, max_expected_errors| Rule {
            wells: &wells,
            min_length,
            max_expected_errors,
        };
        fn fate<'a>(rule: &Rule<'a>, read: &FastqRecord) -> Result<Fate<'a>> {
            rule.fate_of(read, 7, Path::new("reads.fastq"), None)
        }
        // 20 bases of quality 40 ('I'): 20 times one error in 10,000.
        let sure = record("r1", "AACGTTTTTTTTTTTTGGTA", &"I".repeat(20));
        assert_eq!(
            fate(&rule(20, Some(0.002)), &sure).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: Some(0.002)
            }
        );
        assert_eq!(fate(&rule(21, None), &sure).unwrap(), Fate::TooShort);
        assert_eq!(
            fate(&rule(0, Some(0.0019)), &sure).unwrap(),
            Fate::TooManyErrors
        );
        // The donor of well 2 was not asked for, whatever the read is like.
        let other = record("r2", "CCAATTGG", "########");
        assert_eq!(
            fate(&rule(200, Some(0.0)), &other).unwrap(),
            Fate::DonorLeftOut
        );
        // No pair of indices, whatever else is wrong with the read.
        let stray = record("r3", "AACGTTTT", "II II II");
        assert_eq!(
            fate(&rule(200, Some(0.0)), &stray).unwrap(),
            Fate::NoIndices
        );

        // Without qualities the expected errors are those of the name.
        let named = record("r4;ee=0.5;", "AACGTTTTGGTA", "");
        assert_eq!(
            fate(&rule(0, Some(0.5)), &named).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: Some(0.5)
            }
        );
        assert_eq!(
            fate(&rule(0, Some(0.4999)), &named).unwrap(),
            Fate::TooManyErrors
        );
        let plain = record("r5", "AACGTTTTGGTA", "");
        assert_eq!(
            fate(&rule(0, None), &plain).unwrap(),
            Fate::Given {
                well: &wells[0],
                expected_errors: None
            }
        );
        let refused = fate(&rule(0, Some(1.0)), &plain).unwrap_err().to_string();
        assert!(
            refused.contains("reads.fastq")
                && refused.contains("read 7: --max-expected-errors needs the expected errors"),
            "{refused}"
        );
        // A character that stands for no quality, in a read that is kept.
        let damaged = record("r6", "AACGTTTTGGTA", "IIII IIIIIII");
        let refused = fate(&rule(0, None), &damaged).unwrap_err().to_string();
        assert!(
            refused
                .contains("read 7: the quality line holds a character that stands for no quality"),
            "{refused}"
        );
    }

    fn assigned<'a>(
        well: &'a Well,
        name: &'a str,
        sequence: &'a str,
        expected_errors: Option<f64>,
    ) -> AssignedRead<'a> {
        AssignedRead {
            well,
            name,
            sequence,
            expected_errors,
        }
    }

    /// Lengths 250, 252 and 257: their mean is 759 / 3 = 253, and the
    /// squares of their distances from it are 9, 1 and 16, so that the
    /// deviation of the sample is the root of 26 / 2 = 13.
    #[test]
    fn the_reads_of_a_well_are_summed_up_as_they_come() {
        let well = well(3, "aacg", "GGTA", "D3", true);
        let mut of = OfWell::new(&well);
        assert_eq!((of.mean_length(), of.std_length()), (None, None));
        assert_eq!(of.median_expected_errors(), None);
        let reads = ["A".repeat(250), "A".repeat(252), "A".repeat(257)];
        of.add(&assigned(&well, "r1", &reads[0], Some(0.3)));
        // One read has a length and no deviation.
        assert_eq!((of.mean_length(), of.std_length()), (Some(250.0), None));
        assert_eq!(of.median_expected_errors(), Some(0.3));
        of.add(&assigned(&well, "r2", &reads[1], Some(0.1)));
        // The mean of the two middle values of an even number of reads.
        assert_eq!(of.median_expected_errors(), Some(0.2));
        of.add(&assigned(&well, "r3", &reads[2], Some(0.2)));
        assert_eq!(of.reads, 3);
        assert_eq!(of.mean_length(), Some(253.0));
        assert_eq!(of.std_length(), Some(13f64.sqrt()));
        assert_eq!(of.median_expected_errors(), Some(0.2));
        // A read without expected errors counts for the lengths only.
        of.add(&assigned(&well, "r4", &reads[0], None));
        assert_eq!(of.reads, 4);
        assert_eq!(of.median_expected_errors(), Some(0.2));
        of.add(&assigned(&well, "r5", &reads[0], Some(1.0)));
        assert_eq!(of.median_expected_errors(), Some(0.25));
        assert_eq!(
            (
                of.case.as_str(),
                of.forward_index.as_str(),
                of.reverse_index.as_str()
            ),
            ("D3", "AACG", "GGTA")
        );

        // Two values next to each other in the last decimal place.
        let mut close = OfWell::new(&well);
        close.add(&assigned(&well, "r1", "ACGT", Some(0.0169)));
        close.add(&assigned(&well, "r2", "ACGT", Some(0.017)));
        assert_eq!(close.median_expected_errors(), Some(0.01695));
        // The same length throughout: no spread at all.
        assert_eq!(close.std_length(), Some(0.0));
    }

    /// What merging wrote into the names of the reads is summed up; a
    /// name without it is not counted among the merged reads.
    #[test]
    fn overlaps_and_differences_are_read_from_the_names() {
        let well = well(1, "AACG", "GGTA", "D1", true);
        let mut of = OfWell::new(&well);
        of.add(&assigned(
            &well,
            "r1;ee=0.5;overlap=30;differences=2;",
            "ACGT",
            None,
        ));
        of.add(&assigned(
            &well,
            "r2;ee=0.1;overlap=20;differences=0;",
            "ACGT",
            None,
        ));
        of.add(&assigned(&well, "r3", "ACGT", None));
        of.add(&assigned(&well, "r4;overlap=20;", "ACGT", None));
        assert_eq!(
            (
                of.reads,
                of.merged,
                of.overlap,
                of.differences,
                of.differing
            ),
            (4, 2, 50, 2, 1)
        );
    }

    fn as_text(table: &Frame) -> String {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("wells.tsv");
        write_tsv(&path, table).unwrap();
        std::fs::read_to_string(path).unwrap()
    }

    /// The table of the wells has its columns whether reads were given
    /// to donors or not, and an empty cell for what is not known.
    #[test]
    fn the_table_of_the_wells_has_its_columns_and_empty_cells_for_what_is_not_known() {
        let header = format!("{}\n", WELL_COLUMNS.join("\t"));
        assert_eq!(as_text(&well_statistics(&BTreeMap::new()).unwrap()), header);

        let wells = [
            well(1, "AACG", "GGTA", "D1", true),
            well(12, "CCAA", "TTGG", "D2", true),
        ];
        let mut of_wells = BTreeMap::new();
        // Well 12 comes first in the reads and second in the table.
        let long = "A".repeat(256);
        let first = assigned(&wells[1], "r1", &long, None);
        of_wells
            .entry(12)
            .or_insert_with(|| OfWell::new(&wells[1]))
            .add(&first);
        let merged = [
            assigned(
                &wells[0],
                "r2;ee=0.25;overlap=30;differences=1;",
                "ACGTAC",
                Some(0.25),
            ),
            assigned(
                &wells[0],
                "r3;ee=0.75;overlap=21;differences=0;",
                "ACGTACGT",
                Some(0.75),
            ),
        ];
        for read in &merged {
            of_wells
                .entry(1)
                .or_insert_with(|| OfWell::new(&wells[0]))
                .add(read);
        }
        // Well 1: lengths 6 and 8, mean 7, deviation the root of
        // (1 + 1) / 1; expected errors 0.25 and 0.75, median 0.5;
        // overlaps 30 and 21, mean 25.5; 1 differing base in 2 reads.
        // Well 12: one read of 256 bases, no qualities, not merged.
        let expected = [
            header.as_str(),
            "1\tD1\tAACG\tGGTA\t2\t7.0\t1.4\t0.5\t25.5\t0.5\t1\n",
            "12\tD2\tCCAA\tTTGG\t1\t256.0\t\t\t\t\t\n",
        ]
        .concat();
        assert_eq!(as_text(&well_statistics(&of_wells).unwrap()), expected);
    }

    /// A file of reads that lies in the folder of the files per donor
    /// would be removed before it is read.
    #[test]
    fn a_file_of_reads_among_the_files_per_donor_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let reads = dir.path().join("plate.fastq");
        let folder = split_folder(&reads);
        assert_eq!(folder, dir.path().join("plate.fastq_split"));
        std::fs::create_dir(&folder).unwrap();
        let earlier = folder.join("D1.fastq");
        let sheet = [SheetRow {
            forward_index: "AACG".to_string(),
            reverse_index: "GGTA".to_string(),
            case: "D1".to_string(),
        }];
        let indices = Path::new("indices.tsv");
        assert!(split_files_can_be_written(&sheet, indices, &[&reads]).is_ok());
        let refused = split_files_can_be_written(&sheet, indices, &[&reads, &earlier])
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains(
                "D1.fastq: with --split the reads of every donor are written into the folder"
            ) && refused.contains("would be lost"),
            "{refused}"
        );
        // A donor whose name cannot be the name of a file.
        let unusable = [SheetRow {
            forward_index: "AACG".to_string(),
            reverse_index: "GGTA".to_string(),
            case: "a/b".to_string(),
        }];
        let refused = split_files_can_be_written(&unusable, indices, &[&reads])
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("row 1 of the index sheet: with --split"),
            "{refused}"
        );
    }
}
