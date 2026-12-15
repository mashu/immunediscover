//! `preprocess demultiplex`: assign reads to plate wells and donors by
//! their forward and reverse index sequences.

use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use fancy_regex::Regex;

use super::array_index::{self, file_name, forward_index_start, Requested};
use super::pattern::{compile, Index};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::io::compress;
use crate::io::fastq::FastqRecord;
use crate::io::index_sheet::{read_sheet, SheetRow, INDEX_COLUMNS};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::reads::for_each_read;
use crate::io::record;
use crate::io::tsv::{write_tsv, BlockedTable};
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::pairs::expected::{annotation_of, count_in, expected_errors};
use crate::pairs::merge::is_quality_line;
use crate::seq::dna::reverse_complement;
use crate::stats::{mean, median, sample_std};
use crate::{info, warn};

/// Parameters of the demultiplex command.
#[derive(Debug, Clone)]
pub struct DemultiplexParams {
    pub fastq: PathBuf,
    /// Further files of reads of the same plate, read after `fastq` with
    /// the same index sheet. All reads go into the one table.
    pub more_reads: Vec<PathBuf>,
    pub indices: PathBuf,
    pub output: PathBuf,
    /// Reads shorter than this are dropped.
    pub min_length: usize,
    /// Also write one FASTQ per donor next to the input.
    pub split: bool,
    /// Array index after the first two bases: empty (well barcodes only),
    /// `auto` (detect the most common), or an explicit DNA sequence.
    pub forward_array_index: String,
    /// Keep only donors in whose name this pattern is found.
    pub case_filter_regex: Option<String>,
    /// Write the reads that carry no pair of indices of the sheet to a
    /// file next to the output.
    pub save_unassigned: bool,
    /// Leave out reads with more expected errors than this.
    pub max_expected_errors: Option<f64>,
}

/// Digits after the point of the expected errors in the table.
const EXPECTED_ERRORS_DIGITS: i32 = 4;

/// The expected number of errors of a read: from its qualities, or, for
/// a read without qualities, from `ee=` in its name (as usearch and
/// `preprocess merge-pairs` write it).
fn expected_errors_of(record: &FastqRecord, number: usize, path: &Path) -> Result<Option<f64>> {
    if record.quality.is_empty() {
        return Ok(annotation_of(record.identifier()));
    }
    if !is_quality_line(record.quality.as_bytes()) {
        return Err(Error::parse(
            path,
            format!(
                "read {number}: the quality line holds a character that stands for no quality. Qualities are expected as in files from Illumina instruments since 2011 (characters from '!' on)"
            ),
        ));
    }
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

/// Where the table of what became of the reads is written: the name of
/// the output followed by `.reads.tsv`.
pub fn outcomes_path(output: &Path) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(".reads.tsv");
    PathBuf::from(path)
}

/// Where the table of the reads of every well is written: the name of
/// the output followed by `.log`.
pub fn wells_path(output: &Path) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(".log");
    PathBuf::from(path)
}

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

/// Where the reads without a pair of indices are written: the output
/// name followed by `.unassigned.fastq.gz`, or `.unassigned.fasta.gz`
/// for reads without qualities.
pub fn unassigned_path(output: &Path, with_qualities: bool) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(if with_qualities {
        ".unassigned.fastq.gz"
    } else {
        ".unassigned.fasta.gz"
    });
    PathBuf::from(path)
}

fn write_read(writer: &mut dyn Write, record: &FastqRecord, with_qualities: bool) -> Result<()> {
    if with_qualities {
        record.write_to(writer).map_err(Error::from)
    } else {
        writeln!(writer, ">{}\n{}", record.description, record.sequence).map_err(Error::from)
    }
}

/// Writer of the reads without a pair of indices; the file is only made
/// when there is such a read.
struct UnassignedWriter {
    path: PathBuf,
    with_qualities: bool,
    writer: Option<compress::Output>,
}

/// Remove what an earlier run wrote beside `output`: the reads without a
/// pair of indices, in either layout, and the two tables that are
/// written when a run has finished. They would not belong to the result
/// that is about to be written, whether this run writes such a file or
/// not, and a run that stops would leave them beside nothing.
fn remove_earlier_side_files(output: &Path) -> Result<()> {
    let earlier = [
        unassigned_path(output, true),
        unassigned_path(output, false),
        wells_path(output),
        outcomes_path(output),
    ];
    for earlier in earlier {
        match std::fs::remove_file(&earlier) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(Error::io(&earlier, e)),
        }
    }
    Ok(())
}

impl UnassignedWriter {
    fn new(output: &Path, reads: &Path) -> Self {
        let with_qualities = !inputs::is_fasta(reads);
        UnassignedWriter {
            path: unassigned_path(output, with_qualities),
            with_qualities,
            writer: None,
        }
    }

    fn write(&mut self, record: &FastqRecord) -> Result<()> {
        let writer = match &mut self.writer {
            Some(writer) => writer,
            empty => empty.insert(compress::create(&self.path, true)?),
        };
        write_read(writer, record, self.with_qualities)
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
    writers: HashMap<String, compress::Output>,
}

/// The folder of the files per donor: the name of the first file of reads
/// followed by `_split`.
pub fn split_folder(reads: &Path) -> PathBuf {
    let mut directory = reads.as_os_str().to_os_string();
    directory.push("_split");
    PathBuf::from(directory)
}

/// The endings of the files per donor.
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
    fn new(reads: &Path) -> Result<Self> {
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
            with_qualities: !inputs::is_fasta(reads),
            writers: HashMap::new(),
        })
    }

    fn write(&mut self, case: &str, record: &FastqRecord) -> Result<()> {
        if !self.writers.contains_key(case) {
            std::fs::create_dir_all(&self.directory).map_err(|e| Error::io(&self.directory, e))?;
            let ending = SPLIT_ENDINGS[usize::from(!self.with_qualities)];
            let path = self.directory.join(format!("{case}.{ending}"));
            self.writers
                .insert(case.to_string(), compress::create(&path, false)?);
        }
        let writer = self
            .writers
            .get_mut(case)
            .expect("writer was just inserted");
        write_read(writer, record, self.with_qualities)
    }

    fn finish(self) -> Result<()> {
        self.writers
            .into_values()
            .try_for_each(compress::Output::finish)
    }
}

/// A read that was given to a donor.
struct AssignedRead<'a> {
    /// The row of the index sheet, from 1.
    pub well: i64,
    pub case: &'a str,
    pub name: &'a str,
    pub sequence: &'a str,
    pub expected_errors: Option<f64>,
    /// For a merged read whose name says so: the bases its two reads
    /// shared, and those on which they differed.
    pub overlap: Option<usize>,
    pub overlap_differences: Option<usize>,
}

/// Where reads are written beside the table: those without a pair of
/// indices, and, when asked for, the reads of every donor. One set for
/// all files of reads of a run.
struct ReadFiles {
    unassigned: Option<UnassignedWriter>,
    split: Option<SplitWriters>,
}

impl ReadFiles {
    /// `reads` is the first file of reads: it says whether the reads have
    /// qualities, and the files per donor are written next to it. What
    /// an earlier run wrote to these places is removed, whether this run
    /// writes there or not.
    fn new(reads: &Path, split: bool, save_unassigned: bool, output: &Path) -> Result<Self> {
        remove_earlier_side_files(output)?;
        Ok(ReadFiles {
            unassigned: save_unassigned.then(|| UnassignedWriter::new(output, reads)),
            split: if split {
                Some(SplitWriters::new(reads)?)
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

/// A well of the index sheet that takes reads.
struct Well {
    /// The row of the sheet, from 1.
    number: i64,
    forward: Index,
    reverse: Index,
    case: String,
    /// Whether the donor of the well was asked for (`--case-pattern`).
    kept: bool,
}

/// The wells of the sheet that take reads. A row without indices stands
/// for a well that is not used: it keeps its number and takes no read.
/// With `keep_case`, only the donors in whose names the pattern is found
/// are kept.
fn wells_of(sheet: &[SheetRow], keep_case: Option<&Regex>, indices: &Path) -> Result<Vec<Well>> {
    let index = |text: &str, row: usize| {
        Index::new(text).map_err(|other| {
            Error::parse(
                indices,
                format!(
                    "row {} of the index sheet has an index in which '{other}' is no base",
                    row + 1
                ),
            )
        })
    };
    sheet
        .iter()
        .enumerate()
        .filter(|(_, row)| row.is_used())
        .map(|(at, row)| {
            Ok(Well {
                number: at as i64 + 1,
                forward: index(&row.forward_index, at)?,
                reverse: index(&row.reverse_index, at)?,
                case: row.case.clone(),
                kept: keep_case.is_none_or(|regex| regex.is_match(&row.case).unwrap_or(false)),
            })
        })
        .collect()
}

/// The well whose pair of indices the read carries: its forward index
/// where the layout of the reads has it, its reverse index at the end.
/// A sheet in which two wells could take one read is refused when it is
/// read, so there is one such well at most, whatever the order of the
/// rows.
fn well_of<'a>(wells: &'a [Well], read: &[u8], array_index: Option<&Index>) -> Option<&'a Well> {
    let start = forward_index_start(read, array_index)?;
    wells
        .iter()
        .find(|well| well.forward.stands_at(read, start) && well.reverse.ends(read))
}

/// Give every read of `fastq` to the donor whose pair of indices it
/// carries, and call `each` for every read that was given to one, in the
/// order of the file. Nothing of the reads is kept. Returns what became
/// of the reads.
fn demultiplex(
    fastq: &Path,
    wells: &[Well],
    array_index: Option<&Index>,
    min_length: usize,
    max_expected_errors: Option<f64>,
    files: &mut ReadFiles,
    mut each: impl FnMut(AssignedRead<'_>) -> Result<()>,
) -> Result<Counts> {
    let mut counts = Counts::default();
    let (unassigned, writers) = (&mut files.unassigned, &mut files.split);

    for_each_read(fastq, |record| {
        let sequence = record.sequence.as_str();
        counts.reads += 1;
        let Some(well) = well_of(wells, sequence.as_bytes(), array_index) else {
            counts.unassigned += 1;
            if counts.direction_sample < DIRECTION_SAMPLE {
                counts.direction_sample += 1;
                let turned = reverse_complement(sequence);
                counts.other_direction += usize::from(turned.is_some_and(|turned| {
                    well_of(wells, turned.as_bytes(), array_index).is_some()
                }));
            }
            if let Some(unassigned) = unassigned.as_mut() {
                unassigned.write(record)?;
            }
            return Ok(());
        };
        // A donor that was not asked for: its reads are counted, and
        // nothing of them is written anywhere.
        if !well.kept {
            counts.left_out += 1;
            return Ok(());
        }
        if sequence.len() < min_length {
            counts.too_short += 1;
            return Ok(());
        }
        let expected = expected_errors_of(record, counts.reads, fastq)?;
        if let Some(limit) = max_expected_errors {
            let Some(expected) = expected else {
                return Err(Error::parse(
                    fastq,
                    format!(
                        "read {}: --max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name. Give the reads with their qualities (FASTQ), or merge them with `preprocess merge-pairs` without --plain-names",
                        counts.reads
                    ),
                ));
            };
            if expected > limit {
                counts.too_many_errors += 1;
                return Ok(());
            }
        }
        counts.assigned += 1;
        each(AssignedRead {
            well: well.number,
            case: &well.case,
            name: record.identifier(),
            sequence,
            expected_errors: expected.map(|e| round_digits(e, EXPECTED_ERRORS_DIGITS)),
            overlap: count_in(record.identifier(), "overlap"),
            overlap_differences: count_in(record.identifier(), "differences"),
        })?;
        if let Some(writers) = writers.as_mut() {
            writers.write(&well.case, record)?;
        }
        Ok(())
    })?;
    Ok(counts)
}

/// What is kept of the reads of a well beside their lengths: how sure
/// they are, and, for merged reads whose names say so, how their two
/// reads lay on each other.
#[derive(Debug, Clone, Default)]
struct WellReads {
    /// The expected errors of the reads that have them.
    expected_errors: Vec<f64>,
    /// Reads whose names give an overlap and a number of differing
    /// bases; the sums of both; and the reads that differed at all.
    merged: usize,
    overlap: usize,
    differences: usize,
    differing: usize,
}

impl WellReads {
    fn add(&mut self, read: &AssignedRead<'_>) {
        if let Some(expected) = read.expected_errors {
            self.expected_errors.push(expected);
        }
        if let (Some(overlap), Some(differences)) = (read.overlap, read.overlap_differences) {
            self.merged += 1;
            self.overlap += overlap;
            self.differences += differences;
            self.differing += usize::from(differences > 0);
        }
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
/// sheet as they are written there, then `count`, `mean_length` and
/// `std_length` of its reads, the median of their expected errors, and
/// for merged reads the mean overlap of their two reads, the mean
/// number of bases on which they differed and the reads that differed
/// at one base or more. What is not known of the reads of a well is
/// empty. `lengths` holds the lengths of the reads of every well, in
/// the order of the file.
fn well_statistics(
    lengths: &HashMap<i64, Vec<f64>>,
    reads: &HashMap<i64, WellReads>,
    sheet: &[SheetRow],
) -> Result<Frame> {
    let mut wells: Vec<i64> = lengths.keys().copied().collect();
    wells.sort_unstable();
    let of = |well: &i64| &lengths[well];
    let row = |well: &i64| &sheet[(*well - 1) as usize];
    let none = WellReads::default();
    let merged = |well: &i64| reads.get(well).unwrap_or(&none);
    let per_merged = |sum: &dyn Fn(&WellReads) -> usize| {
        Column::Float(
            wells
                .iter()
                .map(|w| {
                    let reads = merged(w);
                    (reads.merged > 0)
                        .then(|| round_digits(sum(reads) as f64 / reads.merged as f64, 2))
                })
                .collect(),
        )
    };
    Frame::from_columns([
        ("well", Column::from_ints(wells.iter().copied())),
        (
            "case",
            Column::from_strings(wells.iter().map(|w| row(w).case.clone())),
        ),
        (
            "forward_index",
            Column::from_strings(wells.iter().map(|w| row(w).forward_index.clone())),
        ),
        (
            "reverse_index",
            Column::from_strings(wells.iter().map(|w| row(w).reverse_index.clone())),
        ),
        (
            "count",
            Column::from_ints(wells.iter().map(|w| of(w).len() as i64)),
        ),
        (
            "mean_length",
            Column::from_floats(wells.iter().map(|w| round_digits(mean(of(w)), 1))),
        ),
        (
            "std_length",
            Column::from_floats(wells.iter().map(|w| round_digits(sample_std(of(w)), 1))),
        ),
        (
            "expected_errors_median",
            Column::Float(
                wells
                    .iter()
                    .map(|w| {
                        let errors = &merged(w).expected_errors;
                        (!errors.is_empty())
                            .then(|| round_digits(median(errors), EXPECTED_ERRORS_DIGITS))
                    })
                    .collect(),
            ),
        ),
        ("overlap_mean", per_merged(&|reads| reads.overlap)),
        (
            "overlap_differences_mean",
            per_merged(&|reads| reads.differences),
        ),
        (
            "reads_with_overlap_differences",
            Column::Int(
                wells
                    .iter()
                    .map(|w| {
                        let reads = merged(w);
                        (reads.merged > 0).then_some(reads.differing as i64)
                    })
                    .collect(),
            ),
        ),
    ])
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

fn share(part: usize, whole: usize) -> f64 {
    if whole == 0 {
        0.0
    } else {
        100.0 * part as f64 / whole as f64
    }
}

/// Say what became of the reads: how many were given to a donor, and how
/// many were not, by reason.
fn report_counts(counts: &Counts, params: &DemultiplexParams) {
    if counts.reads == 0 {
        return;
    }
    info!(
        "Reads: {}; given to a donor: {} ({:.1} %)",
        with_thousands(counts.reads),
        with_thousands(counts.assigned),
        share(counts.assigned, counts.reads)
    );
    if counts.too_short > 0 {
        info!(
            "  - {} ({:.1} %) carry a pair of indices but are shorter than {} bases (--min-length) and are left out",
            with_thousands(counts.too_short),
            share(counts.too_short, counts.reads),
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
            share(counts.too_many_errors, counts.reads)
        );
    }
    if counts.left_out > 0 {
        info!(
            "  - {} ({:.1} %) carry the pair of indices of a donor that --case-pattern leaves out",
            with_thousands(counts.left_out),
            share(counts.left_out, counts.reads)
        );
    }
    // Fewer than half of the reads belong to a donor of the sheet: say
    // so, whatever the reason. The reads of donors that were not asked
    // for are no sign of a fault.
    let of_donors = counts.assigned + counts.left_out;
    if 2 * of_donors < counts.reads {
        warn!(
            "Only {:.0} % of the reads were given to a donor{}.",
            share(of_donors, counts.reads),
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
    let kept = if params.save_unassigned {
        let with_qualities = !inputs::is_fasta(&params.fastq);
        format!(
            "; they are written to {}",
            unassigned_path(&params.output, with_qualities).display()
        )
    } else {
        String::new()
    };
    info!(
        "  - {} ({:.1} %) carry no pair of indices of the sheet{kept}",
        with_thousands(counts.unassigned),
        share(counts.unassigned, counts.reads)
    );
    // Worth a warning when it is more than a few stray reads.
    let turned = share(counts.other_direction, counts.direction_sample);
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
    let same = |a: &Path, b: &Path| match (a.canonicalize(), b.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => a == b,
    };
    let mut problems = Vec::new();
    for (at, file) in files.iter().enumerate() {
        let first = files[..at].iter().all(|earlier| !same(earlier, file));
        let again = files[at + 1..].iter().any(|later| same(later, file));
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

/// The pattern of `--case-pattern`, looked for anywhere in the name of a
/// donor. A pattern that is found in no donor of the sheet is refused:
/// the table would be empty.
fn case_pattern(params: &DemultiplexParams, sheet: &[SheetRow]) -> Result<Option<Regex>> {
    let Some(pattern) = &params.case_filter_regex else {
        return Ok(None);
    };
    let regex = compile(pattern)?;
    let donors: HashSet<&str> = sheet
        .iter()
        .filter(|row| row.is_used())
        .map(|row| row.case.as_str())
        .collect();
    let kept = donors
        .iter()
        .filter(|donor| regex.is_match(donor).unwrap_or(false))
        .count();
    if kept == 0 {
        return Err(Error::invalid(format!(
            "--case-pattern: the pattern '{pattern}' is found in the name of none of the {} donors of {}, so no read would be kept. The pattern is a regular expression that is looked for anywhere in the name: 'D1' keeps D1, D10 and AD1; '^D1$' keeps D1 alone. Capital and small letters differ",
            donors.len(),
            params.indices.display()
        )));
    }
    info!(
        "--case-pattern '{pattern}': {kept} of the {} donors of the index sheet are kept",
        donors.len()
    );
    Ok(Some(regex))
}

/// With `--split` the name of a donor becomes the name of a file: refuse
/// a sheet with a name that cannot be one.
fn names_fit_files(sheet: &[SheetRow], indices: &Path) -> Result<()> {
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
    Ok(())
}

/// Run the command: demultiplex, report, and write the read table.
pub fn run(params: &DemultiplexParams) -> Result<()> {
    // The files of reads, in the order in which they are read.
    let files: Vec<&Path> = std::iter::once(&params.fastq)
        .chain(&params.more_reads)
        .map(PathBuf::as_path)
        .collect();
    let mut needed: Vec<Input<'_>> = files
        .iter()
        .map(|file| Input::reads(file, "reads of the sequencing run"))
        .collect();
    needed.push(
        Input::table(&params.indices, "index sheet")
            .or_comma_separated()
            .columns(&INDEX_COLUMNS),
    );
    inputs::check(&needed)?;
    given_twice(&files)?;
    // The reads without indices of all files go into one file, which is
    // FASTQ or FASTA: the files must be of one kind.
    if let Some(other) = files
        .iter()
        .find(|file| inputs::is_fasta(file) != inputs::is_fasta(files[0]))
    {
        return Err(Error::invalid(format!(
            "{} and {} are of different kinds: one has qualities (FASTQ), the other has none (FASTA). Give the reads of all files in the same format",
            files[0].display(),
            other.display()
        )));
    }
    // The sheet and the options are read before anything is written: a
    // sheet that cannot say where a read belongs is refused here.
    let sheet = read_sheet(&params.indices)?;
    let requested = Requested::of(&params.forward_array_index)?;
    if params.split {
        names_fit_files(&sheet, &params.indices)?;
    }
    let mut given: Vec<&Path> = files.clone();
    given.push(&params.indices);
    inputs::check_output(&params.output, &given)?;
    // The tables that are written when the plate has been read: a log
    // of the name of one of them is found now, not then.
    let output = always_gz(&params.output);
    for beside in [
        wells_path(&params.output),
        outcomes_path(&params.output),
        BlockedTable::index_path(&output),
    ] {
        record::not_the_log(&beside)?;
    }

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
    let keep_case = case_pattern(params, &sheet)?;
    let wells = wells_of(&sheet, keep_case.as_ref(), &params.indices)?;
    let array_indices =
        array_index::resolve(&requested, &files, &sheet, &params.indices, &params.output)?;

    // The reads are written as they are given to their donors, a piece at
    // a time; of the whole plate only counts and lengths are kept.
    let mut read_files = ReadFiles::new(
        files[0],
        params.split,
        params.save_unassigned,
        &params.output,
    )?;
    let mut table = BlockedTable::create(&output)?;
    let mut piece = Piece::default();
    let mut lengths: HashMap<i64, Vec<f64>> = HashMap::new();
    let mut of_wells: HashMap<i64, WellReads> = HashMap::new();
    // Reads per donor, in the order in which the donors first occur.
    let mut per_case: Vec<(String, usize)> = Vec::new();
    let mut case_at: HashMap<String, usize> = HashMap::new();
    let mut counts = Counts::default();
    let mut per_file: Vec<Counts> = Vec::new();
    for (file, array_index) in files.iter().zip(&array_indices) {
        let of_file = demultiplex(
            file,
            &wells,
            array_index.as_ref(),
            params.min_length,
            params.max_expected_errors,
            &mut read_files,
            |read| {
                lengths
                    .entry(read.well)
                    .or_default()
                    .push(read.sequence.len() as f64);
                of_wells.entry(read.well).or_default().add(&read);
                match case_at.get(read.case) {
                    Some(&at) => per_case[at].1 += 1,
                    None => {
                        case_at.insert(read.case.to_string(), per_case.len());
                        per_case.push((read.case.to_string(), 1));
                    }
                }
                piece.push(&read);
                if piece.len() >= PIECE {
                    table.write(&std::mem::take(&mut piece).into_frame()?)?;
                }
                Ok(())
            },
        )?;
        counts.add(&of_file);
        per_file.push(of_file);
    }
    read_files.finish()?;
    if counts.assigned == 0 {
        warn!("No read was given to a donor.");
    }
    // The last piece; an empty one still gives the header.
    table.write(&piece.into_frame()?)?;
    table.finish()?;
    report_counts(&counts, params);
    // Which file gave how much: a library that did not amplify shows here.
    if files.len() > 1 {
        info!("Per file of reads:");
        for (file, of_file) in files.iter().zip(&per_file) {
            info!(
                "  - {}: {} reads, {} given to a donor ({:.1} %)",
                file_name(file),
                with_thousands(of_file.reads),
                with_thousands(of_file.assigned),
                share(of_file.assigned, of_file.reads)
            );
        }
    }

    info!("Demultiplexing summary:");
    info!("  - Total sequences: {}", counts.assigned);
    info!("  - Unique cases: {}", per_case.len());
    info!("  - Unique wells: {}", lengths.len());

    let stats = if counts.assigned == 0 {
        Frame::from_columns([
            ("well", Column::Int(Vec::new())),
            ("total", Column::Int(Vec::new())),
            ("short", Column::Int(Vec::new())),
        ])?
    } else {
        well_statistics(&lengths, &of_wells, &sheet)?
    };
    write_tsv(&wells_path(&params.output), &stats)?;
    // What became of the reads, as a table beside the output: for a
    // page or a script to read.
    write_tsv(&outcomes_path(&params.output), &counts.outcomes_table()?)?;

    per_case.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    reads_per_donor(&per_case).show();

    info!(
        "Demultiplexing data saved in compressed {} file",
        output.display()
    );
    Ok(())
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
        self.wells.push(read.well);
        self.cases.push(read.case.to_string());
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
