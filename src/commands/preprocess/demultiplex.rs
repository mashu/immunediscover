//! `preprocess demultiplex`: assign reads to plate wells and donors by
//! their forward and reverse index sequences.

use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use fancy_regex::Regex;

use super::pattern::{compile, Anchored};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::io::compress;
use crate::io::fastq::{FastqReader, FastqRecord};
use crate::io::index_sheet::{read_sheet, SheetRow, INDEX_COLUMNS};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::reads::for_each_read;
use crate::io::tsv::{write_tsv, BlockedTable};
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::pairs::expected::{annotation_of, count_in, expected_errors};
use crate::pairs::merge::is_quality_line;
use crate::seq::dna::reverse_complement;
use crate::stats::{mean, median, sample_std};
use crate::{info, warn};

/// Dual-index layout: 2 bp + ARRAY + 24 bp + well forward_index.
const ARRAY_PREFIX_LEN: usize = 2;
const ARRAY_SPACER_LEN: usize = 24;
/// How many reads to look at when inferring the array index.
const ARRAY_SAMPLE_LIMIT: usize = 100_000;
/// Shortest ARRAY sequence kept when counting candidates.
const MIN_ARRAY_LEN: usize = 4;
/// How many of the most common array indices to show.
const ARRAY_TOP_K: usize = 5;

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
    /// Keep only donors whose identifier starts with a match of this regex.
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
    /// Reads given to a donor.
    pub assigned: usize,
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

/// Where the table of what became of the reads is written: the name of
/// the output followed by `.reads.tsv`.
pub fn outcomes_path(output: &Path) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(".reads.tsv");
    PathBuf::from(path)
}

impl Counts {
    /// What became of the reads, as a table: `outcome`, `reads`, `share`.
    /// The reads given to a donor first, then every reason that
    /// occurred.
    pub fn outcomes_table(&self) -> Result<Frame> {
        let mut rows = vec![("given to a donor", self.assigned)];
        for (reason, count) in [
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
    writer: Option<Box<dyn Write + Send>>,
}

impl UnassignedWriter {
    /// A file of an earlier run is removed first, in either layout: it
    /// would not belong to the result that is about to be written.
    fn new(output: &Path, reads: &Path) -> Self {
        for with_qualities in [true, false] {
            let _ = std::fs::remove_file(unassigned_path(output, with_qualities));
        }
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
        if let Some(mut writer) = self.writer {
            writer.flush().map_err(|e| Error::io(&self.path, e))?;
        }
        Ok(())
    }
}

/// One row of the index sheet. A row without both indices stands for a
/// well that is not used: it keeps its place and takes no read.
struct IndexPattern {
    forward: Anchored,
    reverse: Anchored,
    case: String,
    used: bool,
}

impl IndexPattern {
    fn fits(&self, sequence: &str) -> bool {
        self.used && self.forward.matches_start(sequence) && self.reverse.matches_end(sequence)
    }
}

fn load_patterns(path: &Path, array_index: &str) -> Result<Vec<IndexPattern>> {
    let sheet = read_sheet(path)?;
    info!("Loaded {} indices", sheet.len());
    let unused = sheet
        .iter()
        .filter(|row| row.forward_index.is_empty() || row.reverse_index.is_empty())
        .count();
    if unused > 0 {
        info!(
            "{unused} row(s) of the index sheet lack an index: these wells keep their place and take no read"
        );
    }
    sheet
        .into_iter()
        .map(|row| {
            let used = !row.forward_index.is_empty() && !row.reverse_index.is_empty();
            let forward = if array_index.is_empty() {
                Anchored::prefix(&row.forward_index)?
            } else {
                Anchored::prefix(&format!(
                    "^.{{{ARRAY_PREFIX_LEN}}}{array_index}.{{{ARRAY_SPACER_LEN}}}{}",
                    row.forward_index
                ))?
            };
            Ok(IndexPattern {
                forward,
                reverse: Anchored::suffix(&row.reverse_index)?,
                case: row.case,
                used,
            })
        })
        .collect()
}

fn array_capture_regex(forward_index: &str) -> Result<Regex> {
    compile(&format!(
        r"^.{{{ARRAY_PREFIX_LEN}}}(.+?).{{{ARRAY_SPACER_LEN}}}{forward_index}"
    ))
}

/// ARRAY sequence from a read that ends with `reverse_index` and follows
/// the dual-index layout before `forward_index`. Empty when it does not.
fn extract_array_index(seq: &str, forward_pat: &Regex, reverse_index: &str) -> Option<String> {
    if !seq.ends_with(reverse_index) {
        return None;
    }
    let captures = forward_pat.captures(seq).ok()??;
    let captured = captures.get(1)?.as_str();
    (captured.len() >= MIN_ARRAY_LEN).then(|| captured.to_string())
}

/// What a sample of the reads shows about an array index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Detected {
    /// The array index to use; empty when the reads have none.
    pub index: String,
    /// Reads of the sample that start with the forward index of a well
    /// and end with its reverse index: the layout without an array index.
    pub without: usize,
    /// The array indices found in the layout with one, most reads first.
    pub found: Vec<(String, usize)>,
    pub sampled: usize,
}

/// Find out from the reads whether the plate has an array index, and
/// which. A sample of the reads is held against the index sheet in both
/// layouts: with the forward index of a well at the very start, and with
/// 2 bases, an array index and 24 bases before it. The layout most reads
/// have decides; in the layout with an array index the most common one
/// is used. What was found is shown.
pub fn detect_forward_array_index(fastq: &Path, indices: &Path) -> Result<Detected> {
    let sheet = read_sheet(indices)?;
    let used: Vec<&SheetRow> = sheet
        .iter()
        .filter(|row| !row.forward_index.is_empty() && !row.reverse_index.is_empty())
        .collect();
    let wells: Vec<(Regex, String)> = used
        .iter()
        .map(|row| {
            Ok((
                array_capture_regex(&row.forward_index)?,
                row.reverse_index.clone(),
            ))
        })
        .collect::<Result<_>>()?;
    // The same wells in the layout without an array index.
    let plain: Vec<(Anchored, Anchored)> = used
        .iter()
        .map(|row| {
            Ok((
                Anchored::prefix(&row.forward_index)?,
                Anchored::suffix(&row.reverse_index)?,
            ))
        })
        .collect::<Result<_>>()?;
    if wells.is_empty() {
        return Err(Error::invalid(format!(
            "Could not auto-detect a forward array index: {} has no well with both indices filled",
            indices.display()
        )));
    }

    let mut counts: HashMap<String, usize> = HashMap::new();
    let mut without = 0usize;
    let mut sampled = 0usize;
    let mut note = |sequence: &str| {
        if plain.iter().any(|(forward, reverse)| {
            forward.matches_start(sequence) && reverse.matches_end(sequence)
        }) {
            without += 1;
            return;
        }
        for (forward_pat, reverse) in &wells {
            if let Some(candidate) = extract_array_index(sequence, forward_pat, reverse) {
                *counts.entry(candidate).or_default() += 1;
            }
        }
    };

    if inputs::is_fasta(fastq) {
        for_each_read(fastq, |record| {
            if sampled >= ARRAY_SAMPLE_LIMIT {
                return Ok(());
            }
            sampled += 1;
            note(&record.sequence);
            Ok(())
        })?;
    } else {
        let mut reader = FastqReader::open(fastq)?;
        let mut record = FastqRecord::default();
        while sampled < ARRAY_SAMPLE_LIMIT && reader.read_into(&mut record)? {
            sampled += 1;
            note(&record.sequence);
        }
    }

    if counts.is_empty() && without == 0 {
        return Err(Error::invalid(format!(
            "Could not find out whether the reads of {} have an array index: none of the first {} reads fits the index sheet, with or without one. With an array index a read starts with {ARRAY_PREFIX_LEN} bases, the array index, {ARRAY_SPACER_LEN} bases and the forward index of a well, and ends with the reverse index of that well; without one it starts with the forward index. Check the index sheet, or give --forward-array-index with the sequence of the array index",
            fastq.display(),
            with_thousands(sampled)
        )));
    }

    let mut ranked: Vec<(String, usize)> = counts.into_iter().collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let matched: usize = ranked.iter().map(|(_, n)| n).sum();
    let nshow = ranked.len().min(ARRAY_TOP_K);
    info!(
        "Sampled {} reads (limit {}): {} start with the forward index of a well (no array index), {} have an array index before it ({} different ones)",
        with_thousands(sampled),
        with_thousands(ARRAY_SAMPLE_LIMIT),
        with_thousands(without),
        with_thousands(matched),
        ranked.len()
    );
    if nshow > 0 {
        let bars: Vec<Bar> = ranked[..nshow]
            .iter()
            .enumerate()
            .map(|(i, (seq, n))| {
                let pct = share(*n, matched);
                info!(
                    "  {}. {seq}  {} reads ({pct:.1} %)",
                    i + 1,
                    with_thousands(*n)
                );
                Bar::new(format!("{}. {seq}", i + 1), *n)
            })
            .collect();
        Bars::new(
            format!("Array index counts (top {nshow} of {})", ranked.len()),
            bars,
        )
        .show();
    }
    // The layout most reads have decides.
    let index = match ranked.first() {
        Some((best, _)) if matched > without => {
            info!("Using most common forward array index: {best}");
            best.clone()
        }
        _ => {
            info!("The reads have no array index: the forward index of the well stands at their start");
            String::new()
        }
    };
    Ok(Detected {
        index,
        without,
        found: ranked,
        sampled,
    })
}

/// `<output>.array-indices.tsv`: what the detection found.
pub fn array_indices_path(output: &Path) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(".array-indices.tsv");
    PathBuf::from(path)
}

/// The table of what was detected: every array index found in the sample
/// with its reads and its share of the reads that fit the sheet, the
/// reads without an array index as `none`, and which of them is used.
fn detected_table(detected: &Detected) -> Result<Frame> {
    let mut rows: Vec<(String, usize)> = detected.found.clone();
    rows.push(("none".to_string(), detected.without));
    rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let all: usize = rows.iter().map(|(_, reads)| reads).sum();
    let used = if detected.index.is_empty() {
        "none"
    } else {
        detected.index.as_str()
    };
    Frame::from_columns([
        (
            "array_index",
            Column::from_strings(rows.iter().map(|(index, _)| index.as_str())),
        ),
        (
            "reads",
            Column::from_ints(rows.iter().map(|(_, reads)| *reads as i64)),
        ),
        (
            "share",
            Column::from_floats(
                rows.iter()
                    .map(|(_, reads)| round_digits(*reads as f64 / all.max(1) as f64, 4)),
            ),
        ),
        (
            "used",
            Column::from_strings(
                rows.iter()
                    .map(|(index, _)| if index == used { "yes" } else { "no" }),
            ),
        ),
    ])
}

/// The name of a file of reads as it is written in messages and tables:
/// without its folder.
fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// The array index of every file of reads. Empty: well barcodes only.
/// `auto`: find out from the reads of each file whether there is an
/// array index and which (two libraries of one plate can carry different
/// ones); what was found is written beside the output, with a column
/// `file` in front when there are several files. Anything else: require
/// that array index sequence in every file.
fn resolve_forward_array_index(params: &DemultiplexParams, files: &[&Path]) -> Result<Vec<String>> {
    let requested = params.forward_array_index.as_str();
    let found = array_indices_path(&params.output);
    // What an earlier run found does not describe this one.
    if found.is_file() {
        std::fs::remove_file(&found).map_err(|e| Error::io(&found, e))?;
    }
    if !requested.eq_ignore_ascii_case("auto") {
        return Ok(vec![requested.to_ascii_uppercase(); files.len()]);
    }
    let mut indices = Vec::new();
    let mut tables = Vec::new();
    for file in files {
        if files.len() > 1 {
            info!("Array index of {}:", file_name(file));
        }
        let detected = detect_forward_array_index(file, &params.indices)?;
        let mut rows = detected_table(&detected)?;
        if files.len() > 1 {
            let names = Column::from_strings(vec![file_name(file); rows.nrows()]);
            let mut with_file = Frame::from_columns([("file", names)])?;
            for (name, column) in rows.into_columns() {
                with_file.push_column(name, column)?;
            }
            rows = with_file;
        }
        tables.push(rows);
        indices.push(detected.index);
    }
    write_tsv(&found, &Frame::vcat(tables)?)?;
    Ok(indices)
}

/// Lazily opened per-donor writers of reads, in the layout of the input:
/// FASTQ, or FASTA when the reads have no qualities.
struct SplitWriters {
    directory: PathBuf,
    with_qualities: bool,
    writers: HashMap<String, Box<dyn Write + Send>>,
}

impl SplitWriters {
    fn new(reads: &Path) -> Self {
        let mut directory = reads.as_os_str().to_os_string();
        directory.push("_split");
        SplitWriters {
            directory: PathBuf::from(directory),
            with_qualities: !inputs::is_fasta(reads),
            writers: HashMap::new(),
        }
    }

    fn write(&mut self, case: &str, record: &FastqRecord) -> Result<()> {
        if !self.writers.contains_key(case) {
            std::fs::create_dir_all(&self.directory).map_err(|e| Error::io(&self.directory, e))?;
            let ending = if self.with_qualities {
                "fastq"
            } else {
                "fasta"
            };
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
        for mut writer in self.writers.into_values() {
            writer.flush()?;
        }
        Ok(())
    }
}

/// A read that was given to a donor.
pub struct AssignedRead<'a> {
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
pub struct ReadFiles {
    unassigned: Option<UnassignedWriter>,
    split: Option<SplitWriters>,
}

impl ReadFiles {
    /// `reads` is the first file of reads: it says whether the reads have
    /// qualities, and the files per donor are written next to it.
    pub fn new(reads: &Path, split: bool, unassigned_next_to: Option<&Path>) -> Self {
        ReadFiles {
            unassigned: unassigned_next_to.map(|output| UnassignedWriter::new(output, reads)),
            split: split.then(|| SplitWriters::new(reads)),
        }
    }

    pub fn finish(self) -> Result<()> {
        if let Some(writers) = self.split {
            writers.finish()?;
        }
        if let Some(unassigned) = self.unassigned {
            unassigned.finish()?;
        }
        Ok(())
    }
}

/// Give every read of `fastq` to the donor whose pair of indices it
/// carries, and call `each` for every read that was given to one, in the
/// order of the file. Nothing of the reads is kept. Returns what became
/// of the reads.
pub fn demultiplex(
    fastq: &Path,
    indices: &Path,
    array_index: &str,
    min_length: usize,
    max_expected_errors: Option<f64>,
    files: &mut ReadFiles,
    mut each: impl FnMut(AssignedRead<'_>) -> Result<()>,
) -> Result<Counts> {
    let patterns = load_patterns(indices, array_index)?;
    let carries_indices = |sequence: &str| patterns.iter().any(|p| p.fits(sequence));
    let mut counts = Counts::default();
    let (unassigned, writers) = (&mut files.unassigned, &mut files.split);

    for_each_read(fastq, |record| {
        let sequence = record.sequence.as_str();
        counts.reads += 1;
        let Some((i, pattern)) = patterns
            .iter()
            .enumerate()
            .find(|(_, pattern)| pattern.fits(sequence))
        else {
            counts.unassigned += 1;
            if counts.direction_sample < DIRECTION_SAMPLE {
                counts.direction_sample += 1;
                let turned = reverse_complement(sequence);
                counts.other_direction +=
                    usize::from(turned.is_some_and(|turned| carries_indices(&turned)));
            }
            if let Some(unassigned) = unassigned.as_mut() {
                unassigned.write(record)?;
            }
            return Ok(());
        };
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
            well: i as i64 + 1,
            case: &pattern.case,
            name: record.identifier(),
            sequence,
            expected_errors: expected.map(|e| round_digits(e, EXPECTED_ERRORS_DIGITS)),
            overlap: count_in(record.identifier(), "overlap"),
            overlap_differences: count_in(record.identifier(), "differences"),
        })?;
        if let Some(writers) = writers.as_mut() {
            writers.write(&pattern.case, record)?;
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
    // Fewer than half of the reads in the table: say so, whatever the reason.
    if 2 * counts.assigned < counts.reads {
        warn!(
            "Only {:.0} % of the reads were given to a donor.",
            share(counts.assigned, counts.reads)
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
        let explanation = if (counts.assigned as f64) < turned_reads / 10.0 {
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
    needed.push(Input::table(&params.indices, "index sheet").columns(&INDEX_COLUMNS));
    inputs::check(&needed)?;
    let mut given: Vec<&Path> = files.clone();
    given.push(&params.indices);
    inputs::check_output(&params.output, &given)?;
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
    info!("Demultiplexing");
    if files.len() > 1 {
        info!(
            "{} files of reads with one index sheet: their reads go into one table",
            files.len()
        );
    }
    let keep_case = match &params.case_filter_regex {
        Some(pattern) => Some(compile(&format!("^(?:{pattern})"))?),
        None => None,
    };
    let array_indices = resolve_forward_array_index(params, &files)?;

    // The reads are written as they are given to their donors, a piece at
    // a time; of the whole plate only counts and lengths are kept.
    let output = always_gz(&params.output);
    let mut table = BlockedTable::create(&output)?;
    let mut piece = Piece::default();
    let mut lengths: HashMap<i64, Vec<f64>> = HashMap::new();
    let mut of_wells: HashMap<i64, WellReads> = HashMap::new();
    let mut written = 0usize;
    let mut wells_written: HashSet<i64> = HashSet::new();
    // Reads per donor, in the order in which the donors first occur.
    let mut per_case: Vec<(String, usize)> = Vec::new();
    let mut case_at: HashMap<String, usize> = HashMap::new();
    let mut read_files = ReadFiles::new(
        files[0],
        params.split,
        params.save_unassigned.then_some(params.output.as_path()),
    );
    let mut counts = Counts::default();
    let mut per_file: Vec<Counts> = Vec::new();
    for (file, array_index) in files.iter().zip(&array_indices) {
        let of_file = demultiplex(
            file,
            &params.indices,
            array_index,
            params.min_length,
            params.max_expected_errors,
            &mut read_files,
            |read| {
                lengths
                    .entry(read.well)
                    .or_default()
                    .push(read.sequence.len() as f64);
                of_wells.entry(read.well).or_default().add(&read);
                if let Some(regex) = &keep_case {
                    if !regex.is_match(read.case).unwrap_or(false) {
                        return Ok(());
                    }
                }
                written += 1;
                wells_written.insert(read.well);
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

    if let Some(pattern) = &params.case_filter_regex {
        info!("Filtering cases with regex: {pattern}");
        info!("Filtered from {} to {written} rows", counts.assigned);
    }

    info!("Demultiplexing summary:");
    info!("  - Total sequences: {written}");
    info!("  - Unique cases: {}", per_case.len());
    info!("  - Unique wells: {}", wells_written.len());

    let mut log_path = params.output.as_os_str().to_os_string();
    log_path.push(".log");
    let stats = if counts.assigned == 0 {
        Frame::from_columns([
            ("well", Column::Int(Vec::new())),
            ("total", Column::Int(Vec::new())),
            ("short", Column::Int(Vec::new())),
        ])?
    } else {
        well_statistics(&lengths, &of_wells, &read_sheet(&params.indices)?)?
    };
    write_tsv(Path::new(&log_path), &stats)?;
    // What became of the reads, as a table beside the output: for a
    // page or a script to read.
    write_tsv(&outcomes_path(&params.output), &counts.outcomes_table()?)?;

    per_case.sort_by_key(|(_, count)| std::cmp::Reverse(*count));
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
