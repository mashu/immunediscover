//! `preprocess demultiplex`: assign reads to plate wells and donors by
//! their forward and reverse index sequences.

use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use super::pattern::{compile, Anchored};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame, SortKey};
use crate::io::fastq::FastqRecord;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::reads::for_each_read;
use crate::io::tsv::{read_table, write_tsv, write_tsv_gz, ReadOptions};
use crate::io::{compress, fastq};
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::pairs::expected::{annotation_of, expected_errors};
use crate::pairs::merge::is_quality_line;
use crate::seq::dna::reverse_complement;
use crate::stats::{mean, sample_std};
use crate::{info, warn};

const INDEX_COLUMNS: [&str; 3] = ["forward_index", "reverse_index", "case"];

/// Parameters of the demultiplex command.
#[derive(Debug, Clone)]
pub struct DemultiplexParams {
    pub fastq: PathBuf,
    pub indices: PathBuf,
    pub output: PathBuf,
    /// Reads shorter than this are dropped.
    pub min_length: usize,
    /// Also write one FASTQ per donor next to the input.
    pub split: bool,
    /// Optional array index expected after the first two bases.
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
/// `preprocess merge-pairs --expected-errors-in-name` write it).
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

/// One row of the index sheet.
struct IndexPattern {
    forward: Anchored,
    reverse: Anchored,
    case: String,
}

fn load_patterns(path: &Path, array_index: &str) -> Result<Vec<IndexPattern>> {
    let options = ReadOptions::default().text_column("case");
    let sheet = read_table(path, &options)?;
    if sheet.names() != INDEX_COLUMNS {
        return Err(Error::parse(
            path,
            format!(
                "the index sheet must have exactly the columns {}, in this order; it has: {}",
                INDEX_COLUMNS.join(", "),
                sheet.names().join(", ")
            ),
        ));
    }
    info!("Loaded {} indices", sheet.nrows());
    let text =
        |name: &str, row: usize| -> Result<String> { Ok(sheet.value(row, name)?.julia_string()) };
    (0..sheet.nrows())
        .map(|row| {
            let forward = text("forward_index", row)?;
            let forward = if array_index.is_empty() {
                Anchored::prefix(&forward)?
            } else {
                Anchored::prefix(&format!("^.{{2}}{array_index}.{{24}}{forward}"))?
            };
            Ok(IndexPattern {
                forward,
                reverse: Anchored::suffix(&text("reverse_index", row)?)?,
                case: text("case", row)?,
            })
        })
        .collect()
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

/// Demultiplexed reads plus per-well statistics.
pub struct Demultiplexed {
    /// Columns `well`, `case`, `name`, `genomic_sequence`,
    /// `expected_errors`.
    pub reads: Frame,
    /// Per-well read count and length statistics.
    pub stats: Frame,
    /// What became of the reads.
    pub counts: Counts,
}

/// Assign every read of `fastq` to the first index pair it carries.
/// With `unassigned_next_to`, the reads that carry no pair of indices are
/// written next to that output (see [`unassigned_path`]).
pub fn demultiplex(
    fastq: &Path,
    indices: &Path,
    array_index: &str,
    min_length: usize,
    split: bool,
    unassigned_next_to: Option<&Path>,
    max_expected_errors: Option<f64>,
) -> Result<Demultiplexed> {
    let patterns = load_patterns(indices, array_index)?;
    let carries_indices = |sequence: &str| {
        patterns
            .iter()
            .any(|p| p.forward.matches_start(sequence) && p.reverse.matches_end(sequence))
    };
    let mut counts = Counts::default();
    let mut unassigned = unassigned_next_to.map(|output| UnassignedWriter::new(output, fastq));
    let mut wells: Vec<i64> = Vec::new();
    let mut cases: Vec<String> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut sequences: Vec<String> = Vec::new();
    let mut errors: Vec<Option<f64>> = Vec::new();
    let mut writers = split.then(|| SplitWriters::new(fastq));

    for_each_read(fastq, |record| {
        let sequence = record.sequence.as_str();
        counts.reads += 1;
        let Some((i, pattern)) = patterns.iter().enumerate().find(|(_, pattern)| {
            pattern.forward.matches_start(sequence) && pattern.reverse.matches_end(sequence)
        }) else {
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
                        "read {}: --max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name. Give the reads with their qualities (FASTQ), or write them with `preprocess merge-pairs --expected-errors-in-name`",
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
        errors.push(expected.map(|e| round_digits(e, EXPECTED_ERRORS_DIGITS)));
        wells.push(i as i64 + 1);
        cases.push(pattern.case.clone());
        names.push(record.identifier().to_string());
        sequences.push(sequence.to_string());
        if let Some(writers) = writers.as_mut() {
            writers.write(&pattern.case, record)?;
        }
        Ok(())
    })?;
    if let Some(writers) = writers {
        writers.finish()?;
    }
    if let Some(unassigned) = unassigned {
        unassigned.finish()?;
    }

    if wells.is_empty() {
        warn!("No read was given to a donor.");
        let empty_ints = || Column::Int(Vec::new());
        let empty_text = || Column::Str(Vec::new());
        return Ok(Demultiplexed {
            reads: Frame::from_columns([
                ("well", empty_ints()),
                ("case", empty_text()),
                ("name", empty_text()),
                ("genomic_sequence", empty_text()),
                ("expected_errors", Column::Float(Vec::new())),
            ])?,
            stats: Frame::from_columns([
                ("well", empty_ints()),
                ("total", empty_ints()),
                ("short", empty_ints()),
            ])?,
            counts,
        });
    }

    let reads = Frame::from_columns([
        ("well", Column::from_ints(wells)),
        ("case", Column::from_strings(cases)),
        ("name", Column::from_strings(names)),
        (
            "genomic_sequence",
            Column::from_strings(sequences.iter().map(String::as_str)),
        ),
        ("expected_errors", Column::Float(errors)),
    ])?;
    let stats = well_statistics(&reads, &sequences)?;
    Ok(Demultiplexed {
        reads,
        stats,
        counts,
    })
}

fn well_statistics(reads: &Frame, sequences: &[String]) -> Result<Frame> {
    let groups = reads.group_by(&["well"])?;
    let wells = reads.ints("well")?;
    let mut well = Vec::new();
    let mut count = Vec::new();
    let mut mean_length = Vec::new();
    let mut std_length = Vec::new();
    for rows in groups.iter() {
        let lengths: Vec<f64> = rows.iter().map(|&r| sequences[r].len() as f64).collect();
        well.push(wells[rows[0]].expect("well is never missing"));
        count.push(rows.len() as i64);
        mean_length.push(round_digits(mean(&lengths), 1));
        std_length.push(round_digits(sample_std(&lengths), 1));
    }
    Frame::from_columns([
        ("well", Column::from_ints(well)),
        ("count", Column::from_ints(count)),
        ("mean_length", Column::from_floats(mean_length)),
        ("std_length", Column::from_floats(std_length)),
    ])?
    .sorted(&[SortKey::asc("well")])
}

fn count_distinct(frame: &Frame, column: &str) -> Result<usize> {
    Ok(frame.unique_rows(&[column])?.len())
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
    inputs::check(&[
        Input::reads(&params.fastq, "reads of the sequencing run"),
        Input::table(&params.indices, "index sheet").columns(&INDEX_COLUMNS),
    ])?;
    inputs::check_output(&params.output, &[&params.fastq, &params.indices])?;
    info!("Demultiplexing");
    let Demultiplexed {
        mut reads,
        stats,
        counts,
    } = demultiplex(
        &params.fastq,
        &params.indices,
        &params.forward_array_index,
        params.min_length,
        params.split,
        params.save_unassigned.then_some(params.output.as_path()),
        params.max_expected_errors,
    )?;
    report_counts(&counts, params);

    if let Some(pattern) = &params.case_filter_regex {
        info!("Filtering cases with regex: {pattern}");
        let before = reads.nrows();
        let regex = compile(&format!("^(?:{pattern})"))?;
        let cases = reads.strs("case")?.to_vec();
        reads.retain_rows(|row| {
            cases[row]
                .as_deref()
                .is_some_and(|case| regex.is_match(case).unwrap_or(false))
        });
        info!("Filtered from {before} to {} rows", reads.nrows());
    }

    info!("Demultiplexing summary:");
    info!("  - Total sequences: {}", reads.nrows());
    info!("  - Unique cases: {}", count_distinct(&reads, "case")?);
    info!("  - Unique wells: {}", count_distinct(&reads, "well")?);

    let mut log_path = params.output.as_os_str().to_os_string();
    log_path.push(".log");
    write_tsv(Path::new(&log_path), &stats)?;

    let groups = reads.group_by(&["case"])?;
    let cases = reads.strs("case")?;
    let mut per_case: Vec<(String, usize)> = groups
        .iter()
        .map(|rows| (cases[rows[0]].clone().unwrap_or_default(), rows.len()))
        .collect();
    per_case.sort_by_key(|(_, count)| std::cmp::Reverse(*count));
    reads_per_donor(&per_case).show();

    let output = always_gz(&params.output);
    write_tsv_gz(&output, &reads)?;
    info!(
        "Demultiplexing data saved in compressed {} file",
        output.display()
    );
    Ok(())
}

/// Convert FASTA-style records into a FASTQ file with constant quality.
/// Used to build test inputs.
pub fn write_constant_quality_fastq(path: &Path, records: &[(String, String)]) -> Result<()> {
    let records: Vec<FastqRecord> = records
        .iter()
        .map(|(name, sequence)| FastqRecord {
            description: name.clone(),
            sequence: sequence.clone(),
            quality: "I".repeat(sequence.len()),
        })
        .collect();
    fastq::write_fastq(path, &records)
}
