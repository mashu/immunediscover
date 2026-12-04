//! `preprocess merge-pairs`: one read from the two reads of each pair.
//!
//! The two files of a paired-end run hold the same fragments read from
//! both ends. Pairs are read side by side, merged on all processors
//! ([`crate::pairs`]) and written in the order of the input.

use std::io::Write;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::io::compress;
use crate::io::fasta::identifier_of;
use crate::io::fastq::{FastqReader, FastqRecord};
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::logging::Progress;
use crate::pairs::expected::{annotated, expected_errors};
use crate::pairs::merge::{is_quality_line, REASONS};
use crate::pairs::quality::{HIGHEST, OFFSET};
use crate::pairs::{Merger, Outcome, Report, Settings};
use crate::{info, warn};

/// Pairs merged in one go; decides memory use, not the result.
const BATCH: usize = 1 << 14;

/// Parameters of the merge-pairs command.
#[derive(Debug, Clone)]
pub struct MergePairsParams {
    /// First reads of the pairs (R1).
    pub forward: PathBuf,
    /// Second reads of the pairs (R2), in the same order.
    pub reverse: PathBuf,
    /// Merged reads; the ending decides between FASTQ and FASTA.
    pub output: PathBuf,
    pub settings: Settings,
    /// Use only the first pairs (0 = all).
    pub max_reads: usize,
    /// Add `;ee=<expected errors>;` to the name of every merged read.
    pub expected_errors_in_name: bool,
}

/// Whether the merged reads keep their qualities.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layout {
    Fastq,
    Fasta,
}

/// The layout and compression an output name asks for.
pub fn layout_of(output: &Path) -> Result<(Layout, bool)> {
    let name = output
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    let (name, gzip) = match name.strip_suffix(".gz") {
        Some(rest) => (rest.to_string(), true),
        None => (name, false),
    };
    let ending = name.rsplit_once('.').map(|(_, ending)| ending);
    match ending {
        Some("fastq" | "fq") => Ok((Layout::Fastq, gzip)),
        Some("fasta" | "fa" | "fna") => Ok((Layout::Fasta, gzip)),
        _ => Err(Error::Inputs {
            problems: vec![format!(
                "{} (output): the ending of the name decides what is written. Use .fastq to keep the qualities or .fasta for the sequences alone; add .gz for a compressed file (for example merged.fastq.gz)",
                output.display()
            )],
            misplaced: false,
        }),
    }
}

/// Whether two read names belong to one pair: the same up to the first
/// space, or differing in one character that is 1 in the first and 2 (or
/// 3) in the second file, as in `read/1` and `read/2`.
fn names_pair_up(forward: &str, reverse: &str) -> bool {
    let (forward, reverse) = (forward.as_bytes(), reverse.as_bytes());
    if forward.len() != reverse.len() {
        return false;
    }
    let mut differing = forward.iter().zip(reverse).filter(|(a, b)| a != b);
    matches!(
        (differing.next(), differing.next()),
        (None, _) | (Some((b'1', b'2' | b'3')), None)
    )
}

/// What became of all pairs.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Summary {
    pub pairs: usize,
    /// Pairs by outcome: merged first, then the reasons in the order they
    /// are checked ([`REASONS`]).
    pub by_outcome: [usize; REASONS.len() + 1],
    pub forward_tails_cut: usize,
    pub reverse_tails_cut: usize,
    /// Merged pairs in which a read ran past the start of the other.
    pub staggered: usize,
    /// Merged pairs whose reads agree at every base of the overlap.
    pub without_differences: usize,
    /// Merged reads by length.
    pub lengths: Vec<usize>,
    /// Merged pairs by length of the overlap.
    pub overlaps: Vec<usize>,
    /// Expected errors of all merged reads together.
    pub expected_errors: f64,
    /// The pairs that overlap, by the length of the merged read:
    /// `by_length[n]` for a merged read of `n` bases.
    pub by_length: Vec<AtLength>,
    /// The bases of the merged reads by their place in the read:
    /// `by_position[n]` for base `n + 1`.
    pub by_position: Vec<AtPosition>,
}

/// The bases that the merged reads have at one place.
#[derive(Debug, Clone, PartialEq)]
pub struct AtPosition {
    /// Merged reads by the quality of their base here: `qualities[q]`
    /// reads with quality `q`.
    pub qualities: Vec<usize>,
    /// Merged reads in which this base lies in the overlap: it was read
    /// twice.
    pub read_twice: usize,
}

impl Default for AtPosition {
    fn default() -> Self {
        AtPosition {
            qualities: vec![0; HIGHEST_QUALITY + 1],
            read_twice: 0,
        }
    }
}

impl AtPosition {
    /// Merged reads that are long enough to have a base here.
    pub fn reads(&self) -> usize {
        self.qualities.iter().sum()
    }

    /// The quality below which `share` of the reads lie.
    pub fn quantile(&self, share: f64) -> usize {
        let reads = self.reads();
        let wanted = (share * reads as f64).ceil().max(1.0) as usize;
        let mut seen = 0;
        for (quality, count) in self.qualities.iter().enumerate() {
            seen += count;
            if seen >= wanted && *count > 0 {
                return quality;
            }
        }
        0
    }

    /// Mean quality, and the mean probability that the base is wrong.
    pub fn means(&self) -> (f64, f64) {
        let reads = self.reads().max(1) as f64;
        let quality: f64 = self
            .qualities
            .iter()
            .enumerate()
            .map(|(quality, count)| quality as f64 * *count as f64)
            .sum();
        let wrong: f64 = self
            .qualities
            .iter()
            .enumerate()
            .map(|(quality, count)| 10f64.powf(-(quality as f64) / 10.0) * *count as f64)
            .sum();
        (quality / reads, wrong / reads)
    }
}

/// The highest quality a base can have.
const HIGHEST_QUALITY: usize = HIGHEST as usize;

/// The columns of the table of bases by their place in the merged read.
pub const POSITION_COLUMNS: [&str; 10] = [
    "position",
    "reads",
    "read_twice",
    "quality_mean",
    "quality_p10",
    "quality_p25",
    "quality_median",
    "quality_p75",
    "quality_p90",
    "error_probability",
];

/// The pairs whose merged read has one length: the longer the reads
/// overlap, the shorter it is.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct AtLength {
    /// Pairs that were merged, and pairs that overlap this way but were
    /// left out because their reads differ too much.
    pub merged: usize,
    pub not_merged_for_differences: usize,
    /// Over the merged pairs: the bases both reads cover, the bases on
    /// which they differ, and the expected errors of the merged reads.
    pub overlap: usize,
    pub differences: usize,
    pub expected_errors: f64,
    /// Merged pairs whose reads agree at every base of the overlap, and
    /// merged reads with at most one expected error.
    pub without_differences: usize,
    pub at_most_one_expected_error: usize,
}

/// The columns of the table of pairs by length of the merged read.
pub const LENGTH_COLUMNS: [&str; 8] = [
    "merged_length",
    "merged",
    "not_merged_for_differences",
    "overlap_mean",
    "differences_mean",
    "without_differences",
    "expected_errors_mean",
    "expected_errors_at_most_1",
];

/// Where the three tables of a run are written: the name of the output
/// followed by `.pairs.tsv` (what became of the pairs), `.lengths.tsv`
/// (the pairs by length of the merged read) and `.qualities.tsv` (the
/// qualities of the merged reads, base by base).
pub fn table_paths(output: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let with = |ending: &str| {
        let mut path = output.as_os_str().to_os_string();
        path.push(ending);
        PathBuf::from(path)
    };
    (
        with(".pairs.tsv"),
        with(".lengths.tsv"),
        with(".qualities.tsv"),
    )
}

fn count_at(counts: &mut Vec<usize>, at: usize) {
    if counts.len() <= at {
        counts.resize(at + 1, 0);
    }
    counts[at] += 1;
}

/// The middle value of counts by value (`counts[v]` items of value `v`).
fn median_of_counts(counts: &[usize]) -> usize {
    let total: usize = counts.iter().sum();
    let mut seen = 0;
    for (value, count) in counts.iter().enumerate() {
        seen += count;
        if 2 * seen >= total && *count > 0 {
            return value;
        }
    }
    0
}

impl Summary {
    pub fn merged(&self) -> usize {
        self.by_outcome[0]
    }

    fn add(&mut self, report: &Report) {
        self.pairs += 1;
        self.by_outcome[report.outcome.index()] += 1;
        self.forward_tails_cut += usize::from(report.forward_tail_cut);
        self.reverse_tails_cut += usize::from(report.reverse_tail_cut);
        if let Outcome::Merged(merged) = &report.outcome {
            self.staggered += usize::from(merged.staggered);
            self.without_differences += usize::from(merged.differences == 0);
            count_at(&mut self.lengths, merged.sequence.len());
            count_at(&mut self.overlaps, merged.overlap);
            let at = self.at_length(merged.sequence.len());
            at.merged += 1;
            at.overlap += merged.overlap;
            at.differences += merged.differences;
            at.without_differences += usize::from(merged.differences == 0);
            if self.by_position.len() < merged.quality.len() {
                self.by_position
                    .resize(merged.quality.len(), AtPosition::default());
            }
            let twice = merged.overlap_start..merged.overlap_start + merged.overlap;
            for (place, quality) in merged.quality.iter().enumerate() {
                let at = &mut self.by_position[place];
                let quality = usize::from(quality.saturating_sub(OFFSET)).min(HIGHEST_QUALITY);
                at.qualities[quality] += 1;
                at.read_twice += usize::from(twice.contains(&place));
            }
        }
        if let Some(differing) = &report.differing {
            self.at_length(differing.length).not_merged_for_differences += 1;
        }
    }

    fn at_length(&mut self, length: usize) -> &mut AtLength {
        if self.by_length.len() <= length {
            self.by_length.resize(length + 1, AtLength::default());
        }
        &mut self.by_length[length]
    }

    /// Count the expected errors of a merged read of this length.
    fn add_expected_errors(&mut self, length: usize, expected: f64) {
        self.expected_errors += expected;
        let at = self.at_length(length);
        at.expected_errors += expected;
        at.at_most_one_expected_error += usize::from(expected <= 1.0);
    }

    /// What became of the pairs, as a table: `outcome`, `pairs`, `share`.
    pub fn outcomes_table(&self) -> Result<Frame> {
        let mut rows = vec![("merged", self.merged())];
        for reason in &REASONS {
            let count = self.by_outcome[reason.index()];
            if count > 0 {
                rows.push((reason.in_words(), count));
            }
        }
        Frame::from_columns([
            (
                "outcome",
                Column::from_strings(rows.iter().map(|(outcome, _)| *outcome)),
            ),
            (
                "pairs",
                Column::from_ints(rows.iter().map(|(_, pairs)| *pairs as i64)),
            ),
            (
                "share",
                Column::from_floats(
                    rows.iter().map(|(_, pairs)| {
                        round_digits(*pairs as f64 / self.pairs.max(1) as f64, 4)
                    }),
                ),
            ),
        ])
    }

    /// The qualities of the merged reads, base by base
    /// ([`POSITION_COLUMNS`]): one row for every place up to the end of
    /// the longest merged read.
    pub fn qualities_table(&self) -> Result<Frame> {
        let places = &self.by_position;
        let ints = |of: &dyn Fn(&AtPosition) -> usize| {
            Column::from_ints(places.iter().map(|at| of(at) as i64))
        };
        Frame::from_columns([
            (
                "position",
                Column::from_ints((1..=places.len()).map(|place| place as i64)),
            ),
            ("reads", ints(&|at| at.reads())),
            ("read_twice", ints(&|at| at.read_twice)),
            (
                "quality_mean",
                Column::from_floats(places.iter().map(|at| round_digits(at.means().0, 2))),
            ),
            ("quality_p10", ints(&|at| at.quantile(0.1))),
            ("quality_p25", ints(&|at| at.quantile(0.25))),
            ("quality_median", ints(&|at| at.quantile(0.5))),
            ("quality_p75", ints(&|at| at.quantile(0.75))),
            ("quality_p90", ints(&|at| at.quantile(0.9))),
            (
                "error_probability",
                Column::from_floats(places.iter().map(|at| round_digits(at.means().1, 6))),
            ),
        ])
    }

    /// The pairs that overlap by length of the merged read
    /// ([`LENGTH_COLUMNS`]): one row for every length that occurs.
    pub fn lengths_table(&self) -> Result<Frame> {
        let rows: Vec<(usize, &AtLength)> = self
            .by_length
            .iter()
            .enumerate()
            .filter(|(_, at)| at.merged + at.not_merged_for_differences > 0)
            .collect();
        let counts = |of: &dyn Fn(&AtLength) -> usize| {
            Column::from_ints(rows.iter().map(|(_, at)| of(at) as i64))
        };
        // Means over the merged pairs; empty where none was merged.
        let means = |of: &dyn Fn(&AtLength) -> f64, digits: i32| {
            Column::Float(
                rows.iter()
                    .map(|(_, at)| {
                        (at.merged > 0).then(|| round_digits(of(at) / at.merged as f64, digits))
                    })
                    .collect(),
            )
        };
        Frame::from_columns([
            (
                "merged_length",
                Column::from_ints(rows.iter().map(|(length, _)| *length as i64)),
            ),
            ("merged", counts(&|at| at.merged)),
            (
                "not_merged_for_differences",
                counts(&|at| at.not_merged_for_differences),
            ),
            ("overlap_mean", means(&|at| at.overlap as f64, 1)),
            ("differences_mean", means(&|at| at.differences as f64, 2)),
            ("without_differences", counts(&|at| at.without_differences)),
            ("expected_errors_mean", means(&|at| at.expected_errors, 4)),
            (
                "expected_errors_at_most_1",
                counts(&|at| at.at_most_one_expected_error),
            ),
        ])
    }

    /// What happened to the pairs, as a chart: merged first, then every
    /// reason that occurred.
    pub fn outcomes_chart(&self) -> Bars {
        let share = |count: usize| format!("{:.1} %", percent(count, self.pairs));
        let mut bars = vec![Bar::new("merged", self.merged()).note(share(self.merged()))];
        for reason in &REASONS {
            let count = self.by_outcome[reason.index()];
            if count > 0 {
                bars.push(Bar::new(reason.in_words(), count).note(share(count)));
            }
        }
        Bars::new(
            format!(
                "What became of the read pairs ({} pairs)",
                with_thousands(self.pairs)
            ),
            bars,
        )
    }

    /// Lengths of the merged reads in at most a dozen classes.
    pub fn lengths_chart(&self) -> Option<Bars> {
        let shortest = self.lengths.iter().position(|count| *count > 0)?;
        let longest = self.lengths.len() - 1;
        let width = [1, 2, 5, 10, 20, 25, 50, 100, 200, 500, 1000]
            .into_iter()
            .find(|width| (longest / width) - (shortest / width) < 12)
            .unwrap_or(1000);
        let bars = (shortest / width..=longest / width)
            .map(|class| {
                let from = class * width;
                let to = (from + width - 1).min(self.lengths.len() - 1);
                let count: usize = self.lengths[from..=to].iter().sum();
                let label = if width == 1 {
                    from.to_string()
                } else {
                    format!("{from}-{}", from + width - 1)
                };
                // Beside the reads of a class: how sure they are.
                let mut class = AtLength::default();
                for at in self.by_length.iter().take(to + 1).skip(from) {
                    class.merged += at.merged;
                    class.not_merged_for_differences += at.not_merged_for_differences;
                    class.overlap += at.overlap;
                    class.expected_errors += at.expected_errors;
                }
                let bar = Bar::new(label, count);
                if class.merged == 0 {
                    return bar;
                }
                bar.note(format!(
                    "overlap {:.0}, {:.2} expected errors, {:.0} % merged",
                    class.overlap as f64 / class.merged as f64,
                    class.expected_errors / class.merged as f64,
                    percent(
                        class.merged,
                        class.merged + class.not_merged_for_differences
                    )
                ))
            })
            .collect();
        Some(Bars::new(
            "Length of the merged reads (bases); beside each: the mean overlap, the mean expected errors of a merged read, and the share of the pairs overlapping this way that were merged".to_string(),
            bars,
        ))
    }
}

fn percent(part: usize, whole: usize) -> f64 {
    if whole == 0 {
        0.0
    } else {
        100.0 * part as f64 / whole as f64
    }
}

/// Reads the two files side by side.
struct PairReader<'a> {
    forward: FastqReader,
    reverse: FastqReader,
    forward_path: &'a Path,
    reverse_path: &'a Path,
}

impl<'a> PairReader<'a> {
    fn open(forward: &'a Path, reverse: &'a Path) -> Result<Self> {
        Ok(PairReader {
            forward: FastqReader::open(forward)?,
            reverse: FastqReader::open(reverse)?,
            forward_path: forward,
            reverse_path: reverse,
        })
    }

    /// Read the next pair; `false` when both files have ended.
    fn read_into(&mut self, pair: &mut (FastqRecord, FastqRecord)) -> Result<bool> {
        let has_forward = self.forward.read_into(&mut pair.0)?;
        let has_reverse = self.reverse.read_into(&mut pair.1)?;
        let number = self.forward.records_read().max(self.reverse.records_read());
        let unequal = |shorter: &Path, longer: &Path, reads: usize| {
            Error::parse(
                shorter,
                format!(
                    "the file ends after {} {}, but {} has more. The two files must hold the two reads of the same pairs, in the same order; one of them may be incomplete, or they are not from the same run",
                    with_thousands(reads),
                    if reads == 1 { "read" } else { "reads" },
                    longer.display()
                ),
            )
        };
        match (has_forward, has_reverse) {
            (false, false) => return Ok(false),
            (true, false) => {
                return Err(unequal(
                    self.reverse_path,
                    self.forward_path,
                    self.reverse.records_read(),
                ))
            }
            (false, true) => {
                return Err(unequal(
                    self.forward_path,
                    self.reverse_path,
                    self.forward.records_read(),
                ))
            }
            (true, true) => {}
        }
        if !names_pair_up(pair.0.identifier(), pair.1.identifier()) {
            return Err(Error::parse(
                self.reverse_path,
                format!(
                    "read {number} is named '{}', but read {number} of {} is named '{}'. The two files must hold the two reads of the same pairs, in the same order",
                    pair.1.identifier(),
                    self.forward_path.display(),
                    pair.0.identifier()
                ),
            ));
        }
        for (record, path) in [
            (&mut pair.0, self.forward_path),
            (&mut pair.1, self.reverse_path),
        ] {
            if !is_quality_line(record.quality.as_bytes()) {
                return Err(Error::parse(
                    path,
                    format!(
                        "read {number}: the quality line holds a character that stands for no quality. Qualities are expected as in files from Illumina instruments since 2011 (characters from '!' on)"
                    ),
                ));
            }
            record.sequence.make_ascii_uppercase();
        }
        Ok(true)
    }
}

fn write_read(
    out: &mut dyn Write,
    layout: Layout,
    name: &str,
    sequence: &[u8],
    quality: &[u8],
) -> std::io::Result<()> {
    let mark: &[u8] = match layout {
        Layout::Fastq => b"@",
        Layout::Fasta => b">",
    };
    out.write_all(mark)?;
    out.write_all(name.as_bytes())?;
    out.write_all(b"\n")?;
    out.write_all(sequence)?;
    if layout == Layout::Fastq {
        out.write_all(b"\n+\n")?;
        out.write_all(quality)?;
    }
    out.write_all(b"\n")
}

/// Merge the pairs of two files into `output`. When this fails after the
/// output was started, the output is removed: a file that holds part of
/// the reads would look like a result.
pub fn merge_pairs(params: &MergePairsParams) -> Result<Summary> {
    let (layout, gzip) = layout_of(&params.output)?;
    let reader = PairReader::open(&params.forward, &params.reverse)?;
    let out = compress::create(&params.output, gzip)?;
    let result = merge_all(params, reader, out, layout);
    if result.is_err() {
        // Best effort; the failure itself is what is reported.
        let _ = std::fs::remove_file(&params.output);
    }
    result
}

fn merge_all(
    params: &MergePairsParams,
    mut reader: PairReader,
    mut out: Box<dyn Write + Send>,
    layout: Layout,
) -> Result<Summary> {
    let failed = |e: std::io::Error| Error::io(&params.output, e);

    // One merger is made and copied for every thread: the copies share
    // the table of qualities, which takes thousands of logarithms to fill.
    let merger = Merger::new(&params.settings);
    let mut summary = Summary::default();
    let mut batch: Vec<(FastqRecord, FastqRecord)> = Vec::new();
    let progress = Progress::new("Merging", "Merged", "pairs", 0);
    let limit = if params.max_reads == 0 {
        usize::MAX
    } else {
        params.max_reads
    };
    loop {
        // Records are reused between rounds to spare their memory.
        let mut filled = 0;
        while filled < BATCH && summary.pairs + filled < limit {
            if batch.len() == filled {
                batch.push(Default::default());
            }
            if !reader.read_into(&mut batch[filled])? {
                break;
            }
            filled += 1;
        }
        if filled == 0 {
            break;
        }
        let reports: Vec<Report> = batch[..filled]
            .par_iter()
            .map_init(
                || merger.clone(),
                |merger, (forward, reverse)| {
                    merger.merge(
                        forward.sequence.as_bytes(),
                        forward.quality.as_bytes(),
                        reverse.sequence.as_bytes(),
                        reverse.quality.as_bytes(),
                    )
                },
            )
            .collect();
        for (report, (forward, _)) in reports.iter().zip(&batch) {
            summary.add(report);
            if let Outcome::Merged(merged) = &report.outcome {
                let expected = expected_errors(&merged.quality);
                summary.add_expected_errors(merged.sequence.len(), expected);
                let name = identifier_of(&forward.description);
                let with_errors;
                let name = if params.expected_errors_in_name {
                    with_errors = annotated(name, expected);
                    with_errors.as_str()
                } else {
                    name
                };
                write_read(&mut *out, layout, name, &merged.sequence, &merged.quality)
                    .map_err(failed)?;
            }
        }
        progress.add(filled);
    }
    progress.finish();
    out.flush().map_err(failed)?;
    Ok(summary)
}

/// From this share of the pairs on, the pairs that overlap but differ
/// too much are worth a line of their own: they could be merged.
const WORTH_MERGING: f64 = 0.05;

/// Say how the pairs that were left out for their differences can be
/// merged, when they are many. Other programs (PEAR, for one) merge such
/// pairs; here the two limits decide.
fn advise_on_differences(summary: &Summary, settings: &Settings) {
    let differing = summary.by_outcome[Outcome::TooManyDifferences.index()];
    if summary.pairs == 0 || (differing as f64) < WORTH_MERGING * summary.pairs as f64 {
        return;
    }
    info!(
        "{} pairs ({:.1} %) overlap but were not merged: their reads differ at more than {} bases or on more than {:.0} % of the overlap. With long overlaps the poor ends of both reads lie in the overlap, and such pairs are many. To merge more of them, raise --max-differences and lower --min-identity. For example, --max-differences 1000 --min-identity 0.8 leaves the share of the overlap as the only limit. Where the two reads differ, the base of higher quality is kept and its quality is lowered",
        with_thousands(differing),
        percent(differing, summary.pairs),
        settings.max_differences,
        100.0 * (1.0 - settings.min_identity)
    );
}

/// Say what stands in the way when few pairs could be merged.
fn advise(summary: &Summary) {
    if summary.pairs == 0 || 2 * summary.merged() >= summary.pairs {
        return;
    }
    let (most, reason) = REASONS
        .iter()
        .map(|reason| (summary.by_outcome[reason.index()], reason))
        .max_by_key(|(count, _)| *count)
        .expect("there are reasons");
    let hint = match reason {
        Outcome::NoOverlap | Outcome::OverlapTooShort => {
            "The fragments may be longer than the two reads together, so that the reads do not meet; or the two files are not the two reads of the same run"
        }
        Outcome::TooManyDifferences => {
            "The ends of the reads disagree where they overlap, which points to low quality towards the read ends. --max-differences and --min-identity decide how much is allowed"
        }
        Outcome::ForwardTooShort | Outcome::ReverseTooShort => {
            "Many reads are of low quality from early on, so that little is left once the end is cut off. --min-length decides how short a read may be"
        }
        Outcome::MergedTooShort | Outcome::MergedTooLong => {
            "Most merged reads are outside the lengths asked for with --min-merged-length and --max-merged-length"
        }
        Outcome::LowQuality => "Most merged reads hold a base below --min-quality",
        Outcome::Staggered => {
            "In most pairs a read runs past the start of the other: the fragments are shorter than the reads. Without --discard-staggered such pairs are merged"
        }
        Outcome::Merged(_) => unreachable!("merged is not a reason"),
    };
    warn!(
        "Only {:.0} % of the pairs were merged; the most frequent reason ({}, {:.0} % of the pairs): {}. {hint}",
        percent(summary.merged(), summary.pairs),
        with_thousands(most),
        percent(most, summary.pairs),
        reason.in_words()
    );
}

/// Run the command: check the files, merge, report.
pub fn run(params: &MergePairsParams) -> Result<()> {
    layout_of(&params.output)?;
    inputs::check(&[
        Input::fastq(&params.forward, "first reads of the pairs (R1)"),
        Input::fastq(&params.reverse, "second reads of the pairs (R2)"),
    ])?;
    inputs::check_output(&params.output, &[&params.forward, &params.reverse])?;
    let same_file = match (params.forward.canonicalize(), params.reverse.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => params.forward == params.reverse,
    };
    if same_file {
        return Err(Error::Inputs {
            problems: vec![format!(
                "{}: this file is given for both reads of the pairs. Give the file with the first reads (R1) and the file with the second reads (R2)",
                params.forward.display()
            )],
            misplaced: false,
        });
    }

    info!(
        "Merging the read pairs of {} and {}",
        params.forward.display(),
        params.reverse.display()
    );
    let summary = merge_pairs(params)?;
    // What became of the pairs and how sure the merged reads are, as
    // tables beside the output: for a page or a script to read.
    let (pairs_table, lengths_table, qualities_table) = table_paths(&params.output);
    write_tsv(&pairs_table, &summary.outcomes_table()?)?;
    write_tsv(&lengths_table, &summary.lengths_table()?)?;
    write_tsv(&qualities_table, &summary.qualities_table()?)?;
    if summary.pairs == 0 {
        warn!("The files hold no reads; nothing was merged.");
        return Ok(());
    }

    summary.outcomes_chart().show();
    if summary.merged() > 0 {
        info!(
            "Merged reads: median length {} bases; the two reads overlap by {} bases (median) and agree at every base of the overlap in {:.0} % of the pairs",
            median_of_counts(&summary.lengths),
            median_of_counts(&summary.overlaps),
            percent(summary.without_differences, summary.merged())
        );
        info!(
            "Expected errors per merged read: {:.2} on average",
            summary.expected_errors / summary.merged() as f64
        );
        if summary.staggered > 0 {
            info!(
                "In {} merged pairs ({:.1} %) a read ran past the start of the other; the ends that stuck out were left out",
                with_thousands(summary.staggered),
                percent(summary.staggered, summary.merged())
            );
        }
        if let Some(chart) = summary.lengths_chart() {
            chart.show();
        }
    }
    advise(&summary);
    advise_on_differences(&summary, &params.settings);
    if layout_of(&params.output)?.0 == Layout::Fasta && !params.expected_errors_in_name {
        info!(
            "The output holds no qualities. To keep the expected errors of each read, add --expected-errors-in-name"
        );
    }
    info!(
        "{} merged reads written to {}",
        with_thousands(summary.merged()),
        params.output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_ending_of_the_output_decides_the_layout() {
        let layout = |name: &str| layout_of(Path::new(name)).ok();
        assert_eq!(layout("m.fastq"), Some((Layout::Fastq, false)));
        assert_eq!(layout("m.fq.gz"), Some((Layout::Fastq, true)));
        assert_eq!(layout("run1.merged.FASTA"), Some((Layout::Fasta, false)));
        assert_eq!(layout("m.fa.gz"), Some((Layout::Fasta, true)));
        assert_eq!(layout("m.fna"), Some((Layout::Fasta, false)));
        assert_eq!(layout("merged"), None);
        assert_eq!(layout("merged.tsv"), None);
        assert_eq!(layout("merged.gz"), None);
        let message = layout_of(Path::new("merged.txt")).unwrap_err().to_string();
        assert!(
            message.contains(".fastq") && message.contains(".fasta"),
            "{message}"
        );
    }

    #[test]
    fn names_of_a_pair_agree_or_differ_in_the_read_number() {
        assert!(names_pair_up(
            "M01:1:000:1:1101:15:13",
            "M01:1:000:1:1101:15:13"
        ));
        assert!(names_pair_up("read7/1", "read7/2"));
        assert!(names_pair_up("read7.1", "read7.3"));
        assert!(!names_pair_up("read7/2", "read7/1"));
        assert!(!names_pair_up("read7", "read8"));
        assert!(!names_pair_up("read7", "read71"));
        assert!(!names_pair_up("r1/1", "r2/2"));
    }

    #[test]
    fn the_tables_have_the_columns_that_are_documented() {
        let summary = Summary::default();
        assert_eq!(summary.qualities_table().unwrap().names(), POSITION_COLUMNS);
        assert_eq!(summary.lengths_table().unwrap().names(), LENGTH_COLUMNS);
    }

    #[test]
    fn the_middle_value_is_found_from_counts() {
        assert_eq!(median_of_counts(&[0, 0, 3, 0, 1]), 2);
        assert_eq!(median_of_counts(&[0, 1, 0, 0, 1, 1]), 4);
        assert_eq!(median_of_counts(&[]), 0);
    }

    #[test]
    fn lengths_are_shown_in_a_dozen_classes_at_most() {
        let mut summary = Summary::default();
        for (length, count) in [(301, 2), (352, 10), (410, 5), (599, 1)] {
            for _ in 0..count {
                count_at(&mut summary.lengths, length);
            }
        }
        let lines = summary.lengths_chart().unwrap().plain_lines();
        assert!(lines.len() <= 13, "{lines:?}");
        assert!(
            lines
                .iter()
                .any(|l| l.contains("350-374") && l.ends_with("10")),
            "{lines:?}"
        );
        assert!(
            lines
                .iter()
                .any(|l| l.contains("300-324") && l.ends_with('2')),
            "{lines:?}"
        );
        assert_eq!(Summary::default().lengths_chart(), None);

        let mut one = Summary::default();
        count_at(&mut one.lengths, 250);
        count_at(&mut one.lengths, 252);
        let lines = one.lengths_chart().unwrap().plain_lines();
        assert_eq!(lines.len(), 4, "{lines:?}");
    }
}
