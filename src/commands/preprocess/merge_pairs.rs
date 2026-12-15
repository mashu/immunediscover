//! `preprocess merge-pairs`: one read from the two reads of each pair.
//!
//! The two files of a paired-end run hold the same fragments read from
//! both ends. Pairs are read side by side, merged on all processors
//! ([`crate::pairs`]) and written in the order of the input.

use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::io::compress;
use crate::io::fasta::identifier_of;
use crate::io::fastq::{FastqReader, FastqRecord};
use crate::io::inputs::{self, Input};
use crate::io::reads::write_read;
use crate::io::tsv::write_tsv;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::logging::Progress;
use crate::pairs::expected::{annotated_as_merged, expected_errors};
use crate::pairs::limits::whole_percent;
use crate::pairs::merge::{complement, LaidOut, Placed, LOWEST_PERCENT, REASONS};
use crate::pairs::overlap::Place;
use crate::pairs::quality::{self, Qualities, HIGHEST};
use crate::pairs::{Merger, Outcome, Report, Settings};
use crate::{info, warn};

use super::{check_qualities, percent};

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
    /// Add what merging found to the name of every merged read: its
    /// expected errors, the length of the overlap and the number of
    /// bases on which the reads differed.
    pub annotate_names: bool,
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

/// Whether two read names, each up to its first space, belong to one
/// pair: they are the same, or they are the same up to a read number at
/// their end, which is 1 in the first file and 2 in the second (3 where
/// the second read of the pair is the third read of the run), as in
/// `read7/1` and `read7/2`. The number is the last character of the
/// name and stands after a character that is neither a letter nor a
/// digit; a number anywhere else is part of the name.
fn names_pair_up(forward: &str, reverse: &str) -> bool {
    if forward == reverse {
        return true;
    }
    match (forward.as_bytes(), reverse.as_bytes()) {
        ([name @ .., b'1'], [mate @ .., b'2' | b'3']) => {
            name == mate
                && name
                    .last()
                    .is_some_and(|before| !before.is_ascii_alphanumeric())
        }
        _ => false,
    }
}

/// The settings of a run as a table: `setting`, the name of the option,
/// and its `value`, empty for a limit that is not set. It says what
/// the other tables were counted with.
pub fn settings_table(settings: &Settings) -> Result<Frame> {
    let named = settings.named();
    Frame::from_columns([
        (
            "setting",
            Column::from_strings(named.iter().map(|(name, _)| *name)),
        ),
        (
            "value",
            Column::from_strings(named.iter().map(|(_, value)| value.clone())),
        ),
    ])
}

/// The table of what `--min-quality` would merge goes up to this
/// quality: the highest that is written for a merged base.
pub const HIGHEST_MIN_QUALITY: usize = 42;

/// How many pairs are kept as examples for one number of differing
/// bases, and the number from which pairs are taken together.
pub const SAMPLED_PAIRS: usize = 10;
pub const SAMPLED_UP_TO: usize = 50;

/// The columns of the table of sampled pairs.
pub const SAMPLED_COLUMNS: [&str; 13] = [
    "differences",
    "read",
    "outcome",
    "left_out_because",
    "overlap",
    "forward_overlap_start",
    "reverse_overlap_start",
    "forward_bases",
    "forward_qualities",
    "reverse_bases",
    "reverse_qualities",
    "merged_bases",
    "merged_qualities",
];

/// A pair kept as an example of how pairs are merged: its two reads
/// laid on each other and the merged read, written or not.
#[derive(Debug, Clone, PartialEq)]
pub struct SampledPair {
    /// A number that follows from the name of the read alone; the pairs
    /// with the lowest are kept, which is a sample that does not depend
    /// on the order of the reads or on the run.
    pub key: u64,
    pub name: String,
    pub outcome: &'static str,
    /// For a pair that was left out: which limit it misses, in words.
    pub left_out_because: String,
    pub placed: Placed,
    pub reads: LaidOut,
}

/// The number a read is sampled by: its name, hashed (FNV-1a) and mixed.
fn sampling_key(name: &str) -> u64 {
    let mut key = name.bytes().fold(0xcbf2_9ce4_8422_2325_u64, |key, byte| {
        (key ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    });
    key ^= key >> 30;
    key = key.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    key ^= key >> 27;
    key = key.wrapping_mul(0x94d0_49bb_1331_11eb);
    key ^ (key >> 31)
}

/// Quality characters as numbers with blanks between: `38 38 12`.
fn qualities_in_numbers(quality: &[u8]) -> String {
    let numbers: Vec<String> = quality
        .iter()
        .map(|character| quality::of(*character).to_string())
        .collect();
    numbers.join(" ")
}

/// What became of all pairs of a run, counted in every way the tables
/// and the report show it.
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
    /// Merged pairs by length of the overlap, and the pairs left out for
    /// their differences by the same.
    pub overlaps: Vec<usize>,
    pub overlaps_differing: Vec<usize>,
    /// The pairs that were merged or left out only for a base of low
    /// quality, by the lowest quality of a base of their merged read:
    /// `by_lowest_quality[q]` pairs have a base of quality `q` and none
    /// below.
    pub by_lowest_quality: Vec<usize>,
    /// The pairs that overlap, merged or left out for their
    /// differences, by the number of bases on which their reads differ:
    /// `by_differences[n]` holds the merged pairs and those left out.
    pub by_differences: Vec<(usize, usize)>,
    /// A few of these pairs with both reads, for every number of
    /// differing bases up to [`SAMPLED_UP_TO`], where the pairs that
    /// differ at more are taken together.
    pub sampled: Vec<Vec<SampledPair>>,
    /// Expected errors of all merged reads together.
    pub expected_errors: f64,
    /// The pairs that overlap, by the length of the merged read:
    /// `by_length[n]` for a merged read of `n` bases.
    pub by_length: Vec<AtLength>,
    /// The bases of the merged reads by their place in the read:
    /// `by_position[n]` for base `n + 1`.
    pub by_position: Vec<AtPosition>,
    /// The two reads of the pairs that overlap, merged or left out for
    /// their differences, each by its own cycle: `by_cycle[n]` for the
    /// base that a read shows at cycle `n + 1`.
    pub by_cycle: Vec<AtCycle>,
    /// The lowest share of the overlap, in whole per cent, that the run
    /// could be asked to merge with ([`Merger::lowest_percent`]): the
    /// table of the shares has no row below it.
    pub lowest_identity: usize,
    /// The pairs that overlap, by how much of the overlap agrees:
    /// `by_identity[n]` pairs agree on at least `100 - n` per cent of it,
    /// down to [`LOWEST_PERCENT`].
    pub by_identity: Vec<usize>,
    /// And the pairs among them that were merged.
    pub merged_by_identity: Vec<usize>,
    /// Of all pairs, those that a share of the overlap would merge as
    /// the only limit on the differences, the other settings as they
    /// are ([`Report::would_merge_at`]): `would_merge_by_identity[n]`
    /// for `100 - n` per cent.
    pub would_merge_by_identity: Vec<usize>,
}

/// The highest quality a base can have.
const HIGHEST_QUALITY: usize = HIGHEST as usize;

/// A base at which the two reads differ is settled when the base that is
/// kept gets at least this quality: one of the reads was sure enough to
/// leave less than one chance in a hundred that the kept base is wrong.
pub const SETTLED_QUALITY: u8 = 20;

/// The bases that one read of the pairs shows at one cycle. Every pair
/// whose reads overlap counts, also those left out for their
/// differences: they are the ones to look at when few pairs merge. A
/// base counts when it lies in the fragment; what runs past the start
/// of the other read does not.
#[derive(Debug, Clone, PartialEq)]
pub struct OfRead {
    /// The bases by quality: `qualities[q]` reads with quality `q`.
    pub qualities: Vec<usize>,
    /// Reads whose base here lies in the overlap: the other read shows
    /// a base of the same place.
    pub read_twice: usize,
    /// Of these, the reads whose base differs from that of the other
    /// read, and the sum of the qualities of their bases.
    pub differing: usize,
    pub differing_quality: u64,
    /// Of the differing reads, those whose base is kept as settled
    /// ([`SETTLED_QUALITY`]), and those that lose to a settled base of
    /// the other read: this read made the error. The rest stay unsure.
    pub kept: usize,
    pub lost: usize,
}

impl Default for OfRead {
    fn default() -> Self {
        OfRead {
            qualities: vec![0; HIGHEST_QUALITY + 1],
            read_twice: 0,
            differing: 0,
            differing_quality: 0,
            kept: 0,
            lost: 0,
        }
    }
}

/// The two reads at one cycle: the base the forward read shows at that
/// cycle, and the base the reverse read shows at the same cycle of its
/// own. The quality of a base depends on the cycle, so each read is
/// counted from its own first base, whatever the length of the fragment.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct AtCycle {
    pub forward: OfRead,
    pub reverse: OfRead,
}

/// What the table of the two reads says of one read at a cycle; the
/// names follow `forward_` or `reverse_`.
const OF_READ_COLUMNS: [&str; 12] = [
    "reads",
    "quality_mean",
    "quality_p10",
    "quality_p25",
    "quality_median",
    "quality_p75",
    "quality_p90",
    "read_twice",
    "differing",
    "differing_kept",
    "differing_lost",
    "differing_quality_mean",
];

/// The columns of the table of the two reads by cycle: `cycle`, then
/// [`OF_READ_COLUMNS`] for the forward read and for the reverse read.
pub fn reads_columns() -> Vec<String> {
    std::iter::once("read_position".to_string())
        .chain(["forward", "reverse"].into_iter().flat_map(|read| {
            OF_READ_COLUMNS
                .into_iter()
                .map(move |name| format!("{read}_{name}"))
        }))
        .collect()
}

/// How many bases counts by quality hold (`counts[q]` bases of quality `q`).
fn bases_in(counts: &[usize]) -> usize {
    counts.iter().sum()
}

/// The quality below which `share` of the bases lie.
fn quantile_in(counts: &[usize], share: f64) -> usize {
    let wanted = (share * bases_in(counts) as f64).ceil().max(1.0) as usize;
    let mut seen = 0;
    for (quality, count) in counts.iter().enumerate() {
        seen += count;
        if seen >= wanted && *count > 0 {
            return quality;
        }
    }
    0
}

/// Mean quality, and the mean probability that a base is wrong.
fn means_in(counts: &[usize]) -> (f64, f64) {
    let bases = bases_in(counts).max(1) as f64;
    let quality: f64 = counts
        .iter()
        .enumerate()
        .map(|(quality, count)| quality as f64 * *count as f64)
        .sum();
    let wrong: f64 = counts
        .iter()
        .enumerate()
        .map(|(quality, count)| {
            let quality = u8::try_from(quality).unwrap_or(HIGHEST);
            quality::error_probability(quality) * *count as f64
        })
        .sum();
    (quality / bases, wrong / bases)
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
        bases_in(&self.qualities)
    }

    /// The quality below which `share` of the reads lie.
    pub fn quantile(&self, share: f64) -> usize {
        quantile_in(&self.qualities, share)
    }

    /// Mean quality, and the mean probability that the base is wrong.
    pub fn means(&self) -> (f64, f64) {
        means_in(&self.qualities)
    }
}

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

/// Where the tables of a run are written: the name of the output
/// followed by an ending.
pub struct Tables {
    /// `.pairs.tsv`: what became of the pairs.
    pub pairs: PathBuf,
    /// `.settings.tsv`: the settings the pairs were merged with.
    pub settings: PathBuf,
    /// `.lengths.tsv`: the pairs by length of the merged read.
    pub lengths: PathBuf,
    /// `.qualities.tsv`: the qualities of the merged reads, base by base.
    pub qualities: PathBuf,
    /// `.two-reads.tsv`: the qualities of the two reads by cycle, and
    /// where they differ.
    pub two_reads: PathBuf,
    /// `.identities.tsv`: the pairs by how much of the overlap agrees.
    pub identities: PathBuf,
    /// `.overlaps.tsv`: the pairs by the length of the overlap.
    pub overlaps: PathBuf,
    /// `.lowest-qualities.tsv`: the pairs by the lowest quality of a
    /// base of the merged read.
    pub lowest_qualities: PathBuf,
    /// `.differences.tsv`: the pairs by the number of differing bases.
    pub differences: PathBuf,
    /// `.sampled-pairs.tsv`: a few pairs with both reads, for every
    /// number of differing bases.
    pub sampled_pairs: PathBuf,
}

pub fn table_paths(output: &Path) -> Tables {
    let with = |ending: &str| {
        let mut path = output.as_os_str().to_os_string();
        path.push(ending);
        PathBuf::from(path)
    };
    Tables {
        pairs: with(".pairs.tsv"),
        settings: with(".settings.tsv"),
        lengths: with(".lengths.tsv"),
        qualities: with(".qualities.tsv"),
        two_reads: with(".two-reads.tsv"),
        identities: with(".identities.tsv"),
        overlaps: with(".overlaps.tsv"),
        lowest_qualities: with(".lowest-qualities.tsv"),
        differences: with(".differences.tsv"),
        sampled_pairs: with(".sampled-pairs.tsv"),
    }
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
                at.qualities[usize::from(quality::of(*quality))] += 1;
                at.read_twice += usize::from(twice.contains(&place));
            }
        }
        if let Some(lowest) = report.lowest_quality {
            count_at(&mut self.by_lowest_quality, usize::from(lowest));
        }
        if let Some(differing) = &report.differing {
            self.at_length(differing.length).not_merged_for_differences += 1;
            count_at(&mut self.overlaps_differing, differing.overlap);
        }
        // The pairs that overlap, merged or left out for their
        // differences, by how much of the overlap agrees. Pairs left out
        // by a limit on the merged read are not among them.
        if matches!(
            report.outcome,
            Outcome::Merged(_) | Outcome::TooManyDifferences
        ) {
            if let Some(placed) = &report.placed {
                if self.by_identity.is_empty() {
                    self.by_identity = vec![0; 100 - LOWEST_PERCENT + 1];
                }
                if self.merged_by_identity.is_empty() {
                    self.merged_by_identity = vec![0; 100 - LOWEST_PERCENT + 1];
                }
                let merged = matches!(report.outcome, Outcome::Merged(_));
                // The highest whole per cent of the bases both reads
                // have read on which the reads agree: the pair keeps
                // every share up to it.
                let agreeing = placed.compared.saturating_sub(placed.differences);
                let keeps = whole_percent(agreeing, placed.compared);
                let counts = self
                    .by_identity
                    .iter_mut()
                    .zip(&mut self.merged_by_identity);
                for (below, (pairs, merged_pairs)) in counts.enumerate() {
                    let agrees = 100 - below <= keeps;
                    *pairs += usize::from(agrees);
                    *merged_pairs += usize::from(agrees && merged);
                }
            }
        }
        // What a share of the overlap would merge as the only limit on
        // the differences. Every pair is asked: one that this run left
        // out for another reason can be merged with another limit.
        if report.would_merge != 0 {
            if self.would_merge_by_identity.is_empty() {
                self.would_merge_by_identity = vec![0; 100 - LOWEST_PERCENT + 1];
            }
            for (below, pairs) in self.would_merge_by_identity.iter_mut().enumerate() {
                *pairs += usize::from(report.would_merge_at(100 - below));
            }
        }
    }

    /// Count the two reads of a pair that overlaps, as they came from
    /// the sequencer, each by its own cycle. `merged` gives the quality
    /// a base gets where the reads differ.
    fn add_reads(
        &mut self,
        placed: &Placed,
        merged: &Qualities,
        (forward, forward_quality): (&[u8], &[u8]),
        (reverse, reverse_quality): (&[u8], &[u8]),
    ) {
        let quality = quality::of;
        // The forward read up to the end of the overlap, and the reverse
        // read from the start of the overlap on: what runs past the
        // start of the other read is not part of the fragment. The base
        // `turned` of the reverse read turned around is base
        // `reverse_length - 1 - turned` as it was read, which is its
        // cycle counted from 0.
        let forward_bases = placed.forward_start + placed.overlap;
        let reverse_bases = placed.reverse_length - placed.reverse_start;
        let cycles = forward_bases.max(reverse_bases);
        if self.by_cycle.len() < cycles {
            self.by_cycle.resize(cycles, AtCycle::default());
        }
        for (at, character) in self
            .by_cycle
            .iter_mut()
            .zip(&forward_quality[..forward_bases])
        {
            at.forward.qualities[usize::from(quality(*character))] += 1;
        }
        for (at, character) in self
            .by_cycle
            .iter_mut()
            .zip(&reverse_quality[..reverse_bases])
        {
            at.reverse.qualities[usize::from(quality(*character))] += 1;
        }
        for column in 0..placed.overlap {
            let first = placed.forward_start + column;
            let second = placed.reverse_length - 1 - (placed.reverse_start + column);
            self.by_cycle[first].forward.read_twice += 1;
            self.by_cycle[second].reverse.read_twice += 1;
            // A base that a read has not read is no difference.
            if Place::of(forward[first], complement(reverse[second])) != Place::Different {
                continue;
            }
            let (q1, q2) = (
                quality(forward_quality[first]),
                quality(reverse_quality[second]),
            );
            // The base that is kept is settled when it is kept with a
            // good quality.
            let settled = merged.differ(q1, q2) >= SETTLED_QUALITY;
            let forward_kept = quality::forward_is_kept(q1, q2);
            let of = &mut self.by_cycle[first].forward;
            of.differing += 1;
            of.differing_quality += u64::from(q1);
            of.kept += usize::from(settled && forward_kept);
            of.lost += usize::from(settled && !forward_kept);
            let of = &mut self.by_cycle[second].reverse;
            of.differing += 1;
            of.differing_quality += u64::from(q2);
            of.kept += usize::from(settled && !forward_kept);
            of.lost += usize::from(settled && forward_kept);
        }
    }

    /// Count a pair that overlaps, merged or left out for its
    /// differences, by the number of bases on which its reads differ,
    /// and keep it as an example when its key is among the lowest of the
    /// pairs with that number.
    fn add_by_differences(
        &mut self,
        name: &str,
        report: &Report,
        settings: &Settings,
        qualities: &Qualities,
        forward: (&[u8], &[u8]),
        reverse: (&[u8], &[u8]),
    ) {
        let Some(placed) = &report.placed else { return };
        let merged = match report.outcome {
            Outcome::Merged(_) => true,
            Outcome::TooManyDifferences => false,
            _ => return,
        };
        if self.by_differences.len() <= placed.differences {
            self.by_differences.resize(placed.differences + 1, (0, 0));
        }
        let counts = &mut self.by_differences[placed.differences];
        if merged {
            counts.0 += 1;
        } else {
            counts.1 += 1;
        }

        let group = placed.differences.min(SAMPLED_UP_TO);
        if self.sampled.len() <= group {
            self.sampled.resize(group + 1, Vec::new());
        }
        let kept = &mut self.sampled[group];
        let key = sampling_key(name);
        // The highest key leaves when the group is full.
        let highest = (0..kept.len()).max_by_key(|at| kept[*at].key);
        let place = match highest {
            Some(at) if kept.len() == SAMPLED_PAIRS => {
                if kept[at].key <= key {
                    return;
                }
                Some(at)
            }
            _ => None,
        };
        let pair = SampledPair {
            key,
            name: name.to_string(),
            outcome: report.outcome.in_words(),
            left_out_because: if merged {
                String::new()
            } else {
                settings
                    .why_not(placed.compared, placed.differences)
                    .unwrap_or_default()
            },
            placed: *placed,
            reads: LaidOut::of(placed, qualities, forward, reverse),
        };
        match place {
            Some(at) => kept[at] = pair,
            None => kept.push(pair),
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

    /// The two reads by cycle ([`reads_columns`]): one row for every
    /// cycle up to the last base of the longest read. The qualities of
    /// a read are empty where it has no base, and the mean quality of
    /// its differing bases where none differs.
    pub fn reads_table(&self) -> Result<Frame> {
        let cycles = &self.by_cycle;
        let mut columns = vec![Column::from_ints(
            (1..=cycles.len()).map(|cycle| cycle as i64),
        )];
        let reads: [&dyn Fn(&AtCycle) -> &OfRead; 2] = [&|at| &at.forward, &|at| &at.reverse];
        for of in reads {
            let ints = |count: &dyn Fn(&OfRead) -> usize| {
                Column::from_ints(cycles.iter().map(|at| count(of(at)) as i64))
            };
            let quantile = |share: f64| {
                Column::Int(
                    cycles
                        .iter()
                        .map(|at| {
                            let counts = &of(at).qualities;
                            (bases_in(counts) > 0).then(|| quantile_in(counts, share) as i64)
                        })
                        .collect(),
                )
            };
            columns.push(ints(&|read| bases_in(&read.qualities)));
            columns.push(Column::Float(
                cycles
                    .iter()
                    .map(|at| {
                        let counts = &of(at).qualities;
                        (bases_in(counts) > 0).then(|| round_digits(means_in(counts).0, 2))
                    })
                    .collect(),
            ));
            for share in [0.1, 0.25, 0.5, 0.75, 0.9] {
                columns.push(quantile(share));
            }
            columns.push(ints(&|read| read.read_twice));
            columns.push(ints(&|read| read.differing));
            columns.push(ints(&|read| read.kept));
            columns.push(ints(&|read| read.lost));
            columns.push(Column::Float(
                cycles
                    .iter()
                    .map(|at| {
                        let read = of(at);
                        (read.differing > 0).then(|| {
                            round_digits(read.differing_quality as f64 / read.differing as f64, 2)
                        })
                    })
                    .collect(),
            ));
        }
        Frame::from_columns(reads_columns().into_iter().zip(columns))
    }

    /// The pairs that overlap by the number of bases on which their
    /// reads differ: `differences`, the pairs `merged`, and those
    /// `not_merged_for_differences`. One row for every number that
    /// occurs.
    pub fn differences_table(&self) -> Result<Frame> {
        let rows: Vec<(usize, usize, usize)> = self
            .by_differences
            .iter()
            .enumerate()
            .filter(|(_, (merged, differing))| merged + differing > 0)
            .map(|(differences, (merged, differing))| (differences, *merged, *differing))
            .collect();
        Frame::from_columns([
            (
                "differences",
                Column::from_ints(rows.iter().map(|row| row.0 as i64)),
            ),
            (
                "merged",
                Column::from_ints(rows.iter().map(|row| row.1 as i64)),
            ),
            (
                "not_merged_for_differences",
                Column::from_ints(rows.iter().map(|row| row.2 as i64)),
            ),
        ])
    }

    /// The pairs kept as examples ([`SAMPLED_COLUMNS`]), by the number
    /// of bases on which their reads differ and then by their key. The
    /// reverse read is written turned around, so that the three reads
    /// of a row run the same way; qualities are numbers with blanks
    /// between. The places where the overlap starts count from 1.
    pub fn sampled_table(&self) -> Result<Frame> {
        let mut pairs: Vec<&SampledPair> = self.sampled.iter().flatten().collect();
        pairs.sort_by_key(|pair| (pair.placed.differences, pair.key));
        let ints = |of: &dyn Fn(&SampledPair) -> usize| {
            Column::from_ints(pairs.iter().map(|pair| of(pair) as i64))
        };
        let bases = |of: &dyn Fn(&LaidOut) -> &Vec<u8>| {
            Column::from_strings(
                pairs
                    .iter()
                    .map(|pair| String::from_utf8_lossy(of(&pair.reads)).into_owned()),
            )
        };
        let qualities = |of: &dyn Fn(&LaidOut) -> &Vec<u8>| {
            Column::from_strings(
                pairs
                    .iter()
                    .map(|pair| qualities_in_numbers(of(&pair.reads))),
            )
        };
        let columns = [
            ints(&|pair| pair.placed.differences),
            Column::from_strings(pairs.iter().map(|pair| pair.name.clone())),
            Column::from_strings(pairs.iter().map(|pair| pair.outcome.to_string())),
            Column::from_strings(pairs.iter().map(|pair| pair.left_out_because.clone())),
            ints(&|pair| pair.placed.overlap),
            ints(&|pair| pair.placed.forward_start + 1),
            ints(&|pair| pair.placed.reverse_start + 1),
            bases(&|reads| &reads.forward),
            qualities(&|reads| &reads.forward_quality),
            bases(&|reads| &reads.reverse),
            qualities(&|reads| &reads.reverse_quality),
            bases(&|reads| &reads.merged),
            qualities(&|reads| &reads.merged_quality),
        ];
        Frame::from_columns(SAMPLED_COLUMNS.into_iter().zip(columns))
    }

    /// The pairs that overlap by the length of the overlap: `overlap`,
    /// the pairs `merged`, and those `not_merged_for_differences`. One
    /// row for every length that occurs.
    pub fn overlaps_table(&self) -> Result<Frame> {
        let count = |counts: &[usize], at: usize| counts.get(at).copied().unwrap_or(0);
        let longest = self.overlaps.len().max(self.overlaps_differing.len());
        let rows: Vec<(usize, usize, usize)> = (0..longest)
            .map(|at| {
                (
                    at,
                    count(&self.overlaps, at),
                    count(&self.overlaps_differing, at),
                )
            })
            .filter(|(_, merged, differing)| merged + differing > 0)
            .collect();
        Frame::from_columns([
            (
                "overlap",
                Column::from_ints(rows.iter().map(|(overlap, _, _)| *overlap as i64)),
            ),
            (
                "merged",
                Column::from_ints(rows.iter().map(|(_, merged, _)| *merged as i64)),
            ),
            (
                "not_merged_for_differences",
                Column::from_ints(rows.iter().map(|(_, _, differing)| *differing as i64)),
            ),
        ])
    }

    /// The pairs that overlap, by how much of the overlap agrees:
    /// `min_identity`; the `pairs`, merged or left out for their
    /// differences, that agree on at least that share; those of them
    /// that were `merged`; the pairs that `would_merge` with that share
    /// as `--min-identity` and no limit on the number of differences,
    /// the other settings as they are; and the `share` of all pairs
    /// that would merge. `would_merge` is asked of every pair anew: it
    /// is below `pairs` where a limit on the merged read leaves pairs
    /// out, or where more than one overlap of a pair keeps that share.
    ///
    /// One row for every whole per cent from 1.00 down to the lowest
    /// share that can be asked for with the shortest overlap of the run
    /// ([`Summary::lowest_identity`]); what a share that is not accepted
    /// would merge is not said.
    pub fn identities_table(&self) -> Result<Frame> {
        let of = |counts: &[usize], below: usize| counts.get(below).copied().unwrap_or(0);
        let rows = 0..(101 - self.lowest_identity.clamp(LOWEST_PERCENT, 101));
        Frame::from_columns([
            (
                "min_identity",
                Column::from_floats(
                    rows.clone()
                        .map(|below| round_digits((100 - below) as f64 / 100.0, 2)),
                ),
            ),
            (
                "pairs",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.by_identity, below) as i64),
                ),
            ),
            (
                "merged",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.merged_by_identity, below) as i64),
                ),
            ),
            (
                "would_merge",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.would_merge_by_identity, below) as i64),
                ),
            ),
            (
                "share",
                Column::from_floats(rows.map(|below| {
                    round_digits(
                        of(&self.would_merge_by_identity, below) as f64 / self.pairs.max(1) as f64,
                        4,
                    )
                })),
            ),
        ])
    }

    /// What `--min-quality` would merge, other settings as they are:
    /// `min_quality` from 0 to [`HIGHEST_MIN_QUALITY`], the `pairs`
    /// whose merged read has no base below it, and their `share` of all
    /// pairs.
    pub fn lowest_qualities_table(&self) -> Result<Frame> {
        // The pairs whose lowest quality is `quality` or more.
        let pairs = |quality: usize| -> usize { self.by_lowest_quality.iter().skip(quality).sum() };
        let rows = 0..=HIGHEST_MIN_QUALITY;
        Frame::from_columns([
            (
                "min_quality",
                Column::from_ints(rows.clone().map(|quality| quality as i64)),
            ),
            (
                "pairs",
                Column::from_ints(rows.clone().map(|quality| pairs(quality) as i64)),
            ),
            (
                "share",
                Column::from_floats(rows.map(|quality| {
                    round_digits(pairs(quality) as f64 / self.pairs.max(1) as f64, 4)
                })),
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
        check_qualities(&pair.0, number, self.forward_path)?;
        check_qualities(&pair.1, number, self.reverse_path)?;
        Ok(true)
    }
}

/// Merge the pairs of two files into `output`. When this fails, there
/// is no output: a file that holds part of the reads would look like a
/// result ([`compress::Output`]).
pub fn merge_pairs(params: &MergePairsParams) -> Result<Summary> {
    let (layout, gzip) = layout_of(&params.output)?;
    let reader = PairReader::open(&params.forward, &params.reverse)?;
    let out = compress::create(&params.output, gzip)?;
    merge_all(params, reader, out, layout)
}

fn merge_all(
    params: &MergePairsParams,
    mut reader: PairReader,
    mut out: compress::Output,
    layout: Layout,
) -> Result<Summary> {
    let failed = |e: std::io::Error| Error::io(&params.output, e);

    // One merger is made and copied for every thread: the copies share
    // the table of qualities, which takes thousands of logarithms to fill.
    let merger = Merger::new(&params.settings);
    let mut summary = Summary {
        lowest_identity: merger.lowest_percent(),
        ..Summary::default()
    };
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
        for (report, (forward, reverse)) in reports.iter().zip(&batch) {
            summary.add(report);
            if let Some(placed) = &report.placed {
                summary.add_reads(
                    placed,
                    merger.qualities(),
                    (forward.sequence.as_bytes(), forward.quality.as_bytes()),
                    (reverse.sequence.as_bytes(), reverse.quality.as_bytes()),
                );
                summary.add_by_differences(
                    identifier_of(&forward.description),
                    report,
                    &params.settings,
                    merger.qualities(),
                    (forward.sequence.as_bytes(), forward.quality.as_bytes()),
                    (reverse.sequence.as_bytes(), reverse.quality.as_bytes()),
                );
            }
            if let Outcome::Merged(merged) = &report.outcome {
                let expected = expected_errors(&merged.quality);
                summary.add_expected_errors(merged.sequence.len(), expected);
                let name = identifier_of(&forward.description);
                let annotated;
                let name = if params.annotate_names {
                    annotated =
                        annotated_as_merged(name, expected, merged.overlap, merged.differences);
                    annotated.as_str()
                } else {
                    name
                };
                let qualities = (layout == Layout::Fastq).then_some(merged.quality.as_slice());
                write_read(&mut out, name, &merged.sequence, qualities).map_err(failed)?;
            }
        }
        progress.add(filled);
    }
    progress.finish();
    out.finish()?;
    Ok(summary)
}

/// From this share of the pairs on, the pairs that overlap but differ
/// too much are worth a line of their own: they could be merged.
const WORTH_MERGING: f64 = 0.05;

/// Say how the pairs that were left out for their differences can be
/// merged, when they are many: what the share of the overlap as the only
/// limit would merge, and where to look for the reason. Other programs
/// (PEAR, for one) merge such pairs.
fn advise_on_differences(summary: &Summary, settings: &Settings) {
    let differing = summary.by_outcome[Outcome::TooManyDifferences.index()];
    if summary.pairs == 0 || (differing as f64) < WORTH_MERGING * summary.pairs as f64 {
        return;
    }
    info!(
        "{} pairs ({:.1} %) overlap but were not merged: their reads differ {}. With long overlaps the poor ends of both reads lie in the overlap, and such pairs are many. Where the two reads differ, the base of higher quality is kept and its quality is lowered, so merging them loses little when one of the two reads is sure",
        with_thousands(differing),
        percent(differing, summary.pairs),
        settings.limits_in_words()
    );
    let with = |percent_agreeing: usize| {
        let pairs = summary
            .would_merge_by_identity
            .get(100 - percent_agreeing)
            .copied()
            .unwrap_or(0);
        format!(
            "--min-identity {} {:.0} %",
            percent_agreeing as f64 / 100.0,
            percent(pairs, summary.pairs)
        )
    };
    // What a share of the overlap would merge as the only limit: the
    // share that is set, when a number of differing bases stands in
    // its way, and lower ones, as far down as a share can be asked for.
    let set = settings.min_identity;
    let offered: Vec<String> = [90, 80, 70]
        .into_iter()
        .filter(|percent_agreeing| *percent_agreeing >= summary.lowest_identity)
        .filter(|percent_agreeing| {
            let share = *percent_agreeing as f64 / 100.0;
            share < set - 1e-9 || (settings.max_differences.is_some() && share < set + 1e-9)
        })
        .map(with)
        .collect();
    if offered.is_empty() {
        return;
    }
    info!(
        "With the share of the overlap that agrees as the only limit, these shares of all pairs would be merged: {}. {}",
        offered.join(", "),
        if settings.max_differences.is_some() {
            "Leave out --max-differences to let --min-identity decide alone, or lower --min-identity"
        } else {
            "Lower --min-identity to merge them"
        }
    );
}

/// Say what stands in the way when few pairs could be merged.
fn advise(summary: &Summary) {
    if summary.pairs == 0 || 2 * summary.merged() >= summary.pairs {
        return;
    }
    let Some((most, reason)) = REASONS
        .iter()
        .map(|reason| (summary.by_outcome[reason.index()], reason))
        .max_by_key(|(count, _)| *count)
    else {
        return;
    };
    let hint = match reason {
        Outcome::NoOverlap => {
            "The fragments may be longer than the two reads together, so that the reads do not meet; or the two files are not the two reads of the same run"
        }
        Outcome::OverlapTooShort => {
            "The reads of these pairs overlap, on fewer bases than --min-overlap asks for: the fragments are nearly as long as the two reads together. A lower --min-overlap merges them"
        }
        Outcome::TooManyDifferences => {
            "The ends of the reads disagree where they overlap, which points to low quality towards the read ends. --min-identity or --max-differences decides how much is allowed"
        }
        Outcome::ForwardTooShort | Outcome::ReverseTooShort => {
            "Many reads are of low quality from early on, so that little is left once the end is cut off. --min-length decides how short a read may be"
        }
        Outcome::MergedTooShort | Outcome::MergedTooLong => {
            "Most merged reads are outside the lengths asked for with --min-merged-length and --max-merged-length"
        }
        Outcome::LowQuality => "Most merged reads hold a base below --min-quality",
        Outcome::MoreThanOne => {
            "The reads of most pairs can be laid on each other in more than one way that keeps the limits: they end in a stretch that the fragment repeats, and how often it repeats it cannot be read from them. When the reads of this library overlap by many bases, a higher --min-overlap leaves out the short ways"
        }
        Outcome::Staggered => {
            "In most pairs a read runs past the start of the other: the fragments are shorter than the reads. Without --discard-staggered such pairs are merged"
        }
        // Merged is no reason.
        Outcome::Merged(_) => return,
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
    if let Some(reason) = params.settings.refusal() {
        return Err(Error::invalid(reason));
    }
    layout_of(&params.output)?;
    inputs::check(&[
        Input::fastq(&params.forward, "first reads of the pairs (R1)"),
        Input::fastq(&params.reverse, "second reads of the pairs (R2)"),
    ])?;
    inputs::check_output(&params.output, &[&params.forward, &params.reverse])?;
    // The tables that are written beside the reads, by their names.
    let tables = table_paths(&params.output);
    for beside in [
        &tables.pairs,
        &tables.settings,
        &tables.lengths,
        &tables.qualities,
        &tables.two_reads,
        &tables.identities,
        &tables.overlaps,
        &tables.lowest_qualities,
        &tables.differences,
        &tables.sampled_pairs,
    ] {
        inputs::check_written(beside)?;
    }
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
    write_tsv(&tables.pairs, &summary.outcomes_table()?)?;
    write_tsv(&tables.settings, &settings_table(&params.settings)?)?;
    write_tsv(&tables.lengths, &summary.lengths_table()?)?;
    write_tsv(&tables.qualities, &summary.qualities_table()?)?;
    write_tsv(&tables.two_reads, &summary.reads_table()?)?;
    write_tsv(&tables.identities, &summary.identities_table()?)?;
    write_tsv(&tables.overlaps, &summary.overlaps_table()?)?;
    write_tsv(&tables.lowest_qualities, &summary.lowest_qualities_table()?)?;
    write_tsv(&tables.differences, &summary.differences_table()?)?;
    write_tsv(&tables.sampled_pairs, &summary.sampled_table()?)?;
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
    if layout_of(&params.output)?.0 == Layout::Fasta && !params.annotate_names {
        info!(
            "The output holds no qualities and, with --plain-names, no expected errors in the names: `preprocess demultiplex --max-expected-errors` cannot be used on it"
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
        assert!(names_pair_up("M01:15:13_1", "M01:15:13_2"));
        assert!(!names_pair_up("read7/2", "read7/1"));
        assert!(!names_pair_up("read7/1", "read7/4"));
        assert!(!names_pair_up("read7", "read8"));
        assert!(!names_pair_up("read7", "read71"));
        assert!(!names_pair_up("r1/1", "r2/2"));
        // A number that is not the read number at the end of the name
        // is part of the name: these are reads of two samples, and two
        // reads that follow each other.
        assert!(!names_pair_up("sample1_read5", "sample2_read5"));
        assert!(!names_pair_up("run1:77:5", "run2:77:5"));
        assert!(!names_pair_up("read1", "read2"));
        assert!(!names_pair_up("read11", "read12"));
        assert!(!names_pair_up("1", "2"));
        assert!(!names_pair_up("read7/1", "read8/2"));
        assert!(!names_pair_up("read7/1", "read7/2/"));
    }

    #[test]
    fn the_tables_have_the_columns_that_are_documented() {
        let summary = Summary::default();
        assert_eq!(summary.qualities_table().unwrap().names(), POSITION_COLUMNS);
        assert_eq!(summary.lengths_table().unwrap().names(), LENGTH_COLUMNS);
        assert_eq!(summary.reads_table().unwrap().names(), reads_columns());
        assert_eq!(reads_columns().len(), 25);
        assert_eq!(
            summary.identities_table().unwrap().names(),
            ["min_identity", "pairs", "merged", "would_merge", "share"]
        );
        assert_eq!(
            summary.overlaps_table().unwrap().names(),
            ["overlap", "merged", "not_merged_for_differences"]
        );
        assert_eq!(
            summary.differences_table().unwrap().names(),
            ["differences", "merged", "not_merged_for_differences"]
        );
        assert_eq!(summary.sampled_table().unwrap().names(), SAMPLED_COLUMNS);
        assert_eq!(
            summary.lowest_qualities_table().unwrap().names(),
            ["min_quality", "pairs", "share"]
        );
        // The settings by the names of their options, as they are typed.
        let settings = settings_table(&Settings::default()).unwrap();
        assert_eq!(settings.names(), ["setting", "value"]);
        let value_of = |name: &str| {
            let at = (0..settings.nrows())
                .find(|row| settings.column("setting").unwrap().get(*row).text() == name)
                .unwrap();
            let cell = settings.column("value").unwrap().get(at);
            if cell.is_missing() {
                String::new()
            } else {
                cell.text()
            }
        };
        assert_eq!(value_of("min-identity"), "0.9");
        assert_eq!(value_of("max-differences"), "");
        assert_eq!(value_of("min-overlap"), "16");
        assert_eq!(value_of("min-quality"), "");
        assert_eq!(value_of("discard-staggered"), "false");
    }

    /// 120 bases without repeats of note.
    const FRAGMENT: &[u8] = b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCATTCGGAACTTGACCGTAGGCTAACGTTAGCCGATACGGTCAATGCCTAGGA";

    /// A pair of reads over [`FRAGMENT`]: the forward read covers bases
    /// 1 to 80 at quality 40, the reverse read 41 to 120 at quality 20.
    /// The reverse read is wrong at the given bases (counted from 1),
    /// each with its quality. Returns the reads as a sequencer writes
    /// them.
    fn pair(wrong: &[(usize, u8)]) -> [Vec<u8>; 4] {
        let mut turned = FRAGMENT[40..].to_vec();
        let mut turned_quality = [quality::OFFSET + 20; 80];
        for (base, quality) in wrong {
            let at = base - 41;
            turned[at] = if turned[at] == b'A' { b'C' } else { b'A' };
            turned_quality[at] = quality::OFFSET + quality;
        }
        [
            FRAGMENT[..80].to_vec(),
            vec![quality::OFFSET + 40; 80],
            turned.iter().rev().map(|base| complement(*base)).collect(),
            turned_quality.iter().rev().copied().collect(),
        ]
    }

    /// The pairs are counted by the number of bases on which their reads
    /// differ, and ten of every number are kept with their reads: the
    /// same ten in whatever order the pairs come.
    #[test]
    fn pairs_are_sampled_by_their_number_of_differences() {
        // With a number of differing bases beside the share.
        let settings = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        let merger = Merger::new(&settings);
        // Twenty-five pairs that differ at two bases, three that agree
        // everywhere, and two that differ at six: too many to merge.
        let two = pair(&[(51, 7), (61, 30)]);
        let none = pair(&[]);
        let six = pair(&[(51, 7), (55, 7), (61, 30), (70, 7), (75, 7), (79, 7)]);
        let mut pairs: Vec<(String, &[Vec<u8>; 4])> = (0..25)
            .map(|number| (format!("two{number}"), &two))
            .collect();
        pairs.extend((0..3).map(|number| (format!("none{number}"), &none)));
        pairs.extend((0..2).map(|number| (format!("six{number}"), &six)));
        let summary_of = |pairs: &[(String, &[Vec<u8>; 4])]| {
            let mut summary = Summary::default();
            for (name, [forward, forward_quality, reverse, reverse_quality]) in pairs {
                let report =
                    merger
                        .clone()
                        .merge(forward, forward_quality, reverse, reverse_quality);
                summary.add(&report);
                summary.add_by_differences(
                    name,
                    &report,
                    &settings,
                    merger.qualities(),
                    (forward, forward_quality),
                    (reverse, reverse_quality),
                );
            }
            summary
        };
        let summary = summary_of(&pairs);
        assert_eq!(summary.by_differences[0], (3, 0));
        assert_eq!(summary.by_differences[2], (25, 0));
        assert_eq!(summary.by_differences[6], (0, 2));
        let table = summary.differences_table().unwrap();
        let cell =
            |table: &Frame, name: &str, row: usize| table.column(name).unwrap().get(row).text();
        assert_eq!(table.nrows(), 3);
        assert_eq!(cell(&table, "differences", 2), "6");
        assert_eq!(cell(&table, "merged", 1), "25");
        assert_eq!(cell(&table, "not_merged_for_differences", 2), "2");

        // The merged pairs by the lowest quality of their merged read:
        // 20 where the reads agree everywhere (the bases only the
        // reverse read has), less where a difference stays unsure. A
        // pair that is left out for its differences has no merged read.
        assert_eq!(summary.by_lowest_quality[20], 3);
        assert_eq!(summary.by_lowest_quality.iter().sum::<usize>(), 28);
        let lowest = summary.lowest_qualities_table().unwrap();
        assert_eq!(lowest.nrows(), HIGHEST_MIN_QUALITY + 1);
        assert_eq!(cell(&lowest, "pairs", 0), "28");
        assert_eq!(cell(&lowest, "pairs", 20), "3");
        assert_eq!(cell(&lowest, "pairs", 21), "0");

        // Ten of the twenty-five, all of the others.
        let sampled = summary.sampled_table().unwrap();
        assert_eq!(sampled.nrows(), 3 + SAMPLED_PAIRS + 2);
        let names = |table: &Frame| -> Vec<String> {
            (0..table.nrows())
                .map(|row| cell(table, "read", row))
                .collect()
        };
        // The same pairs are kept when they come the other way round.
        pairs.reverse();
        let turned_round = summary_of(&pairs).sampled_table().unwrap();
        assert_eq!(names(&sampled), names(&turned_round));
        // The sample is not the first ten.
        let kept: Vec<String> = names(&sampled)
            .into_iter()
            .filter(|name| name.starts_with("two"))
            .collect();
        assert_eq!(kept.len(), SAMPLED_PAIRS);
        assert!(kept
            .iter()
            .any(|name| name[3..].parse::<usize>().unwrap() >= 10));

        // A row has the two reads as they lie on each other, the
        // reverse read turned around, and what they merge to.
        let row = 3;
        assert_eq!(cell(&sampled, "differences", row), "2");
        assert_eq!(cell(&sampled, "outcome", row), "merged");
        assert_eq!(cell(&sampled, "left_out_because", row), "");
        assert_eq!(cell(&sampled, "overlap", row), "40");
        assert_eq!(cell(&sampled, "forward_overlap_start", row), "41");
        assert_eq!(cell(&sampled, "reverse_overlap_start", row), "1");
        let text = |bytes: &[u8]| String::from_utf8(bytes.to_vec()).unwrap();
        assert_eq!(cell(&sampled, "forward_bases", row), text(&FRAGMENT[..80]));
        let reverse = cell(&sampled, "reverse_bases", row);
        assert_eq!(reverse.len(), 80);
        let differing: Vec<usize> = reverse
            .bytes()
            .zip(&FRAGMENT[40..])
            .enumerate()
            .filter(|(_, (got, wanted))| got != *wanted)
            .map(|(at, _)| at + 41)
            .collect();
        assert_eq!(differing, [51, 61]);
        // The forward base is the surer at both: the merged read is the
        // fragment.
        assert_eq!(cell(&sampled, "merged_bases", row), text(FRAGMENT));
        let numbers = |name: &str| -> Vec<u8> {
            cell(&sampled, name, row)
                .split(' ')
                .map(|number| number.parse().unwrap())
                .collect()
        };
        assert_eq!(numbers("forward_qualities"), [40; 80]);
        let reverse_qualities = numbers("reverse_qualities");
        assert_eq!(
            (
                reverse_qualities[0],
                reverse_qualities[10],
                reverse_qualities[20]
            ),
            (20, 7, 30)
        );
        let merged = numbers("merged_qualities");
        assert_eq!(merged.len(), 120);
        // One read alone, both agreeing, a settled and an unsure base.
        assert_eq!((merged[0], merged[119]), (40, 20));
        assert!(merged[45] > 40 && merged[50] >= 20 && merged[60] < 20);

        // A pair that is left out still shows what it would merge to.
        let last = sampled.nrows() - 1;
        assert_eq!(cell(&sampled, "differences", last), "6");
        assert_eq!(cell(&sampled, "outcome", last), "reads differ too much");
        // Which of the two limits leaves it out: six of forty bases
        // differ, one more than allowed and too large a share.
        assert_eq!(
            cell(&sampled, "left_out_because", last),
            "The reads differ at 6 bases of the overlap, and at most 5 are allowed. They agree on 85.0 % of it, and at least 90 % is asked for."
        );
        assert_eq!(cell(&sampled, "merged_bases", last), text(FRAGMENT));
    }

    /// The two reads of a pair are counted at the places of the merged
    /// read, the reverse read turned around, and the bases on which they
    /// differ with the qualities of both.
    #[test]
    fn the_two_reads_are_counted_by_their_own_cycle() {
        // The forward read covers bases 1 to 80 at quality 40; the
        // reverse read covers 41 to 120 at quality 20, with base 51 read
        // wrongly at quality 7 and base 61 at quality 30.
        let forward = FRAGMENT[..80].to_vec();
        let forward_quality = vec![quality::OFFSET + 40; 80];
        let mut turned = FRAGMENT[40..].to_vec();
        let mut turned_quality = [quality::OFFSET + 20; 80];
        for (place, quality) in [(50, 7), (60, 30)] {
            turned[place - 40] = if turned[place - 40] == b'A' {
                b'C'
            } else {
                b'A'
            };
            turned_quality[place - 40] = quality::OFFSET + quality;
        }
        let reverse: Vec<u8> = turned.iter().rev().map(|base| complement(*base)).collect();
        let reverse_quality: Vec<u8> = turned_quality.iter().rev().copied().collect();

        let settings = Settings::default();
        let mut summary = Summary::default();
        for _ in 0..3 {
            let report = Merger::new(&settings).merge(
                &forward,
                &forward_quality,
                &reverse,
                &reverse_quality,
            );
            let placed = report.placed.expect("the reads overlap");
            assert_eq!(
                (
                    placed.forward_start,
                    placed.reverse_start,
                    placed.overlap,
                    placed.differences
                ),
                (40, 0, 40, 2)
            );
            summary.add(&report);
            summary.add_reads(
                &placed,
                &Qualities::new(settings.max_quality),
                (&forward, &forward_quality),
                (&reverse, &reverse_quality),
            );
        }
        // Both reads have eighty bases: eighty cycles.
        assert_eq!(summary.by_cycle.len(), 80);
        let counted = |of: &OfRead| -> (usize, usize, usize, usize) {
            (
                bases_in(&of.qualities),
                quantile_in(&of.qualities, 0.5),
                of.read_twice,
                of.differing,
            )
        };
        // The forward read is in the overlap from its cycle 41 on.
        assert_eq!(counted(&summary.by_cycle[0].forward), (3, 40, 0, 0));
        assert_eq!(counted(&summary.by_cycle[39].forward), (3, 40, 0, 0));
        assert_eq!(counted(&summary.by_cycle[40].forward), (3, 40, 3, 0));
        assert_eq!(counted(&summary.by_cycle[79].forward), (3, 40, 3, 0));
        // The reverse read covers bases 41 to 120 from its end: base 120
        // is its cycle 1, and it is in the overlap from its cycle 41 on.
        assert_eq!(counted(&summary.by_cycle[0].reverse), (3, 20, 0, 0));
        assert_eq!(counted(&summary.by_cycle[39].reverse), (3, 20, 0, 0));
        assert_eq!(counted(&summary.by_cycle[40].reverse), (3, 20, 3, 0));
        // Where the reads differ. Base 51 is cycle 51 of the forward
        // read and cycle 70 of the reverse read. The forward base is far
        // surer (40 against 7): it is kept, and the reverse read lost.
        let first = &summary.by_cycle[50].forward;
        assert_eq!(counted(first), (3, 40, 3, 3));
        assert_eq!(
            (first.kept, first.lost, first.differing_quality),
            (3, 0, 120)
        );
        let its_mate = &summary.by_cycle[69].reverse;
        assert_eq!(counted(its_mate), (3, 7, 3, 3));
        assert_eq!(
            (its_mate.kept, its_mate.lost, its_mate.differing_quality),
            (0, 3, 21)
        );
        // Base 61 is cycle 61 and cycle 60. The reverse base is nearly
        // as sure (30): the kept base stays unsure, for both reads.
        let second = &summary.by_cycle[60].forward;
        assert_eq!((second.differing, second.kept, second.lost), (3, 0, 0));
        let its_mate = &summary.by_cycle[59].reverse;
        assert_eq!(
            (its_mate.differing, its_mate.kept, its_mate.lost),
            (3, 0, 0)
        );
        assert_eq!(its_mate.differing_quality, 90);

        // As a table: nothing where there is nothing to take a mean of.
        let table = summary.reads_table().unwrap();
        let cell = |name: &str, row: usize| {
            let cell = table.column(name).unwrap().get(row);
            if cell.is_missing() {
                String::new()
            } else {
                cell.text()
            }
        };
        assert_eq!(cell("read_position", 50), "51");
        assert_eq!(cell("forward_quality_mean", 50), "40.0");
        assert_eq!(cell("forward_quality_p90", 0), "40");
        assert_eq!(cell("forward_differing_kept", 50), "3");
        assert_eq!(cell("forward_differing_quality_mean", 50), "40.0");
        assert_eq!(cell("forward_differing_quality_mean", 49), "");
        assert_eq!(cell("reverse_quality_median", 69), "7");
        assert_eq!(cell("reverse_differing_lost", 69), "3");
        assert_eq!(cell("reverse_differing_quality_mean", 69), "7.0");
        assert_eq!(cell("reverse_differing_kept", 59), "0");
        assert_eq!(cell("reverse_read_twice", 39), "0");
        assert_eq!(cell("reverse_read_twice", 40), "3");

        // The three pairs overlap by forty bases.
        let overlaps = summary.overlaps_table().unwrap();
        assert_eq!(overlaps.nrows(), 1);
        let of = |name: &str| overlaps.column(name).unwrap().get(0).text();
        assert_eq!(
            (of("overlap"), of("merged")),
            ("40".to_string(), "3".to_string())
        );

        // Two differences in forty bases: 95 % of the overlap agrees.
        assert_eq!(summary.by_identity.len(), 51);
        assert_eq!(summary.by_identity[..7], [0, 0, 0, 0, 0, 3, 3]);
        assert!(summary.by_identity[5..].iter().all(|pairs| *pairs == 3));
        let identities = summary.identities_table().unwrap();
        assert_eq!(identities.column("pairs").unwrap().get(5).text(), "3");
        assert_eq!(identities.column("share").unwrap().get(0).text(), "0.0");
    }

    /// The table of the shares has a row for every share that can be
    /// asked for, and none for a share that the command refuses.
    #[test]
    fn the_table_of_the_shares_ends_at_the_lowest_share_that_is_accepted() {
        let rows_with = |settings: &Settings| {
            let merger = Merger::new(settings);
            let summary = Summary {
                lowest_identity: merger.lowest_percent(),
                ..Summary::default()
            };
            let table = summary.identities_table().unwrap();
            let shares: Vec<String> = (0..table.nrows())
                .map(|row| table.column("min_identity").unwrap().get(row).text())
                .collect();
            (merger.lowest_percent(), shares)
        };
        let (lowest, shares) = rows_with(&Settings::default());
        assert_eq!(shares.len(), 101 - lowest);
        assert_eq!(shares.first().map(String::as_str), Some("1.0"));
        let last: f64 = shares.last().unwrap().parse().unwrap();
        assert_eq!((100.0 * last).round() as usize, lowest);
        // The last row is a share the command accepts; the next lower
        // one it refuses.
        let with = |percent: usize| Settings {
            min_identity: percent as f64 / 100.0,
            ..Settings::default()
        };
        assert_eq!(with(lowest).refusal(), None);
        assert!(with(lowest - 1).refusal().is_some());
        // A shorter overlap leaves fewer shares, a longer one more, and
        // none goes below one half.
        let short = Settings {
            min_overlap: 8,
            ..Settings::default()
        };
        let long = Settings {
            min_overlap: 60,
            ..Settings::default()
        };
        assert!(rows_with(&short).0 > lowest && rows_with(&long).0 < lowest);
        assert!(rows_with(&long).0 >= LOWEST_PERCENT);
        let longest = Settings {
            min_overlap: 1000,
            ..Settings::default()
        };
        assert_eq!(rows_with(&longest).1.len(), 51);
    }

    /// A base that one read has not read is no base on which the reads
    /// differ, in the table of the two reads as in the merged read.
    #[test]
    fn a_base_that_was_not_read_is_not_counted_as_differing() {
        let [forward, forward_quality, mut reverse, reverse_quality] = pair(&[(51, 7)]);
        // Base 61 of the fragment is base 59 of the reverse read as it
        // was read (its cycle 60).
        reverse[59] = b'N';
        let settings = Settings::default();
        let report =
            Merger::new(&settings).merge(&forward, &forward_quality, &reverse, &reverse_quality);
        let placed = report.placed.expect("the reads overlap");
        assert_eq!(
            (placed.overlap, placed.compared, placed.differences),
            (40, 39, 1)
        );
        let mut summary = Summary::default();
        summary.add(&report);
        summary.add_reads(
            &placed,
            &Qualities::new(settings.max_quality),
            (&forward, &forward_quality),
            (&reverse, &reverse_quality),
        );
        // Read twice, and differing at base 51 alone.
        assert_eq!(summary.by_cycle[60].forward.read_twice, 1);
        assert_eq!(summary.by_cycle[60].forward.differing, 0);
        assert_eq!(summary.by_cycle[59].reverse.differing, 0);
        assert_eq!(summary.by_cycle[50].forward.differing, 1);
        assert_eq!(summary.by_cycle[69].reverse.differing, 1);
        let differing: usize = summary
            .by_cycle
            .iter()
            .map(|at| at.forward.differing + at.reverse.differing)
            .sum();
        assert_eq!(differing, 2);
        // 38 of the 39 bases that both reads have read agree: 97 %.
        assert_eq!(summary.by_identity[..5], [0, 0, 0, 1, 1]);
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
