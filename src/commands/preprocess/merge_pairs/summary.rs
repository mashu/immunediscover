//! What became of the pairs of a run, counted as the pairs are merged: by
//! outcome, by length, by the quality of every base of the merged reads,
//! by the cycles of the two reads and by their differences.

use crate::pairs::laid::{complement, LaidOut};
use crate::pairs::limits::whole_percent;
use crate::pairs::outcome::{Placed, REASONS};
use crate::pairs::overlap::Place;
use crate::pairs::quality::{self, Qualities, HIGHEST};
use crate::pairs::settings::LOWEST_PERCENT;
use crate::pairs::{Outcome, Report, Settings};

/// How many pairs are kept as examples for one number of differing
/// bases, and the number from which pairs are taken together.
pub const SAMPLED_PAIRS: usize = 10;
pub const SAMPLED_UP_TO: usize = 50;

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
    /// could be asked to merge with
    /// ([`Merger::lowest_percent`](crate::pairs::Merger::lowest_percent)):
    /// the table of the shares has no row below it.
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

/// How many bases counts by quality hold (`counts[q]` bases of quality `q`).
pub(super) fn bases_in(counts: &[usize]) -> usize {
    counts.iter().sum()
}

/// The quality below which `share` of the bases lie.
pub(super) fn quantile_in(counts: &[usize], share: f64) -> usize {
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
pub(super) fn means_in(counts: &[usize]) -> (f64, f64) {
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

pub(super) fn count_at(counts: &mut Vec<usize>, at: usize) {
    if counts.len() <= at {
        counts.resize(at + 1, 0);
    }
    counts[at] += 1;
}

/// The middle value of counts by value (`counts[v]` items of value `v`).
pub(super) fn median_of_counts(counts: &[usize]) -> usize {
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

    pub(super) fn add(&mut self, report: &Report) {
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
    pub(super) fn add_reads(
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
    pub(super) fn add_by_differences(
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
    pub(super) fn add_expected_errors(&mut self, length: usize, expected: f64) {
        self.expected_errors += expected;
        let at = self.at_length(length);
        at.expected_errors += expected;
        at.at_most_one_expected_error += usize::from(expected <= 1.0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_middle_value_is_found_from_counts() {
        assert_eq!(median_of_counts(&[0, 0, 3, 0, 1]), 2);
        assert_eq!(median_of_counts(&[0, 1, 0, 0, 1, 1]), 4);
        assert_eq!(median_of_counts(&[]), 0);
    }
}
