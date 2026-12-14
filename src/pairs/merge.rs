//! One pair of reads to one merged read.
//!
//! The steps:
//!
//! 1. A run of low-quality bases at the end of a read is cut off. A read
//!    left too short ends the pair.
//! 2. The reverse read is turned around (reverse complement, qualities
//!    reversed).
//! 3. The overlap is found: every way of laying the reads on each other
//!    without gaps in which they agree on a stretch is an overlap, and
//!    the overlap of the pair is the one that keeps the limits on its
//!    length and on its differences. The differences have two limits, a
//!    share of the overlap and a number; the number is applied only
//!    when it is set ([`Settings::allows`]). A pair with no such overlap
//!    is left out, and so is a pair with more than one: its reads do
//!    not say which is right ([`super::overlap`]).
//! 4. The merged read is the forward read up to the overlap, the overlap,
//!    and the rest of the reverse read. Ends that stick out past the
//!    start of the other read are not part of the fragment and are left
//!    out.
//! 5. In the overlap a base both reads agree on is kept with a higher
//!    quality; where they differ, the base with the higher quality is
//!    kept (the forward one when equal) with a lower quality
//!    ([`super::quality`]).
//! 6. Merged reads outside the asked limits are left out.
//!
//! Steps 1, 2, 4 and 5 and the defaults are those of
//! `usearch -fastq_mergepairs`. Step 3 is not: usearch lays the reads
//! where one stretch agrees best and tests the limits there alone,
//! which loses a pair whose fragment repeats a stretch elsewhere and
//! merges a pair at one of several lengths that its reads allow.

use std::sync::Arc;

use super::overlap::{choose, Choice, Finder, Overlap};
use super::quality::{Qualities, HIGHEST, OFFSET};

/// What decides whether and how a pair is merged. The defaults are those
/// of usearch, but for the number of differing bases, which has no
/// limit unless one is set.
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    /// Bases of this quality or lower at the end of a read form its tail.
    pub tail_quality: u8,
    /// A tail is cut off when it has at least this many bases.
    pub min_tail: usize,
    /// A read shorter than this after the tail is cut ends the pair.
    pub min_length: usize,
    /// Smallest overlap of the two reads.
    pub min_overlap: usize,
    /// Most differing bases in the overlap; `None`: any number.
    pub max_differences: Option<usize>,
    /// Smallest share of agreeing bases in the overlap (0 to 1); `None`:
    /// any share.
    pub min_identity: Option<f64>,
    /// Leave out pairs in which a read runs past the start of the other.
    pub discard_staggered: bool,
    pub min_merged_length: Option<usize>,
    pub max_merged_length: Option<usize>,
    /// Leave out merged reads with a base below this quality.
    pub min_quality: Option<u8>,
    /// Highest quality written for a merged base.
    pub max_quality: u8,
}

/// Smallest stretch on which the reads of an overlap must agree, unless
/// a shorter overlap is allowed.
pub const USUAL_MIN_STRETCH: usize = 16;
/// [`Report::would_merge`] says what every whole per cent of the overlap
/// from 100 down to this would merge as `--min-identity`.
pub const LEAST_IDENTITY: usize = 50;
/// The share of the overlap on which the two reads must agree, as in
/// usearch. It is the only limit on their differences unless a number
/// of differing bases is set too: a number that fits a short overlap
/// leaves out the pairs with a long one, whose poor ends lie in it.
pub const USUAL_MIN_IDENTITY: f64 = 0.9;

impl Settings {
    /// The settings by the names of their options, each with its value
    /// as it would be typed; empty for a limit that is not set.
    pub fn named(&self) -> Vec<(&'static str, String)> {
        let or_none = |value: Option<String>| value.unwrap_or_default();
        vec![
            ("tail-quality", self.tail_quality.to_string()),
            ("min-tail", self.min_tail.to_string()),
            ("min-length", self.min_length.to_string()),
            ("min-overlap", self.min_overlap.to_string()),
            (
                "min-identity",
                or_none(self.min_identity.map(|share| share.to_string())),
            ),
            (
                "max-differences",
                or_none(self.max_differences.map(|most| most.to_string())),
            ),
            ("discard-staggered", self.discard_staggered.to_string()),
            (
                "min-merged-length",
                or_none(self.min_merged_length.map(|bases| bases.to_string())),
            ),
            (
                "max-merged-length",
                or_none(self.max_merged_length.map(|bases| bases.to_string())),
            ),
            (
                "min-quality",
                or_none(self.min_quality.map(|quality| quality.to_string())),
            ),
            ("max-quality", self.max_quality.to_string()),
        ]
    }

    /// Whether an overlap with this many differing bases is within the
    /// limits that are set.
    pub fn allows(&self, differences: usize, overlap: usize) -> bool {
        let agreeing = 100.0 * ((overlap - differences) as f64 / overlap as f64);
        self.max_differences.is_none_or(|most| differences <= most)
            && self
                .min_identity
                .is_none_or(|least| agreeing >= 100.0 * least)
    }

    /// Why an overlap with this many differing bases is not within the
    /// limits, in a sentence or two; `None` when it is. A limit that is
    /// set and kept is named too, so that it shows which of two limits
    /// leaves a pair out.
    pub fn why_not(&self, differences: usize, overlap: usize) -> Option<String> {
        if self.allows(differences, overlap) {
            return None;
        }
        let agreeing = 100.0 * ((overlap - differences) as f64 / overlap as f64);
        let number = self.max_differences.map(|most| {
            let bases = if differences == 1 { "base" } else { "bases" };
            if differences > most {
                format!("The reads differ at {differences} {bases} of the overlap, and at most {most} are allowed.")
            } else {
                format!("The reads differ at {differences} {bases} of the overlap, which is allowed (at most {most}).")
            }
        });
        let share = self.min_identity.map(|least| {
            let asked = 100.0 * least;
            // Enough digits to tell the share from the limit it misses.
            let digits = if format!("{agreeing:.1}") == format!("{asked:.1}") { 3 } else { 1 };
            if agreeing >= asked {
                format!("They agree on {agreeing:.digits$} % of it, which is enough (at least {asked:.0} %).")
            } else {
                format!("They agree on {agreeing:.digits$} % of it, and at least {asked:.0} % is asked for.")
            }
        });
        let said: Vec<String> = [number, share].into_iter().flatten().collect();
        Some(if self.max_differences.is_some() {
            said.join(" ")
        } else {
            // Without a limit on the number, the share speaks of the overlap itself.
            said.join(" ")
                .replacen("They agree on", "The reads agree on", 1)
                .replacen("% of it", "% of the overlap", 1)
        })
    }

    /// The limits on the differences in words: "at more than 5 bases or
    /// on more than 10 % of the overlap".
    pub fn limits_in_words(&self) -> String {
        let number = self
            .max_differences
            .map(|most| format!("at more than {most} bases"));
        let share = self
            .min_identity
            .map(|least| format!("on more than {:.0} % of the overlap", 100.0 * (1.0 - least)));
        match (number, share) {
            (Some(number), Some(share)) => format!("{number} or {share}"),
            (Some(one), None) | (None, Some(one)) => one,
            (None, None) => "more than any limit (none is set)".to_string(),
        }
    }
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            tail_quality: 2,
            min_tail: 5,
            min_length: 64,
            min_overlap: 16,
            max_differences: None,
            min_identity: Some(USUAL_MIN_IDENTITY),
            discard_staggered: false,
            min_merged_length: None,
            max_merged_length: None,
            min_quality: None,
            max_quality: 42,
        }
    }
}

/// A merged read.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Merged {
    pub sequence: Vec<u8>,
    /// Quality characters, one per base.
    pub quality: Vec<u8>,
    /// Bases covered by both reads, and where in the merged read they
    /// begin (0 for its first base).
    pub overlap: usize,
    pub overlap_start: usize,
    /// Bases of the overlap on which the reads differ.
    pub differences: usize,
    /// A read ran past the start of the other and was shortened.
    pub staggered: bool,
}

/// What became of a pair.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Outcome {
    Merged(Merged),
    ForwardTooShort,
    ReverseTooShort,
    NoOverlap,
    OverlapTooShort,
    Staggered,
    TooManyDifferences,
    /// The reads can be laid on each other in more than one way that
    /// keeps the limits.
    MoreThanOne,
    MergedTooShort,
    MergedTooLong,
    LowQuality,
}

/// The reasons a pair is left out, in the order of the steps that find
/// them.
pub const REASONS: [Outcome; 10] = [
    Outcome::ForwardTooShort,
    Outcome::ReverseTooShort,
    Outcome::NoOverlap,
    Outcome::OverlapTooShort,
    Outcome::Staggered,
    Outcome::TooManyDifferences,
    Outcome::MoreThanOne,
    Outcome::MergedTooShort,
    Outcome::MergedTooLong,
    Outcome::LowQuality,
];

impl Outcome {
    /// Place in a table of outcomes: 0 for merged, then [`REASONS`].
    pub fn index(&self) -> usize {
        match self {
            Outcome::Merged(_) => 0,
            Outcome::ForwardTooShort => 1,
            Outcome::ReverseTooShort => 2,
            Outcome::NoOverlap => 3,
            Outcome::OverlapTooShort => 4,
            Outcome::Staggered => 5,
            Outcome::TooManyDifferences => 6,
            Outcome::MoreThanOne => 7,
            Outcome::MergedTooShort => 8,
            Outcome::MergedTooLong => 9,
            Outcome::LowQuality => 10,
        }
    }

    /// The outcome in a few words, for a report.
    pub fn in_words(&self) -> &'static str {
        match self {
            Outcome::Merged(_) => "merged",
            Outcome::ForwardTooShort => "forward read too short",
            Outcome::ReverseTooShort => "reverse read too short",
            Outcome::NoOverlap => "no overlap found",
            Outcome::OverlapTooShort => "overlap too short",
            Outcome::Staggered => "read runs past the other",
            Outcome::TooManyDifferences => "reads differ too much",
            Outcome::MoreThanOne => "more than one overlap",
            Outcome::MergedTooShort => "merged read too short",
            Outcome::MergedTooLong => "merged read too long",
            Outcome::LowQuality => "base of low quality",
        }
    }
}

/// What happened to one pair, with what was cut before.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report {
    pub outcome: Outcome,
    pub forward_tail_cut: bool,
    pub reverse_tail_cut: bool,
    /// For a pair that overlaps but was left out for its differences:
    /// what merging it would have given.
    pub differing: Option<Differing>,
    /// For a pair whose reads overlap, merged or left out for its
    /// differences: how the two reads lie on the merged read.
    pub placed: Option<Placed>,
    /// For a pair that was merged, or left out only for a base of low
    /// quality: the lowest quality of a base of its merged read.
    pub lowest_quality: Option<u8>,
    /// Whether the pair would be merged with a share of the overlap as
    /// the only limit on its differences, the other settings as they
    /// are: bit `n` for `100 - n` per cent, down to [`LEAST_IDENTITY`].
    /// A lower limit does not always merge what a higher one does: with
    /// it more overlaps keep the limits, and a pair can come to have
    /// more than one.
    pub would_merge: u64,
}

impl Report {
    /// Whether the pair would be merged with `percent` per cent of the
    /// overlap as `--min-identity` and no limit on the number of
    /// differing bases; `percent` from [`LEAST_IDENTITY`] to 100.
    pub fn would_merge_at(&self, percent: usize) -> bool {
        self.would_merge >> (100 - percent) & 1 == 1
    }
}

/// How the two reads of a pair lie on their merged read. The reverse
/// read is taken turned around, so that both run the same way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Placed {
    /// Bases of each read after its tail was cut off.
    pub forward_length: usize,
    pub reverse_length: usize,
    /// The first base of the overlap in each read, and its length. In
    /// the merged read the overlap begins at `forward_start`.
    pub forward_start: usize,
    pub reverse_start: usize,
    pub overlap: usize,
    /// Bases of the overlap on which the reads differ.
    pub differences: usize,
}

/// A pair whose reads overlap but differ too much to be merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Differing {
    /// The length the merged read would have had.
    pub length: usize,
    /// Bases covered by both reads, and those on which they differ.
    pub overlap: usize,
    pub differences: usize,
}

/// The merged read of one overlap, and what the limits on a merged read
/// say of it.
struct Joined {
    merged: Merged,
    /// The lowest quality of a base of the merged read.
    lowest: u8,
    too_short: bool,
    too_long: bool,
    too_unsure: bool,
}

impl Joined {
    fn is_within_limits(&self) -> bool {
        !(self.too_short || self.too_long || self.too_unsure)
    }
}

/// The merged read of two reads that overlap: the forward read up to
/// the overlap, the overlap base by base, and the rest of the reverse
/// read. `reverse` is the reverse read turned around; the overlap is
/// given by its first base in each read and its length. Where the reads
/// agree the base gets a higher quality; where they differ the base of
/// higher quality is kept, the forward one when equal, with a lower
/// quality. Returns the bases, their quality characters and the number
/// of bases on which the reads differ.
pub fn joined(
    qualities: &Qualities,
    (forward, forward_quality): (&[u8], &[u8]),
    (reverse, reverse_quality): (&[u8], &[u8]),
    (forward_start, reverse_start, overlap): (usize, usize, usize),
) -> (Vec<u8>, Vec<u8>, usize) {
    let reverse_rest = reverse_start + overlap;
    let length = forward_start + overlap + (reverse.len() - reverse_rest);
    let mut sequence = Vec::with_capacity(length);
    let mut quality = Vec::with_capacity(length);
    let mut differences = 0;
    sequence.extend_from_slice(&forward[..forward_start]);
    quality.extend_from_slice(&forward_quality[..forward_start]);
    for column in 0..overlap {
        let (i, j) = (forward_start + column, reverse_start + column);
        let (base1, base2) = (forward[i], reverse[j]);
        let (q1, q2) = (forward_quality[i] - OFFSET, reverse_quality[j] - OFFSET);
        if base1 == base2 {
            sequence.push(base1);
            quality.push(OFFSET + qualities.agree(q1, q2));
        } else {
            differences += 1;
            sequence.push(if q1 >= q2 { base1 } else { base2 });
            quality.push(OFFSET + qualities.differ(q1, q2));
        }
    }
    sequence.extend_from_slice(&reverse[reverse_rest..]);
    quality.extend_from_slice(&reverse_quality[reverse_rest..]);
    (sequence, quality, differences)
}

/// The two reads of a pair as they are laid on each other, and what
/// they merge to: the forward read without its tail, the reverse read
/// without its tail and turned around, so that all three run the same
/// way. Qualities are quality characters.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct LaidOut {
    pub forward: Vec<u8>,
    pub forward_quality: Vec<u8>,
    pub reverse: Vec<u8>,
    pub reverse_quality: Vec<u8>,
    pub merged: Vec<u8>,
    pub merged_quality: Vec<u8>,
}

impl LaidOut {
    /// Lay out a pair that [`Merger::merge`] placed, from its two reads
    /// as they were read. The merged read is the one the merger wrote,
    /// or would have written had the pair not been left out.
    pub fn of(
        placed: &Placed,
        qualities: &Qualities,
        (forward, forward_quality): (&[u8], &[u8]),
        (reverse, reverse_quality): (&[u8], &[u8]),
    ) -> Self {
        let forward = forward[..placed.forward_length].to_vec();
        let forward_quality = forward_quality[..placed.forward_length].to_vec();
        let turned: Vec<u8> = reverse[..placed.reverse_length]
            .iter()
            .rev()
            .map(|base| complement(*base))
            .collect();
        let turned_quality: Vec<u8> = reverse_quality[..placed.reverse_length]
            .iter()
            .rev()
            .copied()
            .collect();
        let (merged, merged_quality, _) = joined(
            qualities,
            (&forward, &forward_quality),
            (&turned, &turned_quality),
            (placed.forward_start, placed.reverse_start, placed.overlap),
        );
        LaidOut {
            forward,
            forward_quality,
            reverse: turned,
            reverse_quality: turned_quality,
            merged,
            merged_quality,
        }
    }
}

/// Length of a read without its tail of low quality.
fn without_tail(quality: &[u8], settings: &Settings) -> usize {
    let limit = OFFSET + settings.tail_quality;
    let tail = quality.iter().rev().take_while(|q| **q <= limit).count();
    if tail > 0 && tail >= settings.min_tail {
        quality.len() - tail
    } else {
        quality.len()
    }
}

pub(crate) fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'V' => b'B',
        b'B' => b'V',
        b'H' => b'D',
        b'D' => b'H',
        other => other,
    }
}

/// Whether every character stands for a quality between 0 and
/// [`HIGHEST`].
pub fn is_quality_line(quality: &[u8]) -> bool {
    quality
        .iter()
        .all(|q| (OFFSET..=OFFSET + HIGHEST).contains(q))
}

/// Merges pairs with one group of settings. Keeps working memory between
/// pairs; one per thread. A copy (`clone`) shares the table of qualities
/// with the original, so that making one per thread costs next to
/// nothing.
#[derive(Debug, Clone)]
pub struct Merger {
    settings: Settings,
    qualities: Arc<Qualities>,
    finder: Finder,
    reverse_sequence: Vec<u8>,
    reverse_quality: Vec<u8>,
}

impl Merger {
    pub fn new(settings: &Settings) -> Self {
        Merger {
            settings: settings.clone(),
            qualities: Arc::new(Qualities::new(settings.max_quality)),
            finder: Finder::new(),
            reverse_sequence: Vec::new(),
            reverse_quality: Vec::new(),
        }
    }

    /// The table of merged qualities this merger writes from.
    pub fn qualities(&self) -> &Qualities {
        &self.qualities
    }

    /// Merge the forward and the reverse read of a pair, both as read
    /// from the sequencer (upper-case bases; qualities as characters, see
    /// [`is_quality_line`]).
    pub fn merge(
        &mut self,
        forward_sequence: &[u8],
        forward_quality: &[u8],
        reverse_sequence: &[u8],
        reverse_quality: &[u8],
    ) -> Report {
        let settings = &self.settings;
        let forward_length = without_tail(forward_quality, settings);
        let mut result = Report {
            outcome: Outcome::ForwardTooShort,
            forward_tail_cut: forward_length < forward_quality.len(),
            reverse_tail_cut: false,
            differing: None,
            placed: None,
            lowest_quality: None,
            would_merge: 0,
        };
        if forward_length < settings.min_length {
            return result;
        }
        let reverse_length = without_tail(reverse_quality, settings);
        result.reverse_tail_cut = reverse_length < reverse_quality.len();
        if reverse_length < settings.min_length {
            result.outcome = Outcome::ReverseTooShort;
            return result;
        }

        let forward = &forward_sequence[..forward_length];
        let forward_quality = &forward_quality[..forward_length];
        self.reverse_sequence.clear();
        self.reverse_sequence.extend(
            reverse_sequence[..reverse_length]
                .iter()
                .rev()
                .map(|b| complement(*b)),
        );
        self.reverse_quality.clear();
        self.reverse_quality
            .extend(reverse_quality[..reverse_length].iter().rev());
        let reverse = &self.reverse_sequence;
        let reverse_quality = &self.reverse_quality;

        // Every overlap of the two reads, and the one that keeps the
        // limits on its length and on its differences.
        let min_stretch = settings.min_overlap.min(USUAL_MIN_STRETCH);
        let found = self.finder.overlaps(forward, reverse, min_stretch);
        let qualities = &self.qualities;
        let join = |overlap: &Overlap| -> Joined {
            let (sequence, quality, differences) = joined(
                qualities,
                (forward, forward_quality),
                (reverse, reverse_quality),
                (overlap.forward_start, overlap.reverse_start, overlap.length),
            );
            debug_assert_eq!(differences, overlap.differences);
            let lowest = quality.iter().min().map_or(0, |q| q.saturating_sub(OFFSET));
            Joined {
                too_short: settings
                    .min_merged_length
                    .is_some_and(|min| sequence.len() < min),
                too_long: settings
                    .max_merged_length
                    .is_some_and(|max| sequence.len() > max),
                too_unsure: settings.min_quality.is_some_and(|min| lowest < min),
                lowest,
                merged: Merged {
                    sequence,
                    quality,
                    overlap: overlap.length,
                    overlap_start: overlap.forward_start,
                    differences,
                    staggered: overlap.is_staggered(forward_length),
                },
            }
        };
        let left_out_as_staggered =
            |overlap: &Overlap| settings.discard_staggered && overlap.is_staggered(forward_length);

        // The overlap that was joined, and whether its merged read is
        // within the limits on a merged read.
        let mut joined_here: Option<(Overlap, bool)> = None;
        let choice = choose(found, min_stretch, |overlap| {
            overlap.length >= settings.min_overlap
                && settings.allows(overlap.differences, overlap.length)
        });
        result.outcome = match choice {
            Choice::Nowhere => Outcome::NoOverlap,
            Choice::Unclear => Outcome::MoreThanOne,
            Choice::OutsideLimits(overlap) if overlap.length < settings.min_overlap => {
                Outcome::OverlapTooShort
            }
            Choice::Here(overlap) | Choice::OutsideLimits(overlap)
                if left_out_as_staggered(&overlap) =>
            {
                Outcome::Staggered
            }
            Choice::Here(overlap) | Choice::OutsideLimits(overlap) => {
                let joined = join(&overlap);
                joined_here = Some((overlap, joined.is_within_limits()));
                let placed = Placed {
                    forward_length,
                    reverse_length,
                    forward_start: overlap.forward_start,
                    reverse_start: overlap.reverse_start,
                    overlap: overlap.length,
                    differences: overlap.differences,
                };
                // The limits on the merged read, in the order they are checked.
                if matches!(choice, Choice::OutsideLimits(_)) {
                    result.placed = Some(placed);
                    result.differing = Some(Differing {
                        length: joined.merged.sequence.len(),
                        overlap: overlap.length,
                        differences: overlap.differences,
                    });
                    Outcome::TooManyDifferences
                } else if joined.too_short {
                    Outcome::MergedTooShort
                } else if joined.too_long {
                    Outcome::MergedTooLong
                } else {
                    result.lowest_quality = Some(joined.lowest);
                    if joined.too_unsure {
                        Outcome::LowQuality
                    } else {
                        result.placed = Some(placed);
                        Outcome::Merged(joined.merged)
                    }
                }
            }
        };

        // What every share of the overlap would merge as the only limit
        // on the differences: the same choice with that limit.
        let would_merge_at = |overlap: &Overlap| {
            !left_out_as_staggered(overlap)
                && match joined_here {
                    Some((joined, within_limits)) if joined == *overlap => within_limits,
                    _ => join(overlap).is_within_limits(),
                }
        };
        result.would_merge = match found {
            [] => 0,
            // One overlap: merged from the share on which its reads agree down.
            [only] => {
                let agreeing = 100 * (only.length - only.differences) / only.length;
                if only.length >= settings.min_overlap
                    && agreeing >= LEAST_IDENTITY
                    && would_merge_at(only)
                {
                    let all = (1u64 << (100 - LEAST_IDENTITY + 1)) - 1;
                    all & !((1u64 << (100 - agreeing)) - 1)
                } else {
                    0
                }
            }
            _ => (LEAST_IDENTITY..=100)
                .filter(|percent| {
                    let choice = choose(found, min_stretch, |overlap| {
                        overlap.length >= settings.min_overlap && overlap.agrees_on(*percent)
                    });
                    matches!(choice, Choice::Here(overlap) if would_merge_at(&overlap))
                })
                .fold(0, |bits, percent| bits | 1u64 << (100 - percent)),
        };
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pair that is left out is told which limit it misses, and which
    /// it keeps.
    #[test]
    fn a_pair_left_out_is_told_which_limit_it_misses() {
        let both = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        assert_eq!(both.why_not(5, 100), None);
        assert_eq!(
            both.why_not(8, 130).unwrap(),
            "The reads differ at 8 bases of the overlap, and at most 5 are allowed. They agree on 93.8 % of it, which is enough (at least 90 %)."
        );
        assert_eq!(
            both.why_not(3, 20).unwrap(),
            "The reads differ at 3 bases of the overlap, which is allowed (at most 5). They agree on 85.0 % of it, and at least 90 % is asked for."
        );
        // As the settings are when nothing is asked for.
        let share_alone = Settings::default();
        assert_eq!(share_alone.why_not(8, 130), None);
        assert_eq!(
            share_alone.why_not(20, 130).unwrap(),
            "The reads agree on 84.6 % of the overlap, and at least 90 % is asked for."
        );
        // A share that misses the limit by little is written out.
        assert_eq!(
            share_alone.why_not(1001, 10_000).unwrap(),
            "The reads agree on 89.990 % of the overlap, and at least 90 % is asked for."
        );
        let number_alone = Settings {
            max_differences: Some(1),
            min_identity: None,
            ..Settings::default()
        };
        assert_eq!(
            number_alone.why_not(2, 40).unwrap(),
            "The reads differ at 2 bases of the overlap, and at most 1 are allowed."
        );
    }

    /// 120 bases without repeats of note.
    const FRAGMENT: &[u8] = b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCATTCGGAACTTGACCGTAGGCTAACGTTAGCCGATACGGTCAATGCCTAGGA";

    fn turned(sequence: &[u8]) -> Vec<u8> {
        sequence.iter().rev().map(|b| complement(*b)).collect()
    }

    fn settings() -> Settings {
        Settings {
            min_length: 20,
            ..Settings::default()
        }
    }

    /// Reads of `length` bases from both ends of the fragment, all of
    /// quality `q` (a character).
    fn pair(length: usize, q: u8) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
        let forward = FRAGMENT[..length].to_vec();
        let reverse = turned(&FRAGMENT[FRAGMENT.len() - length..]);
        (forward, vec![q; length], reverse, vec![q; length])
    }

    fn merged(result: Report) -> Merged {
        match result.outcome {
            Outcome::Merged(merged) => merged,
            other => panic!("not merged: {other:?}"),
        }
    }

    #[test]
    fn a_pair_gives_back_the_fragment_with_better_quality_in_the_overlap() {
        let (f, fq, r, rq) = pair(80, b'5'); // Q 20
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!((m.overlap, m.differences, m.staggered), (40, 0, false));
        // Outside the overlap the quality of the one read; inside, two
        // agreeing bases of Q 20 give Q 42 (the highest written).
        assert_eq!(&m.quality[..40], &[b'5'; 40][..]);
        assert_eq!(&m.quality[40..80], &[OFFSET + 42; 40][..]);
        assert_eq!(&m.quality[80..], &[b'5'; 40][..]);
    }

    #[test]
    fn where_the_reads_differ_the_better_base_is_kept_with_lower_quality() {
        let (f, fq, mut r, mut rq) = pair(80, b'5');
        // Base 50 of the fragment is base 9 (from the end: 120-80=40;
        // 50-40=10 -> index 79-10) of the reverse read.
        let at = 79 - 10;
        r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        rq[at] = OFFSET + 10;
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence, FRAGMENT, "the forward base (Q 20) wins");
        assert_eq!(m.differences, 1);
        assert_eq!(m.quality[50] - OFFSET, 11, "Q 20 against Q 10");

        // The other way round the reverse base wins.
        let (f, mut fq, mut r, rq) = pair(80, b'5');
        r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        fq[50] = OFFSET + 10;
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_ne!(m.sequence[50], FRAGMENT[50]);
        assert_eq!(m.sequence[50], complement(r[at]));

        // Equal qualities: the forward base, with a quality of 3.
        let (f, fq, mut r, rq) = pair(80, b'5');
        r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence[50], FRAGMENT[50]);
        assert_eq!(m.quality[50] - OFFSET, 3);
    }

    #[test]
    fn a_tail_of_low_quality_is_cut_before_merging() {
        let (f, mut fq, r, rq) = pair(80, b'5');
        for q in &mut fq[70..] {
            *q = b'#'; // Q 2
        }
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert!(result.forward_tail_cut && !result.reverse_tail_cut);
        let m = merged(result);
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!(m.overlap, 30);

        // Four bases are not yet a tail.
        let s = settings();
        assert_eq!(without_tail(b"IIII####", &s), 8);
        assert_eq!(without_tail(b"III#####", &s), 3);
        assert_eq!(without_tail(b"I#I#####", &s), 3);
        assert_eq!(without_tail(b"########", &s), 0);
    }

    #[test]
    fn reads_too_short_without_their_tail_end_the_pair() {
        let (f, mut fq, r, mut rq) = pair(80, b'5');
        for q in &mut rq[10..] {
            *q = b'#';
        }
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::ReverseTooShort);
        for q in &mut fq[10..] {
            *q = b'#';
        }
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::ForwardTooShort);
    }

    #[test]
    fn reads_longer_than_the_fragment_are_shortened_to_it() {
        // Fragment of 60 bases, reads of 70: each read runs 10 bases into
        // the adapter of the other side.
        let fragment = &FRAGMENT[30..90];
        let mut f = fragment.to_vec();
        f.extend_from_slice(b"AGATCGGAAG");
        let mut r = turned(fragment);
        r.extend_from_slice(b"CTGTCTCTTA");
        let q = vec![b'I'; 70];
        let m = merged(Merger::new(&settings()).merge(&f, &q, &r, &q));
        assert_eq!(m.sequence, fragment);
        assert!(m.staggered);
        assert_eq!(m.overlap, 60);

        let strict = Settings {
            discard_staggered: true,
            ..settings()
        };
        let result = Merger::new(&strict).merge(&f, &q, &r, &q);
        assert_eq!(result.outcome, Outcome::Staggered);
    }

    #[test]
    fn pairs_that_differ_too_much_or_do_not_overlap_are_left_out() {
        let (f, fq, mut r, rq) = pair(80, b'5');
        // Six differences spread over the overlap: one more than allowed.
        for k in 0..6 {
            let at = 42 + 6 * k;
            r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        }
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        let lenient = Settings {
            max_differences: Some(6),
            min_identity: Some(0.8),
            ..settings()
        };
        assert_eq!(
            merged(Merger::new(&lenient).merge(&f, &fq, &r, &rq)).differences,
            6
        );
        // Six of forty is 85 % agreement: the share alone also refuses.
        let by_share = Settings {
            max_differences: Some(6),
            ..settings()
        };
        let result = Merger::new(&by_share).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        // A limit that is not set does not apply: with the share alone
        // at 80 %, or the number alone at six, the pair is merged.
        for (max_differences, min_identity) in [(None, Some(0.8)), (Some(6), None), (None, None)] {
            let one = Settings {
                max_differences,
                min_identity,
                ..settings()
            };
            let report = Merger::new(&one).merge(&f, &fq, &r, &rq);
            // How the reads lie is said for every pair that overlaps.
            let placed = report.placed.expect("the reads overlap");
            assert_eq!((placed.overlap, placed.differences), (40, 6));
            assert_eq!(merged(report).differences, 6);
        }
        let strict = Settings {
            max_differences: None,
            min_identity: Some(0.9),
            ..settings()
        };
        let result = Merger::new(&strict).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        assert_eq!(result.placed.map(|placed| placed.differences), Some(6));

        let (f, fq, r, rq) = pair(50, b'5');
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::NoOverlap);
    }

    /// Bases that follow from `seed` alone and repeat nothing of note.
    fn bases(seed: u64, length: usize) -> Vec<u8> {
        let mut state = seed;
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    }

    /// The two reads of `length` bases from the ends of `fragment`, as
    /// a sequencer gives them, all of quality 40.
    fn reads_of(fragment: &[u8], length: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let forward = fragment[..length].to_vec();
        let reverse = turned(&fragment[fragment.len() - length..]);
        (forward, reverse, vec![b'I'; length])
    }

    /// The fragment holds the same 30 bases twice, each copy where one
    /// read alone reaches. The two copies give the longest stretch on
    /// which the reads agree, but the reads share 18 other bases.
    #[test]
    fn a_stretch_that_the_fragment_repeats_does_not_cost_the_pair() {
        let mut fragment = bases(1, 182);
        let repeated = fragment[20..50].to_vec();
        fragment[130..160].copy_from_slice(&repeated);
        let (forward, reverse, quality) = reads_of(&fragment, 100);
        let report = Merger::new(&settings()).merge(&forward, &quality, &reverse, &quality);
        assert!(report.would_merge_at(100) && report.would_merge_at(50));
        let m = merged(report);
        assert_eq!(m.sequence, fragment);
        assert_eq!((m.overlap, m.differences), (18, 0));
    }

    /// Both reads end inside a run of the same two bases: they fit on
    /// each other in several ways, and each gives a merged read of
    /// another length. The pair is left out; no limit on the differences
    /// would merge it.
    #[test]
    fn a_pair_that_fits_in_more_than_one_way_is_left_out() {
        let mut fragment = bases(2, 70);
        fragment.extend(b"AC".repeat(20));
        fragment.extend(bases(3, 70));
        let (forward, reverse, quality) = reads_of(&fragment, 100);
        let report = Merger::new(&settings()).merge(&forward, &quality, &reverse, &quality);
        assert_eq!(report.outcome, Outcome::MoreThanOne);
        assert_eq!(report.outcome.in_words(), "more than one overlap");
        assert_eq!((report.placed, report.differing), (None, None));
        assert_eq!(report.would_merge, 0);
    }

    /// The reads share 16 bases, and one of the reads was read wrongly at
    /// one of them: 15 of 16 agree, which keeps the limits, wherever the
    /// wrong base stands. (Within three bases of an end of the overlap
    /// the pair had "no overlap found".) Where the reads also fit 20
    /// bases further, as they do when both end in copies of a unit of 20
    /// bases, the pair fits in two ways and is left out. (It was merged
    /// the second way, 20 bases short, because the first was not seen.)
    #[test]
    fn a_short_overlap_with_a_wrong_base_near_its_end_is_an_overlap() {
        let fragment = bases(7, 184);
        // Three copies of a unit of 20 bases, at bases 80 to 139.
        let mut copies = bases(8, 80);
        let unit = bases(9, 20);
        copies.extend(unit.iter().chain(&unit).chain(&unit));
        copies.extend(bases(10, 80));
        assert_eq!(copies.len(), 220);
        for at in 0..16 {
            // The reverse read begins at base 84 of the fragment; its
            // base `at` of the overlap is base 99 - at as it was read.
            let (forward, mut reverse, quality) = reads_of(&fragment, 100);
            let place = 99 - at;
            reverse[place] = if reverse[place] == b'A' { b'C' } else { b'A' };
            let report = Merger::new(&settings()).merge(&forward, &quality, &reverse, &quality);
            let m = merged(report);
            assert_eq!(m.sequence.len(), fragment.len(), "wrong base at {at}");
            assert_eq!((m.overlap, m.differences), (16, 1), "wrong base at {at}");

            // Reads of 118 bases of a fragment of 220: they share 16
            // bases, which lie in the copies, and fit on 36 as well.
            let (forward, mut reverse, quality) = reads_of(&copies, 118);
            let place = 117 - at;
            reverse[place] = if reverse[place] == b'A' { b'C' } else { b'A' };
            let report = Merger::new(&settings()).merge(&forward, &quality, &reverse, &quality);
            assert_eq!(report.outcome, Outcome::MoreThanOne, "wrong base at {at}");
        }
    }

    /// The reads share 48 bases. They also fit a second way, on 24 bases
    /// of which 3 differ. With the usual limit the second way does not
    /// count and the pair is merged; with a limit that the second way
    /// keeps as well, the pair has more than one overlap.
    #[test]
    fn a_lower_limit_on_the_differences_can_give_a_pair_a_second_overlap() {
        let unit = bases(4, 24);
        let mut changed = unit.clone();
        for base in &mut changed[..3] {
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        let mut fragment = bases(5, 52);
        fragment.extend_from_slice(&unit);
        fragment.extend_from_slice(&changed);
        fragment.extend(bases(6, 52));
        let (forward, reverse, quality) = reads_of(&fragment, 100);

        let report = Merger::new(&settings()).merge(&forward, &quality, &reverse, &quality);
        // 21 of 24 bases are 87.5 %: from 88 % up one overlap is left.
        assert!(report.would_merge_at(100) && report.would_merge_at(88));
        assert!(!report.would_merge_at(87) && !report.would_merge_at(50));
        let m = merged(report);
        assert_eq!(m.sequence, fragment);
        assert_eq!((m.overlap, m.differences), (48, 0));

        let lower = Settings {
            min_identity: Some(0.85),
            ..settings()
        };
        let report = Merger::new(&lower).merge(&forward, &quality, &reverse, &quality);
        assert_eq!(report.outcome, Outcome::MoreThanOne);
        // What a limit would merge does not depend on the limit that is set.
        assert!(report.would_merge_at(88) && !report.would_merge_at(87));
    }

    #[test]
    fn what_a_share_of_the_overlap_would_merge_follows_the_other_limits() {
        let (f, fq, mut r, rq) = pair(80, b'5');
        // Six differences in an overlap of 40 bases: 85 %.
        for k in 0..6 {
            let at = 42 + 6 * k;
            r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        }
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::TooManyDifferences);
        assert!(report.would_merge_at(85) && !report.would_merge_at(86));
        assert!(report.would_merge_at(50));
        // A merged read that another limit leaves out is merged by no share.
        let short = Settings {
            max_merged_length: Some(119),
            ..settings()
        };
        let report = Merger::new(&short).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::TooManyDifferences);
        assert_eq!(report.would_merge, 0);
        // Reads that do not overlap are merged by none either.
        let (f, fq, r, rq) = pair(50, b'5');
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(
            (report.outcome, report.would_merge),
            (Outcome::NoOverlap, 0)
        );
    }

    #[test]
    fn limits_on_the_merged_read_are_applied_last() {
        let (f, mut fq, r, rq) = pair(80, b'5');
        let with = |change: fn(&mut Settings)| {
            let mut s = settings();
            change(&mut s);
            s
        };
        let too_short = with(|s| s.min_merged_length = Some(121));
        let too_long = with(|s| s.max_merged_length = Some(119));
        let fits = with(|s| {
            s.min_merged_length = Some(120);
            s.max_merged_length = Some(120);
        });
        assert_eq!(
            Merger::new(&too_short).merge(&f, &fq, &r, &rq).outcome,
            Outcome::MergedTooShort
        );
        assert_eq!(
            Merger::new(&too_long).merge(&f, &fq, &r, &rq).outcome,
            Outcome::MergedTooLong
        );
        merged(Merger::new(&fits).merge(&f, &fq, &r, &rq));

        fq[3] = OFFSET + 7;
        let good_bases = with(|s| s.min_quality = Some(8));
        let report = Merger::new(&good_bases).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::LowQuality);
        // How its reads lie is said for a pair that is merged or left
        // out for its differences; this one is neither.
        assert_eq!((report.placed, report.lowest_quality), (None, Some(7)));
        assert_eq!(report.would_merge, 0);
        let lower = with(|s| s.min_quality = Some(7));
        merged(Merger::new(&lower).merge(&f, &fq, &r, &rq));
    }

    #[test]
    fn an_unread_base_is_filled_in_from_the_other_read() {
        let (f, fq, mut r, mut rq) = pair(80, b'5');
        let at = 79 - 10;
        r[at] = b'N';
        rq[at] = b'#';
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!(
            m.differences, 1,
            "an N against a base counts as a difference"
        );
    }

    #[test]
    fn outcomes_are_numbered_in_the_order_they_are_checked() {
        assert_eq!(Outcome::Merged(Merged::default()).index(), 0);
        for (i, reason) in REASONS.iter().enumerate() {
            assert_eq!(reason.index(), i + 1);
        }
    }

    #[test]
    fn a_limit_applies_when_it_is_given() {
        // Nothing asked for: the share of the overlap alone, whatever
        // the number of differing bases.
        let usual = Settings::default();
        assert_eq!(
            (usual.max_differences, usual.min_identity),
            (None, Some(0.9))
        );
        assert!(usual.allows(13, 130) && !usual.allows(14, 130) && !usual.allows(5, 40));
        assert_eq!(usual.limits_in_words(), "on more than 10 % of the overlap");
        // With a number too, as usearch has it, both must hold.
        let both = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        assert!(both.allows(5, 100) && !both.allows(6, 100) && !both.allows(5, 40));
        assert_eq!(
            both.limits_in_words(),
            "at more than 5 bases or on more than 10 % of the overlap"
        );
        let by_share = Settings {
            max_differences: None,
            min_identity: Some(0.8),
            ..Settings::default()
        };
        assert!(by_share.allows(30, 150) && !by_share.allows(31, 150));
        assert_eq!(
            by_share.limits_in_words(),
            "on more than 20 % of the overlap"
        );
        let by_number = Settings {
            max_differences: Some(12),
            min_identity: None,
            ..Settings::default()
        };
        assert!(by_number.allows(12, 20) && !by_number.allows(13, 200));
        assert_eq!(by_number.limits_in_words(), "at more than 12 bases");
    }
}
