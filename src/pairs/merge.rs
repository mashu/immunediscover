//! One pair of reads to one merged read.
//!
//! The steps:
//!
//! 1. A run of low-quality bases at the end of a read is cut off. A read
//!    left too short ends the pair.
//! 2. The reverse read is turned around (reverse complement, qualities
//!    reversed).
//! 3. The overlap is found: every way of laying the reads on each other
//!    without gaps is counted, and the overlap of the pair is the one
//!    way that keeps the limits ([`Settings::limits`]): enough bases
//!    that both reads have read, and few enough of them on which the
//!    reads differ. A base that a read has not read (N) is neither. A
//!    pair with no such way is left out, and so is a pair with more
//!    than one: its reads do not say which is right
//!    ([`super::overlap`]).
//! 4. The merged read is the forward read up to the overlap, the overlap,
//!    and the rest of the reverse read. Ends that stick out past the
//!    start of the other read are not part of the fragment and are left
//!    out.
//! 5. In the overlap a base both reads agree on is kept with a higher
//!    quality; where they differ, the base with the higher quality is
//!    kept (the forward one when equal) with a lower quality
//!    ([`super::quality`]). A base that one read has not read is taken
//!    from the other read with its quality ([`joined`]).
//! 6. Merged reads outside the asked limits are left out.
//!
//! The qualities of step 5 are those of Edgar and Flyvbjerg (2015).

use std::sync::Arc;

use super::limits::{whole_percent, Limits, MOST_BY_CHANCE};
use super::overlap::{choose, Choice, Finder, Overlap, Place};
use super::quality::{self, Qualities, HIGHEST, OFFSET};

/// What decides whether and how a pair is merged.
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    /// Bases of this quality or lower at the end of a read form its tail.
    pub tail_quality: u8,
    /// A tail is cut off when it has at least this many bases.
    pub min_tail: usize,
    /// A read shorter than this after the tail is cut ends the pair.
    pub min_length: usize,
    /// Fewest bases of the overlap that both reads must have read.
    pub min_overlap: usize,
    /// Most of these bases on which the reads may differ; `None`: any
    /// number.
    pub max_differences: Option<usize>,
    /// Smallest share of these bases on which the reads must agree (0
    /// to 1); 0: any share.
    pub min_identity: f64,
    /// Leave out pairs in which a read runs past the start of the other.
    pub discard_staggered: bool,
    pub min_merged_length: Option<usize>,
    pub max_merged_length: Option<usize>,
    /// Leave out merged reads with a base below this quality.
    pub min_quality: Option<u8>,
    /// Highest quality written for a merged base.
    pub max_quality: u8,
}

/// [`Report::would_merge`] speaks of no share of the overlap below this
/// many per cent.
pub const LOWEST_PERCENT: usize = 50;
/// The share of the overlap on which the two reads must agree unless
/// another is asked for. It is the only limit on their differences
/// unless a number of differing bases is set too: a number that fits a
/// short overlap leaves out the pairs with a long one, whose poor ends
/// lie in it.
pub const USUAL_MIN_IDENTITY: f64 = 0.9;

/// A share as per cent, with the digits it was given with: 0.9 is
/// "90", 0.875 is "87.5".
fn in_percent(share: f64) -> String {
    let text = format!("{:.8}", 100.0 * share);
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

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
            ("min-identity", self.min_identity.to_string()),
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

    /// The limits an overlap must keep.
    pub fn limits(&self) -> Limits {
        Limits {
            min_overlap: self.min_overlap,
            min_identity: self.min_identity,
            max_differences: self.max_differences,
        }
    }

    /// Why no pairs can be merged with these settings, as a sentence
    /// that names the options; `None` when they can.
    ///
    /// The limits on the overlap must be limits that chance does not
    /// keep ([`Limits::are_sure`]): with others, reads that have nothing
    /// in common would be merged, and reads that overlap would fit in
    /// more than one way.
    pub fn refusal(&self) -> Option<String> {
        if let (Some(min), Some(max)) = (self.min_merged_length, self.max_merged_length) {
            if min > max {
                return Some(format!(
                    "--min-merged-length ({min}) is larger than --max-merged-length ({max}): no read can be both. Give the shortest and the longest merged read to keep"
                ));
            }
        }
        let limits = self.limits();
        let by_chance = limits.kept_by_chance();
        if by_chance <= MOST_BY_CHANCE {
            return None;
        }
        let number = self
            .max_differences
            .map(|most| format!(" and --max-differences {most}"))
            .unwrap_or_default();
        let how_often = if by_chance >= 0.5 {
            "in most pairs".to_string()
        } else {
            format!("in about 1 pair of {:.0}", (1.0 / by_chance).round())
        };
        let mut advice = Vec::new();
        if let Some(bases) = limits.least_sure_overlap(self.min_overlap) {
            advice.push(format!(
                "with --min-identity {}{number}, give --min-overlap {bases} or more",
                self.min_identity
            ));
        }
        if let Some(percent) = limits.least_sure_percent() {
            advice.push(format!(
                "with --min-overlap {}{number}, give --min-identity {} or more",
                self.min_overlap,
                percent as f64 / 100.0
            ));
        }
        let advice = if advice.is_empty() {
            "Give a longer --min-overlap and a higher --min-identity".to_string()
        } else {
            let mut advice = advice.join("; or ");
            if let Some(first) = advice.get_mut(..1) {
                first.make_ascii_uppercase();
            }
            advice
        };
        Some(format!(
            "--min-overlap {} with --min-identity {}{number} would merge reads that do not overlap: two reads that have nothing in common keep these limits by chance {how_often}, and limits are accepted when at most 1 such pair of {:.0} keeps them. {advice}",
            self.min_overlap,
            self.min_identity,
            1.0 / MOST_BY_CHANCE,
        ))
    }

    /// Why an overlap in which both reads have read `compared` bases and
    /// differ at `differences` of them is not within the limits on the
    /// differences, in a sentence or two; `None` when it is. A limit
    /// that is set and kept is named too, so that it shows which of two
    /// limits leaves a pair out.
    pub fn why_not(&self, compared: usize, differences: usize) -> Option<String> {
        if self.limits().allows(compared, differences) || compared == 0 {
            return None;
        }
        let agreeing = compared.saturating_sub(differences);
        let number = self.max_differences.map(|most| {
            let bases = if differences == 1 { "base" } else { "bases" };
            if differences > most {
                let are = if most == 1 { "is" } else { "are" };
                format!("The reads differ at {differences} {bases} of the overlap, and at most {most} {are} allowed.")
            } else {
                format!("The reads differ at {differences} {bases} of the overlap, which is allowed (at most {most}).")
            }
        });
        // After the number the share speaks of "them" and "it"; alone,
        // of the reads and the overlap.
        let (who, of_what) = if number.is_some() {
            ("They", "it")
        } else {
            ("The reads", "the overlap")
        };
        let share = (self.min_identity > 0.0).then(|| {
            let asked = in_percent(self.min_identity);
            let enough = super::limits::agree_on(agreeing, compared, self.min_identity);
            let percent = 100.0 * agreeing as f64 / compared as f64;
            // Enough digits to tell the share from the limit it misses.
            let written = (1..=9)
                .map(|digits| format!("{percent:.digits$}"))
                .find(|written| {
                    enough || written.trim_end_matches('0').trim_end_matches('.') != asked
                })
                .unwrap_or_else(|| percent.to_string());
            if enough {
                format!("{who} agree on {written} % of {of_what}, which is enough (at least {asked} %).")
            } else {
                format!("{who} agree on {written} % of {of_what}, and at least {asked} % is asked for.")
            }
        });
        Some(
            [number, share]
                .into_iter()
                .flatten()
                .collect::<Vec<String>>()
                .join(" "),
        )
    }

    /// The limits on the differences in words: "at more than 5 bases or
    /// on more than 10 % of the overlap".
    pub fn limits_in_words(&self) -> String {
        let number = self
            .max_differences
            .map(|most| format!("at more than {most} bases"));
        let share = (self.min_identity > 0.0).then(|| {
            format!(
                "on more than {} % of the overlap",
                in_percent(1.0 - self.min_identity)
            )
        });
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
            min_identity: USUAL_MIN_IDENTITY,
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
    /// The reads overlap in no way: not within the limits, and not
    /// outside them on more bases than chance gives.
    NoOverlap,
    /// The reads overlap within the limits on their differences, on
    /// fewer bases than asked for.
    OverlapTooShort,
    Staggered,
    /// The reads overlap on enough bases, and differ on more of them
    /// than the limits allow.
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
    /// Place in a table of outcomes: 0 for merged, then the place among
    /// the [`REASONS`].
    pub fn index(&self) -> usize {
        REASONS
            .iter()
            .position(|reason| reason == self)
            .map_or(0, |place| place + 1)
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
    /// are: bit `n` for `100 - n` per cent, down to the lowest share
    /// that can be asked for ([`Merger::lowest_percent`]). A lower limit
    /// does not always merge what a higher one does: with it more
    /// overlaps keep the limits, and a pair can come to have more than
    /// one.
    pub would_merge: u64,
}

impl Report {
    /// Whether the pair would be merged with `percent` per cent of the
    /// overlap as `--min-identity` and no limit on the number of
    /// differing bases; `percent` from [`Merger::lowest_percent`] to
    /// 100. Not for any other per cent.
    pub fn would_merge_at(&self, percent: usize) -> bool {
        percent <= 100 && 100 - percent < 64 && self.would_merge >> (100 - percent) & 1 == 1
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
    /// Bases of the overlap that both reads have read, and those of
    /// them on which the reads differ.
    pub compared: usize,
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
/// given by its first base in each read and its length.
///
/// Where the reads agree the base gets a higher quality; where they
/// differ the base of higher quality is kept, the forward one when
/// equal, with a lower quality. A base that one read has not read (N)
/// is taken from the other read with the quality it has there; one that
/// neither has read stays unread, with the lower of its two qualities.
///
/// Returns the bases, their quality characters and the number of bases
/// on which the reads differ.
pub fn joined(
    qualities: &Qualities,
    (forward, forward_quality): (&[u8], &[u8]),
    (reverse, reverse_quality): (&[u8], &[u8]),
    (forward_start, reverse_start, overlap): (usize, usize, usize),
) -> (Vec<u8>, Vec<u8>, usize) {
    let part = |read: &'_ [u8], range: std::ops::Range<usize>| -> Vec<u8> {
        read.get(range).unwrap_or(&[]).to_vec()
    };
    let mut sequence = part(forward, 0..forward_start);
    let mut quality = part(forward_quality, 0..forward_start);
    let mut differences = 0;
    let first = forward
        .iter()
        .zip(forward_quality)
        .skip(forward_start)
        .take(overlap);
    let second = reverse
        .iter()
        .zip(reverse_quality)
        .skip(reverse_start)
        .take(overlap);
    for ((base1, character1), (base2, character2)) in first.zip(second) {
        let (q1, q2) = (quality::of(*character1), quality::of(*character2));
        let (base, q) = match Place::of(*base1, *base2) {
            Place::Same => (*base1, qualities.agree(q1, q2)),
            Place::Different => {
                differences += 1;
                let kept = if quality::forward_is_kept(q1, q2) {
                    *base1
                } else {
                    *base2
                };
                (kept, qualities.differ(q1, q2))
            }
            Place::ForwardAlone => (*base1, q1),
            Place::ReverseAlone => (*base2, q2),
            Place::Unread => (*base1, q1.min(q2)),
        };
        sequence.push(base);
        quality.push(OFFSET + q);
    }
    let rest = reverse_start + overlap;
    sequence.extend(part(reverse, rest..reverse.len()));
    quality.extend(part(reverse_quality, rest..reverse_quality.len()));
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
        let kept = |read: &'_ [u8], length: usize| -> Vec<u8> {
            read.get(..length).unwrap_or(read).to_vec()
        };
        let forward = kept(forward, placed.forward_length);
        let forward_quality = kept(forward_quality, placed.forward_length);
        let mut turned = kept(reverse, placed.reverse_length);
        turn(&mut turned);
        let mut turned_quality = kept(reverse_quality, placed.reverse_length);
        turned_quality.reverse();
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
    let tail = quality
        .iter()
        .rev()
        .take_while(|character| quality::of(**character) <= settings.tail_quality)
        .count();
    if tail > 0 && tail >= settings.min_tail {
        quality.len() - tail
    } else {
        quality.len()
    }
}

/// The base that pairs with `base` on the other strand; a letter for
/// several bases gives the letter for the bases that pair with them.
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

/// Turn a read around: the other strand, read from its own start.
fn turn(sequence: &mut [u8]) {
    sequence.reverse();
    for base in sequence {
        *base = complement(*base);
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
    lowest_percent: usize,
    reverse_sequence: Vec<u8>,
    reverse_quality: Vec<u8>,
}

impl Merger {
    pub fn new(settings: &Settings) -> Self {
        let limits = settings.limits();
        let share_alone = Limits {
            max_differences: None,
            ..limits
        };
        Merger {
            settings: settings.clone(),
            qualities: Arc::new(Qualities::new(settings.max_quality)),
            finder: Finder::new(&limits),
            // No share can be asked for: none is spoken of.
            lowest_percent: share_alone
                .least_sure_percent()
                .map_or(101, |percent| percent.max(LOWEST_PERCENT)),
            reverse_sequence: Vec::new(),
            reverse_quality: Vec::new(),
        }
    }

    /// The table of merged qualities this merger writes from.
    pub fn qualities(&self) -> &Qualities {
        &self.qualities
    }

    /// The lowest share of the overlap, in whole per cent, that
    /// [`Report::would_merge`] speaks of: the lowest that can be asked
    /// for as the only limit on the differences with the shortest
    /// overlap of these settings, a lower one being kept by chance
    /// ([`Limits::are_sure`]), and not below [`LOWEST_PERCENT`]. 101
    /// when no share can be asked for.
    pub fn lowest_percent(&self) -> usize {
        self.lowest_percent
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
        let forward_length = without_tail(forward_quality, settings).min(forward_sequence.len());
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
        let reverse_length = without_tail(reverse_quality, settings).min(reverse_sequence.len());
        result.reverse_tail_cut = reverse_length < reverse_quality.len();
        if reverse_length < settings.min_length {
            result.outcome = Outcome::ReverseTooShort;
            return result;
        }

        let forward = forward_sequence.get(..forward_length).unwrap_or(&[]);
        let forward_quality = forward_quality.get(..forward_length).unwrap_or(&[]);
        self.reverse_sequence.clear();
        self.reverse_sequence
            .extend_from_slice(reverse_sequence.get(..reverse_length).unwrap_or(&[]));
        turn(&mut self.reverse_sequence);
        self.reverse_quality.clear();
        self.reverse_quality
            .extend_from_slice(reverse_quality.get(..reverse_length).unwrap_or(&[]));
        self.reverse_quality.reverse();
        let reverse = &self.reverse_sequence;
        let reverse_quality = &self.reverse_quality;

        // Every overlap of the two reads, and the one that keeps the
        // limits.
        let limits = *self.finder.limits();
        let found = self.finder.overlaps(forward, reverse);
        let qualities = &self.qualities;
        let join = |overlap: &Overlap| -> Joined {
            let (sequence, quality, differences) = joined(
                qualities,
                (forward, forward_quality),
                (reverse, reverse_quality),
                (overlap.forward_start, overlap.reverse_start, overlap.length),
            );
            debug_assert_eq!(differences, overlap.differences);
            let lowest = quality
                .iter()
                .min()
                .map_or(0, |character| quality::of(*character));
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
        let choice = choose(found, |overlap| {
            limits.keeps(overlap.compared, overlap.differences)
        });
        result.outcome = match choice {
            Choice::Nowhere => Outcome::NoOverlap,
            Choice::Unclear => Outcome::MoreThanOne,
            Choice::OutsideLimits(overlap) if overlap.compared < settings.min_overlap => {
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
                    compared: overlap.compared,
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
        // on the differences. An overlap keeps every share up to the
        // one its reads agree on; the pair is merged by the shares that
        // one overlap alone keeps: those above the share of the second
        // best, up to that of the best.
        let mut best: Option<(usize, Overlap)> = None;
        let mut second = 0;
        for overlap in found {
            if overlap.compared < settings.min_overlap {
                continue;
            }
            let percent = whole_percent(overlap.agreeing(), overlap.compared);
            match best {
                Some((highest, _)) if percent <= highest => second = second.max(percent),
                _ => {
                    second = best.map_or(second, |(highest, _)| highest);
                    best = Some((percent, *overlap));
                }
            }
        }
        if let Some((highest, overlap)) = best {
            let lowest = (second + 1).max(self.lowest_percent);
            let merges = lowest <= highest
                && !left_out_as_staggered(&overlap)
                && match joined_here {
                    Some((joined, within_limits)) if joined == overlap => within_limits,
                    _ => join(&overlap).is_within_limits(),
                };
            if merges {
                result.would_merge = (lowest..=highest.min(100))
                    .filter(|percent| 100 - percent < 64)
                    .fold(0, |bits, percent| bits | 1u64 << (100 - percent));
            }
        }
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
        assert_eq!(both.why_not(100, 5), None);
        assert_eq!(
            both.why_not(130, 8).unwrap(),
            "The reads differ at 8 bases of the overlap, and at most 5 are allowed. They agree on 93.8 % of it, which is enough (at least 90 %)."
        );
        assert_eq!(
            both.why_not(20, 3).unwrap(),
            "The reads differ at 3 bases of the overlap, which is allowed (at most 5). They agree on 85.0 % of it, and at least 90 % is asked for."
        );
        // As the settings are when nothing is asked for.
        let share_alone = Settings::default();
        assert_eq!(share_alone.why_not(130, 8), None);
        assert_eq!(
            share_alone.why_not(130, 20).unwrap(),
            "The reads agree on 84.6 % of the overlap, and at least 90 % is asked for."
        );
        // A share that misses the limit by little is written out.
        assert_eq!(
            share_alone.why_not(10_000, 1001).unwrap(),
            "The reads agree on 89.99 % of the overlap, and at least 90 % is asked for."
        );
        // A limit is said with the digits it was given with.
        let finer = Settings {
            min_identity: 0.875,
            ..Settings::default()
        };
        assert_eq!(finer.why_not(40, 5), None);
        assert_eq!(
            finer.why_not(40, 6).unwrap(),
            "The reads agree on 85.0 % of the overlap, and at least 87.5 % is asked for."
        );
        assert_eq!(
            finer.limits_in_words(),
            "on more than 12.5 % of the overlap"
        );
        let number_alone = Settings {
            max_differences: Some(1),
            min_identity: 0.0,
            ..Settings::default()
        };
        assert_eq!(
            number_alone.why_not(40, 2).unwrap(),
            "The reads differ at 2 bases of the overlap, and at most 1 is allowed."
        );
    }

    /// Limits that reads keep by chance are refused, with the limits to
    /// give instead: the shortest overlap is 6 bases at any share (all
    /// of 6 bases agree by chance in one way of 4096, all of 5 in one
    /// of 1024, and there are two ways for every length).
    #[test]
    fn limits_that_chance_keeps_are_refused_with_what_to_give() {
        let with =
            |min_overlap: usize, min_identity: f64, max_differences: Option<usize>| Settings {
                min_overlap,
                min_identity,
                max_differences,
                ..Settings::default()
            };
        assert_eq!(Settings::default().refusal(), None);
        for (min_overlap, min_identity) in [(16, 0.8), (16, 0.7), (8, 0.9), (6, 0.9), (6, 1.0)] {
            assert_eq!(
                with(min_overlap, min_identity, None).refusal(),
                None,
                "{min_overlap} {min_identity}"
            );
        }
        // No share with a number of differing bases is fine too.
        assert_eq!(with(16, 0.0, Some(2)).refusal(), None);

        let said = with(5, 0.9, None).refusal().unwrap();
        assert!(
            said.starts_with(
                "--min-overlap 5 with --min-identity 0.9 would merge reads that do not overlap: two reads that have nothing in common keep these limits by chance in about 1 pair of "
            ),
            "{said}"
        );
        assert!(
            said.ends_with(
                ", and limits are accepted when at most 1 such pair of 1000 keeps them. With --min-identity 0.9, give --min-overlap 6 or more"
            ),
            "{said}"
        );
        let said = with(1, 1.0, None).refusal().unwrap();
        assert!(
            said.contains("by chance in most pairs")
                && said.ends_with("With --min-identity 1, give --min-overlap 6 or more"),
            "{said}"
        );
        // A share that is too low: a longer overlap or a higher share.
        // What is advised is accepted, and the next below it is not.
        let low = with(16, 0.5, None);
        let said = low.refusal().unwrap();
        let limits = low.limits();
        let bases = limits.least_sure_overlap(16).unwrap();
        let percent = limits.least_sure_percent().unwrap();
        assert!(
            bases > 16 && (51..100).contains(&percent),
            "{bases} {percent}"
        );
        assert!(
            said.ends_with(&format!(
                "With --min-identity 0.5, give --min-overlap {bases} or more; or with --min-overlap 16, give --min-identity {} or more",
                percent as f64 / 100.0
            )),
            "{said}"
        );
        assert_eq!(with(bases, 0.5, None).refusal(), None);
        assert!(with(bases - 1, 0.5, None).refusal().is_some());
        assert_eq!(with(16, percent as f64 / 100.0, None).refusal(), None);
        assert!(with(16, (percent - 1) as f64 / 100.0, None)
            .refusal()
            .is_some());
        // No limit on the differences at all.
        let said = with(16, 0.0, None).refusal().unwrap();
        assert!(
            said.contains("in most pairs")
                && said.ends_with(&format!(
                    "With --min-overlap 16, give --min-identity {} or more",
                    percent as f64 / 100.0
                )),
            "{said}"
        );
        // The number of differing bases is named when it is set.
        let said = with(4, 0.9, Some(1)).refusal().unwrap();
        assert!(
            said.starts_with(
                "--min-overlap 4 with --min-identity 0.9 and --max-differences 1 would merge"
            ) && said.ends_with(
                "With --min-identity 0.9 and --max-differences 1, give --min-overlap 6 or more"
            ),
            "{said}"
        );
        // The shortest and the longest merged read.
        let crossed = Settings {
            min_merged_length: Some(300),
            max_merged_length: Some(200),
            ..Settings::default()
        };
        assert_eq!(
            crossed.refusal().unwrap(),
            "--min-merged-length (300) is larger than --max-merged-length (200): no read can be both. Give the shortest and the longest merged read to keep"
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
        // Six differences spread over the overlap of 40 bases: 85 % of
        // it agree, and nine in ten must.
        for k in 0..6 {
            let at = 42 + 6 * k;
            r[at] = if r[at] == b'A' { b'C' } else { b'A' };
        }
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        let placed = result.placed.expect("the reads overlap");
        assert_eq!(
            (placed.overlap, placed.compared, placed.differences),
            (40, 40, 6)
        );
        assert_eq!(
            result.differing,
            Some(Differing {
                length: 120,
                overlap: 40,
                differences: 6
            })
        );
        let lenient = Settings {
            max_differences: Some(6),
            min_identity: 0.8,
            ..settings()
        };
        assert_eq!(
            merged(Merger::new(&lenient).merge(&f, &fq, &r, &rq)).differences,
            6
        );
        // The share alone also refuses, whatever the number allows.
        let by_share = Settings {
            max_differences: Some(6),
            ..settings()
        };
        let result = Merger::new(&by_share).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        // And so does the number, whatever the share allows.
        let by_number = Settings {
            max_differences: Some(5),
            min_identity: 0.8,
            ..settings()
        };
        let result = Merger::new(&by_number).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::TooManyDifferences);
        // A limit that is not set does not apply: with the share alone
        // at 80 %, or the number alone at six, the pair is merged. (Six
        // differing bases in an overlap of 16 are what chance gives too
        // often; from 20 bases on the number alone is a limit.)
        for (max_differences, min_identity, min_overlap) in [(None, 0.8, 16), (Some(6), 0.0, 20)] {
            let one = Settings {
                max_differences,
                min_identity,
                min_overlap,
                ..settings()
            };
            assert_eq!(one.refusal(), None);
            let report = Merger::new(&one).merge(&f, &fq, &r, &rq);
            // How the reads lie is said for every pair that overlaps.
            let placed = report.placed.expect("the reads overlap");
            assert_eq!((placed.overlap, placed.differences), (40, 6));
            assert_eq!(merged(report).differences, 6);
        }

        // Reads that do not reach each other.
        let (f, fq, r, rq) = pair(50, b'5');
        let result = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(result.outcome, Outcome::NoOverlap);
        assert_eq!((result.placed, result.differing), (None, None));
    }

    /// Reads that overlap on fewer bases than asked for are told apart
    /// from reads that do not overlap, as long as chance does not give
    /// that many bases.
    #[test]
    fn an_overlap_shorter_than_asked_for_is_said_to_be_too_short() {
        // Reads of 66 bases of the fragment of 120 share 12 bases.
        let (f, fq, r, rq) = pair(66, b'5');
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::OverlapTooShort);
        assert_eq!(report.outcome.in_words(), "overlap too short");
        assert_eq!(
            (report.placed, report.differing, report.would_merge),
            (None, None, 0)
        );
        // Asked for 12 bases, the pair is merged.
        let shorter = Settings {
            min_overlap: 12,
            ..settings()
        };
        let m = merged(Merger::new(&shorter).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!((m.overlap, m.differences), (12, 0));
        // Asked for 13, it is too short again, by one base.
        let longer = Settings {
            min_overlap: 13,
            ..settings()
        };
        let report = Merger::new(&longer).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::OverlapTooShort);
        // Four bases that agree are what chance gives everywhere: reads
        // of 62 bases share them, and have no overlap.
        let (f, fq, r, rq) = pair(62, b'5');
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::NoOverlap);
    }

    /// The forward and the reverse read follow one rule, however short
    /// they are: a read of 8 bases that lies at the end of the other is
    /// merged with it, whichever of the two it is. (A reverse read
    /// below 10 bases had no overlap, a forward read of 5 had one.)
    #[test]
    fn a_short_read_is_laid_like_any_other_whichever_of_the_two_it_is() {
        let short = Settings {
            min_length: 0,
            min_overlap: 8,
            ..Settings::default()
        };
        assert_eq!(short.refusal(), None);
        let long_quality = vec![b'I'; 100];
        let short_quality = vec![b'I'; 8];
        // The forward read is the first 100 bases, the reverse read the
        // last 8 of them.
        let report = Merger::new(&short).merge(
            &FRAGMENT[..100],
            &long_quality,
            &turned(&FRAGMENT[92..100]),
            &short_quality,
        );
        let m = merged(report);
        assert_eq!(m.sequence, &FRAGMENT[..100]);
        assert_eq!((m.overlap, m.overlap_start, m.staggered), (8, 92, false));
        // The forward read is the first 8 bases, the reverse read all
        // 100.
        let report = Merger::new(&short).merge(
            &FRAGMENT[..8],
            &short_quality,
            &turned(&FRAGMENT[..100]),
            &long_quality,
        );
        let m = merged(report);
        assert_eq!(m.sequence, &FRAGMENT[..100]);
        assert_eq!((m.overlap, m.overlap_start, m.staggered), (8, 0, false));
        // Reads of no bases at all are a pair without an overlap.
        let report = Merger::new(&short).merge(b"", b"", &FRAGMENT[..100], &long_quality);
        assert_eq!(report.outcome, Outcome::NoOverlap);
        let report = Merger::new(&short).merge(&FRAGMENT[..100], &long_quality, b"", b"");
        assert_eq!(report.outcome, Outcome::NoOverlap);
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
        let mut merger = Merger::new(&settings());
        let report = merger.merge(&forward, &quality, &reverse, &quality);
        // With the copies on each other the reads share 72 bases: the
        // first 72 of the fragment lie on those from base 110 on. The
        // share on which they agree there, counted here, is far below
        // nine in ten; a limit at or below it would give the pair two
        // overlaps.
        let agreeing = (0..72)
            .filter(|at| fragment[*at] == fragment[110 + at])
            .count();
        let of_the_copies = 100 * agreeing / 72;
        assert!((30..80).contains(&agreeing), "{agreeing}");
        for percent in merger.lowest_percent()..=100 {
            assert_eq!(
                report.would_merge_at(percent),
                percent > of_the_copies,
                "{percent} %, the copies agree on {of_the_copies} %"
            );
        }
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
    /// wrong base stands. Where the reads also fit 20 bases further, as
    /// they do when both end in copies of a unit of 20 bases, the pair
    /// fits in two ways and is left out.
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

    /// An overlap is found at every limit that is accepted, wherever
    /// its differing bases stand: ten shared bases of which one
    /// differs, with nine in ten asked for; sixteen of which four
    /// differ, with seven in ten. (Such pairs had "no overlap found":
    /// an overlap had to hold a stretch on which the reads agreed
    /// well, and these hold none.)
    #[test]
    fn an_overlap_is_found_at_every_limit_that_is_accepted() {
        let longest = bases(11, 191);
        let other = |base: u8| if base == b'A' { b'C' } else { b'A' };
        for (min_overlap, min_identity, differing) in [
            (10usize, 0.9, vec![0usize]),
            (10, 0.9, vec![9]),
            (11, 0.9, vec![5]),
            (16, 0.7, vec![0, 5, 10, 15]),
            (16, 0.7, vec![3, 6, 9, 12]),
            (16, 0.8, vec![4, 8, 12]),
        ] {
            let with = Settings {
                min_overlap,
                min_identity,
                ..settings()
            };
            assert_eq!(with.refusal(), None);
            // Reads of 100 bases that share exactly as many bases as
            // asked for.
            let fragment = &longest[..200 - min_overlap];
            let length = 100;
            let (forward, mut reverse, quality) = reads_of(fragment, length);
            for at in &differing {
                // Base `at` of the overlap, counted in the reverse read
                // as it was read.
                let place = length - 1 - at;
                reverse[place] = other(reverse[place]);
            }
            let report = Merger::new(&with).merge(&forward, &quality, &reverse, &quality);
            let m = merged(report);
            assert_eq!(m.sequence.len(), fragment.len());
            assert_eq!(
                (m.overlap, m.differences),
                (min_overlap, differing.len()),
                "--min-overlap {min_overlap} --min-identity {min_identity}"
            );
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

        let mut merger = Merger::new(&settings());
        let lowest = merger.lowest_percent();
        let report = merger.merge(&forward, &quality, &reverse, &quality);
        // 21 of 24 bases are 87.5 %: from 88 % up one overlap is left.
        assert!(report.would_merge_at(100) && report.would_merge_at(88));
        assert!(!report.would_merge_at(87) && !report.would_merge_at(lowest));
        let m = merged(report);
        assert_eq!(m.sequence, fragment);
        assert_eq!((m.overlap, m.differences), (48, 0));

        let lower = Settings {
            min_identity: 0.85,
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
        let mut merger = Merger::new(&settings());
        let report = merger.merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::TooManyDifferences);
        assert!(report.would_merge_at(85) && !report.would_merge_at(86));
        // Down to the lowest share that can be asked for with an overlap
        // of 16 bases, and no further: a lower one is kept by chance.
        let lowest = merger.lowest_percent();
        assert!((51..85).contains(&lowest), "{lowest}");
        assert!(report.would_merge_at(lowest) && !report.would_merge_at(lowest - 1));
        let at_the_lowest = Settings {
            min_identity: lowest as f64 / 100.0,
            ..settings()
        };
        assert_eq!(at_the_lowest.refusal(), None);
        let below_it = Settings {
            min_identity: (lowest - 1) as f64 / 100.0,
            ..settings()
        };
        assert!(below_it.refusal().is_some());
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

    /// A base that a read has not read (N) says nothing: it is no
    /// difference and no base the reads share, and the merged read has
    /// the base of the other read there, with the quality it has in
    /// that read.
    #[test]
    fn a_base_that_one_read_has_not_read_is_taken_from_the_other() {
        // Base 50 of the fragment is base 69 of the reverse read.
        let at = 79 - 10;
        let (f, fq, mut r, mut rq) = pair(80, b'5');
        r[at] = b'N';
        rq[at] = b'#';
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        let placed = report.placed.expect("the reads overlap");
        assert_eq!(
            (placed.overlap, placed.compared, placed.differences),
            (40, 39, 0)
        );
        let m = merged(report);
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!((m.overlap, m.differences), (40, 0));
        // The quality of the forward read alone there; next to it, two
        // bases of Q 20 that agree.
        assert_eq!(m.quality[50], b'5');
        assert_eq!((m.quality[49], m.quality[51]), (OFFSET + 42, OFFSET + 42));

        // The forward read has not read it: the base of the reverse
        // read, with its quality (30).
        let (mut f, mut fq, r, mut rq) = pair(80, b'5');
        f[50] = b'N';
        fq[50] = b'#';
        rq[at] = b'?';
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence, FRAGMENT);
        assert_eq!((m.differences, m.quality[50]), (0, b'?'));

        // Neither read has: the base stays unread, with the lower of
        // the two qualities.
        let (mut f, mut fq, mut r, mut rq) = pair(80, b'5');
        f[50] = b'N';
        r[at] = b'N';
        fq[50] = b'%';
        rq[at] = b'#';
        let m = merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        assert_eq!(m.sequence[50], b'N');
        assert_eq!(m.quality[50], b'#');
        assert_eq!(
            (&m.sequence[..50], &m.sequence[51..]),
            (&FRAGMENT[..50], &FRAGMENT[51..])
        );
        assert_eq!(m.differences, 0);

        // Many unread bases do not count against the pair: ten of the
        // forty are not differences, and the thirty others agree.
        let (f, fq, mut r, rq) = pair(80, b'5');
        for base in &mut r[45..55] {
            *base = b'N';
        }
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(report.placed.map(|placed| placed.compared), Some(30));
        assert_eq!(merged(report).sequence, FRAGMENT);

        // They do not count towards the overlap either: reads of 68
        // bases share 16 places, and with one of them unread there are
        // 15 bases to compare, one short of what is asked for.
        let (mut f, fq, r, rq) = pair(68, b'5');
        merged(Merger::new(&settings()).merge(&f, &fq, &r, &rq));
        f[60] = b'N';
        let report = Merger::new(&settings()).merge(&f, &fq, &r, &rq);
        assert_eq!(report.outcome, Outcome::OverlapTooShort);
    }

    #[test]
    fn outcomes_are_numbered_in_the_order_they_are_checked() {
        assert_eq!(Outcome::Merged(Merged::default()).index(), 0);
        for (i, reason) in REASONS.iter().enumerate() {
            assert_eq!(reason.index(), i + 1);
        }
        // Every reason has words of its own.
        let mut words: Vec<&str> = REASONS.iter().map(Outcome::in_words).collect();
        words.sort_unstable();
        words.dedup();
        assert_eq!(words.len(), REASONS.len());
    }

    #[test]
    fn a_limit_applies_when_it_is_given() {
        // Nothing asked for: the share of the overlap alone, whatever
        // the number of differing bases.
        let usual = Settings::default();
        assert_eq!((usual.max_differences, usual.min_identity), (None, 0.9));
        let limits = usual.limits();
        assert!(limits.allows(130, 13) && !limits.allows(130, 14) && !limits.allows(40, 5));
        assert_eq!(usual.limits_in_words(), "on more than 10 % of the overlap");
        // With a number too, both must hold.
        let both = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        let limits = both.limits();
        assert!(limits.allows(100, 5) && !limits.allows(100, 6) && !limits.allows(40, 5));
        assert_eq!(
            both.limits_in_words(),
            "at more than 5 bases or on more than 10 % of the overlap"
        );
        let by_share = Settings {
            max_differences: None,
            min_identity: 0.8,
            ..Settings::default()
        };
        let limits = by_share.limits();
        assert!(limits.allows(150, 30) && !limits.allows(150, 31));
        assert_eq!(
            by_share.limits_in_words(),
            "on more than 20 % of the overlap"
        );
        let by_number = Settings {
            max_differences: Some(12),
            min_identity: 0.0,
            ..Settings::default()
        };
        let limits = by_number.limits();
        assert!(limits.allows(20, 12) && !limits.allows(200, 13));
        assert_eq!(by_number.limits_in_words(), "at more than 12 bases");
        // The settings by the names of their options.
        let named = by_number.named();
        assert!(named.contains(&("min-identity", "0".to_string())));
        assert!(named.contains(&("max-differences", "12".to_string())));
        assert!(usual.named().contains(&("min-identity", "0.9".to_string())));
        assert!(usual.named().contains(&("max-differences", String::new())));
    }
}
