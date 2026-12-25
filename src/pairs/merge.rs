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

use super::laid::{joined, turn};
use super::limits::{whole_percent, Limits};
use super::outcome::{Differing, Merged, Outcome, Placed, Report};
use super::overlap::{choose, Choice, Finder, Overlap};
use super::quality::{self, Qualities, HIGHEST, OFFSET};
use super::settings::{Settings, LOWEST_PERCENT};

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
    use super::super::laid::complement;
    use super::*;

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
}
