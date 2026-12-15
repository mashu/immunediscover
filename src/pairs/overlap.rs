//! Where the two reads of a pair overlap.
//!
//! The reads are compared without gaps: an insertion or deletion in one
//! read would be a sequencing error of a kind that is rare on the
//! instruments that produce read pairs, and allowing gaps would let
//! unrelated reads be joined.
//!
//! Every way of laying the two reads on each other is counted in full
//! ([`Finder::overlaps`]): how many bases of it both reads have read,
//! and on how many of these they differ. A base that a read has not
//! read (N, or any other letter that is not A, C, G or T) says nothing:
//! its place is neither a base the reads share nor a difference
//! ([`Place::of`]). Nothing is looked for by a shortcut that could miss
//! an overlap, so what is found does not depend on where in an overlap
//! the differences stand, on what the fragment repeats, or on the
//! limits: a way in which the reads overlap is found at every setting.
//!
//! In which ways the reads overlap is said by the limits
//! ([`super::limits`]): a way within the limits of the run, and a way
//! outside them on which the reads still agree more than chance gives,
//! which tells what is wrong with a pair that is left out. Which of
//! these is the overlap of the pair is decided by the limits alone
//! ([`choose`]): the one way that keeps them is taken, and more than
//! one leaves the pair without an answer.
//!
//! The counting is done on 64 bases at a time ([`Planes`]), and a way
//! is given up as soon as it has more differences than any overlap of
//! its length may have, which is after the first 64 bases for nearly
//! all of them.

use super::limits::{Limits, Widest};
use crate::distance::agree;

/// Whether a letter stands for a base that was read: A, C, G, T or U.
/// Any other letter (N, as a rule) stands for a base the instrument
/// could not tell.
pub fn is_read(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T' | b'U')
}

/// A letter of a read as a letter of DNA: U is T, as it is written for
/// RNA; every other letter stays what it is.
pub(crate) fn as_dna(letter: u8) -> u8 {
    if letter == b'U' {
        b'T'
    } else {
        letter
    }
}

/// Whether two letters of bases that were read ([`is_read`]) stand for
/// the same base ([`same_base`], with U taken as T).
fn same_base(first: u8, second: u8) -> bool {
    agree(as_dna(first), as_dna(second))
}

/// What the two reads say at one place where they lie on each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    /// Both have read the base, and the same one.
    Same,
    /// Both have read the base, and not the same one: a difference.
    Different,
    /// The forward read alone has read the base.
    ForwardAlone,
    /// The reverse read alone has read the base.
    ReverseAlone,
    /// Neither read has read the base.
    Unread,
}

impl Place {
    /// What the letter of the forward read and the letter of the
    /// turned-around reverse read say at the place they share.
    pub fn of(forward: u8, reverse: u8) -> Place {
        match (is_read(forward), is_read(reverse)) {
            (true, true) if same_base(forward, reverse) => Place::Same,
            (true, true) => Place::Different,
            (true, false) => Place::ForwardAlone,
            (false, true) => Place::ReverseAlone,
            (false, false) => Place::Unread,
        }
    }
}

/// Everything two reads share when they lie on each other in one way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Overlap {
    /// Bases of the forward read before the overlap.
    pub forward_start: usize,
    /// Bases of the turned-around reverse read before the overlap. Not 0
    /// only when the reverse read runs past the start of the forward read.
    pub reverse_start: usize,
    /// Places at which the two reads lie on each other.
    pub length: usize,
    /// Places among them at which both reads have read the base: the
    /// bases that can be compared.
    pub compared: usize,
    /// Bases among these that are not the same in both reads.
    pub differences: usize,
}

impl Overlap {
    /// Whether a read runs past the start of the other: the fragment is
    /// shorter than a read, and the ends that stick out are not part of
    /// it.
    pub fn is_staggered(&self, forward_length: usize) -> bool {
        self.reverse_start > 0 || self.forward_start + self.length < forward_length
    }

    /// Bases on which the two reads agree.
    pub fn agreeing(&self) -> usize {
        self.compared - self.differences
    }
}

/// Which of the overlaps of two reads is the overlap of the pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Choice {
    /// The reads overlap in no way, however they are laid.
    Nowhere,
    /// The one overlap that keeps the limits.
    Here(Overlap),
    /// More than one overlap keeps the limits. The fragment then repeats
    /// a part of itself, and how often cannot be read from two reads
    /// that both end inside the repeats: every one of these overlaps
    /// gives a merged read that both reads confirm, of another length.
    Unclear,
    /// No overlap keeps the limits; this is the one on which the reads
    /// agree on the most bases.
    OutsideLimits(Overlap),
}

/// Choose among the overlaps that [`Finder::overlaps`] found; `keeps`
/// says whether an overlap is within the limits that are set.
///
/// The overlap that keeps the limits is taken when it is the only one.
/// The order in which the overlaps were found plays no part.
pub fn choose(found: &[Overlap], keeps: impl Fn(&Overlap) -> bool) -> Choice {
    let mut kept = found.iter().filter(|overlap| keeps(overlap));
    match (kept.next(), kept.next()) {
        (Some(only), None) => Choice::Here(*only),
        (Some(_), Some(_)) => Choice::Unclear,
        // Most agreeing bases first, then the fewest differing ones,
        // then the one that starts first: an order that the reads alone
        // decide.
        (None, _) => found
            .iter()
            .min_by_key(|overlap| {
                (
                    std::cmp::Reverse(overlap.agreeing()),
                    overlap.differences,
                    overlap.forward_start,
                    overlap.reverse_start,
                )
            })
            .map_or(Choice::Nowhere, |best| Choice::OutsideLimits(*best)),
    }
}

/// A read as three rows of bits, one bit per base and 64 bases per
/// number: whether the base was read, and the two bits of its number (A
/// 0, C 1, G 2, T 3). Two reads are then compared 64 bases at a time.
#[derive(Debug, Clone, Default)]
struct Planes {
    read: Vec<u64>,
    low: Vec<u64>,
    high: Vec<u64>,
}

impl Planes {
    /// Write `sequence` into the rows. They end in numbers without
    /// bases, so that 64 bases can be taken from any place of the read.
    fn fill(&mut self, sequence: &[u8]) {
        let numbers = sequence.len() / 64 + 2;
        for row in [&mut self.read, &mut self.low, &mut self.high] {
            row.clear();
            row.resize(numbers, 0);
        }
        let rows = self
            .read
            .iter_mut()
            .zip(self.low.iter_mut())
            .zip(self.high.iter_mut());
        for (bases, ((read, low), high)) in sequence.chunks(64).zip(rows) {
            for (bit, base) in bases.iter().enumerate() {
                let (is_read, number) = match base {
                    b'A' => (1u64, 0u64),
                    b'C' => (1, 1),
                    b'G' => (1, 2),
                    b'T' | b'U' => (1, 3),
                    _ => (0, 0),
                };
                *read |= is_read << bit;
                *low |= (number & 1) << bit;
                *high |= (number >> 1) << bit;
            }
        }
    }

    /// The numbers of the three rows from base `start` on, 64 bases to
    /// each.
    fn from(&self, start: usize) -> impl Iterator<Item = (u64, u64, u64)> + '_ {
        let (first, by) = (start / 64, start % 64);
        shifted(&self.read, first, by)
            .zip(shifted(&self.low, first, by))
            .zip(shifted(&self.high, first, by))
            .map(|((read, low), high)| (read, low, high))
    }

    /// The bases that both reads have read and those on which they
    /// differ, on the `length` places from base `start` of this read
    /// and from the first base of `other`. `None` as soon as there are
    /// `too_many` differences or more.
    fn count(
        &self,
        start: usize,
        other: &Planes,
        length: usize,
        too_many: usize,
    ) -> Option<(usize, usize)> {
        let (mut compared, mut differences) = (0usize, 0usize);
        let mut left = length;
        for (mine, theirs) in self.from(start).zip(other.from(0)) {
            if left == 0 {
                break;
            }
            let within = if left >= 64 {
                u64::MAX
            } else {
                (1u64 << left) - 1
            };
            left = left.saturating_sub(64);
            let both = mine.0 & theirs.0 & within;
            let differ = ((mine.1 ^ theirs.1) | (mine.2 ^ theirs.2)) & both;
            compared += both.count_ones() as usize;
            differences += differ.count_ones() as usize;
            if differences >= too_many {
                return None;
            }
        }
        Some((compared, differences))
    }
}

/// A row of bits from its number `first` on, moved down by `by` bits:
/// 64 bases that begin anywhere in the read.
fn shifted(row: &[u64], first: usize, by: usize) -> impl Iterator<Item = u64> + '_ {
    let row = row.get(first..).unwrap_or(&[]);
    row.iter().zip(row.iter().skip(1)).map(move |(here, next)| {
        // The bases of the next number come in above; in two steps, so
        // that none comes in when the start is the first base of a
        // number.
        (here >> by) | ((next << 1) << (63 - by))
    })
}

/// Finds the overlaps of two reads. Keeps its working memory between
/// reads; one per thread.
#[derive(Debug, Clone)]
pub struct Finder {
    limits: Limits,
    widest: Widest,
    /// For every number of places two reads can share, the fewest
    /// differences with which a way of that many places is no overlap,
    /// however many of its bases were read.
    too_many: Vec<usize>,
    forward: Planes,
    reverse: Planes,
    found: Vec<Overlap>,
}

impl Finder {
    /// A finder of the overlaps that `limits` and the widest limits
    /// beside them ([`Limits::widest`]) say are overlaps.
    pub fn new(limits: &Limits) -> Self {
        Finder {
            limits: *limits,
            widest: limits.widest(),
            too_many: vec![0],
            forward: Planes::default(),
            reverse: Planes::default(),
            found: Vec::new(),
        }
    }

    /// The limits of the run.
    pub fn limits(&self) -> &Limits {
        &self.limits
    }

    /// The widest limits beside them, which say what an overlap outside
    /// the limits is.
    pub fn widest(&self) -> &Widest {
        &self.widest
    }

    /// Whether a way of laying two reads in which both have read
    /// `compared` bases and differ at `differences` of them is an
    /// overlap: within the limits, or outside them and still more than
    /// chance gives.
    pub fn is_overlap(&self, compared: usize, differences: usize) -> bool {
        self.limits.keeps(compared, differences)
            || self.widest.holds(&self.limits, compared, differences)
    }

    /// Make [`Finder::too_many`] reach ways of `length` places.
    fn reach(&mut self, length: usize) {
        while self.too_many.len() <= length {
            let compared = self.too_many.len();
            // Fewer differences never make an overlap of what is none:
            // the first number that is too many is found by halving.
            let (mut allowed, mut refused) = (0, compared + 1);
            if !self.is_overlap(compared, 0) {
                refused = 0;
            }
            while refused > allowed + 1 {
                let middle = allowed + (refused - allowed) / 2;
                if self.is_overlap(compared, middle) {
                    allowed = middle;
                } else {
                    refused = middle;
                }
            }
            let before = self.too_many.last().copied().unwrap_or(0);
            self.too_many.push(refused.max(before));
        }
    }

    /// Every way of laying the forward read and the turned-around
    /// reverse read on each other without gaps in which they overlap
    /// ([`Finder::is_overlap`]). Each way is given once, in an order
    /// that follows from the reads alone: first those in which the
    /// reverse read begins at a base of the forward read, from its
    /// first base on, then those in which it begins before it.
    pub fn overlaps(&mut self, forward: &[u8], reverse: &[u8]) -> &[Overlap] {
        self.found.clear();
        self.forward.fill(forward);
        self.reverse.fill(reverse);
        self.reach(forward.len().min(reverse.len()));
        for forward_start in 0..forward.len() {
            let length = (forward.len() - forward_start).min(reverse.len());
            self.look_at(forward_start, 0, length);
        }
        for reverse_start in 1..reverse.len() {
            let length = forward.len().min(reverse.len() - reverse_start);
            self.look_at(0, reverse_start, length);
        }
        &self.found
    }

    /// Count one way of laying the reads, and keep it when it is an
    /// overlap. One of the two starts is 0.
    fn look_at(&mut self, forward_start: usize, reverse_start: usize, length: usize) {
        let too_many = self.too_many.get(length).copied().unwrap_or(0);
        if too_many == 0 {
            return;
        }
        let counted = if reverse_start == 0 {
            self.forward
                .count(forward_start, &self.reverse, length, too_many)
        } else {
            self.reverse
                .count(reverse_start, &self.forward, length, too_many)
        };
        if let Some((compared, differences)) = counted {
            if self.is_overlap(compared, differences) {
                self.found.push(Overlap {
                    forward_start,
                    reverse_start,
                    length,
                    compared,
                    differences,
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FRAGMENT: &[u8] =
        b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCAT";

    /// Numbers that follow from `seed` alone.
    struct Numbers(u64);

    impl Numbers {
        fn next(&mut self, below: usize) -> usize {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as usize % below
        }
    }

    /// Bases that follow from `seed` alone and repeat nothing of note.
    fn bases(seed: u64, length: usize) -> Vec<u8> {
        let mut numbers = Numbers(seed);
        (0..length).map(|_| b"ACGT"[numbers.next(4)]).collect()
    }

    /// The limits as they are without options: 16 bases, nine in ten
    /// agreeing.
    const USUAL: Limits = Limits {
        min_overlap: 16,
        min_identity: 0.9,
        max_differences: None,
    };

    fn usual(overlap: &Overlap) -> bool {
        USUAL.keeps(overlap.compared, overlap.differences)
    }

    fn overlaps(forward: &[u8], reverse: &[u8]) -> Vec<Overlap> {
        Finder::new(&USUAL).overlaps(forward, reverse).to_vec()
    }

    /// The overlaps of two reads that keep the usual limits.
    fn within(forward: &[u8], reverse: &[u8]) -> Vec<Overlap> {
        let mut found = overlaps(forward, reverse);
        found.retain(usual);
        found
    }

    /// Every way of laying two reads on each other, each counted place
    /// by place from the letters: what the finder must give for the
    /// ways that are overlaps.
    fn by_hand(forward: &[u8], reverse: &[u8]) -> Vec<Overlap> {
        let way = |forward_start: usize, reverse_start: usize| {
            let places: Vec<Place> = forward[forward_start..]
                .iter()
                .zip(&reverse[reverse_start..])
                .map(|(first, second)| Place::of(*first, *second))
                .collect();
            let differences = places
                .iter()
                .filter(|place| **place == Place::Different)
                .count();
            let same = places.iter().filter(|place| **place == Place::Same).count();
            Overlap {
                forward_start,
                reverse_start,
                length: places.len(),
                compared: same + differences,
                differences,
            }
        };
        let mut ways: Vec<Overlap> = (0..forward.len()).map(|start| way(start, 0)).collect();
        ways.extend((1..reverse.len()).map(|start| way(0, start)));
        ways
    }

    #[test]
    fn a_letter_that_is_no_base_says_nothing() {
        assert_eq!(Place::of(b'A', b'A'), Place::Same);
        assert_eq!(Place::of(b'A', b'C'), Place::Different);
        assert_eq!(Place::of(b'T', b'U'), Place::Same);
        assert_eq!(Place::of(b'U', b'G'), Place::Different);
        assert_eq!(Place::of(b'N', b'A'), Place::ReverseAlone);
        assert_eq!(Place::of(b'G', b'N'), Place::ForwardAlone);
        assert_eq!(Place::of(b'N', b'N'), Place::Unread);
        // Letters for several bases, a gap and anything else are bases
        // that were not read.
        for other in [b'R', b'Y', b'-', b'.', b'*', b'n', b'a', 0, 255] {
            assert_eq!(Place::of(other, b'A'), Place::ReverseAlone, "{other}");
            assert_eq!(Place::of(b'T', other), Place::ForwardAlone, "{other}");
            assert_eq!(Place::of(other, other), Place::Unread, "{other}");
        }
    }

    /// The rows of bits count what the letters say, for every pair of
    /// letters and at every place of a number of 64.
    #[test]
    fn the_rows_of_bits_count_what_the_letters_say() {
        let (mut first, mut second) = (Planes::default(), Planes::default());
        for letter in 0..=255u8 {
            for other in [b'A', b'C', b'G', b'T', b'U', b'N', b'R', b'a', letter] {
                let place = Place::of(letter, other);
                let expected = (
                    usize::from(matches!(place, Place::Same | Place::Different)),
                    usize::from(place == Place::Different),
                );
                for at in [0usize, 1, 62, 63, 64, 65, 127, 128, 130] {
                    let mut forward = vec![b'N'; at];
                    forward.push(letter);
                    first.fill(&forward);
                    second.fill(&[other]);
                    assert_eq!(
                        first.count(at, &second, 1, usize::MAX),
                        Some(expected),
                        "{letter} on {other} at {at}"
                    );
                }
            }
        }
        // Too many differences end the count; as many as allowed do not.
        first.fill(b"ACGTACGT");
        second.fill(b"ACGAACGA");
        assert_eq!(first.count(0, &second, 8, 3), Some((8, 2)));
        assert_eq!(first.count(0, &second, 8, 2), None);
        // Only the places asked for are counted.
        assert_eq!(first.count(0, &second, 3, 3), Some((3, 0)));
        assert_eq!(first.count(4, &second, 4, 3), Some((4, 1)));
        assert_eq!(first.count(0, &second, 0, 1), Some((0, 0)));
    }

    /// The finder gives exactly the ways that are overlaps, counted as
    /// by hand: for reads of every length, with bases that were not
    /// read, with repeats, and at limits of every kind.
    #[test]
    fn every_way_of_laying_the_reads_is_counted_as_by_hand() {
        let all_limits = [
            USUAL,
            Limits {
                min_overlap: 6,
                min_identity: 1.0,
                max_differences: None,
            },
            Limits {
                min_overlap: 10,
                min_identity: 0.8,
                max_differences: None,
            },
            Limits {
                min_overlap: 30,
                min_identity: 0.7,
                max_differences: Some(4),
            },
            Limits {
                min_overlap: 12,
                min_identity: 0.0,
                max_differences: Some(2),
            },
            // Limits that chance keeps: every way that keeps them is
            // given all the same.
            Limits {
                min_overlap: 1,
                min_identity: 0.0,
                max_differences: None,
            },
            Limits {
                min_overlap: 4,
                min_identity: 0.5,
                max_differences: None,
            },
        ];
        let mut numbers = Numbers(0x0E5E_ED01);
        let mut pairs = 0;
        let mut with_overlaps = 0;
        for limits in all_limits {
            let mut finder = Finder::new(&limits);
            for round in 0..400 {
                // A fragment that may repeat a unit, and reads from its
                // two ends that may be longer than it.
                let unit = bases(numbers.next(1 << 30) as u64, 1 + numbers.next(12));
                let mut fragment = bases(numbers.next(1 << 30) as u64, numbers.next(120));
                if round % 3 == 0 {
                    for _ in 0..numbers.next(12) {
                        fragment.extend_from_slice(&unit);
                    }
                    fragment.extend(bases(numbers.next(1 << 30) as u64, numbers.next(60)));
                }
                let mut read = |from_start: bool| {
                    let length = numbers.next(210);
                    let mut read: Vec<u8> = if from_start {
                        fragment.iter().copied().take(length).collect()
                    } else {
                        let skipped = fragment.len().saturating_sub(length);
                        fragment[skipped..].to_vec()
                    };
                    // Ends that stick out, wrong bases and unread ones.
                    if numbers.next(4) == 0 {
                        let more = bases(numbers.next(1 << 30) as u64, numbers.next(40));
                        if from_start {
                            read.extend(more);
                        } else {
                            read.splice(0..0, more);
                        }
                    }
                    for base in &mut read {
                        match numbers.next(40) {
                            0 => *base = b"ACGT"[numbers.next(4)],
                            1 if round % 2 == 0 => *base = b'N',
                            _ => {}
                        }
                    }
                    read
                };
                let (forward, reverse) = (read(true), read(false));
                let expected: Vec<Overlap> = by_hand(&forward, &reverse)
                    .into_iter()
                    .filter(|way| finder.is_overlap(way.compared, way.differences))
                    .collect();
                let found = finder.overlaps(&forward, &reverse);
                assert_eq!(
                    found,
                    expected,
                    "{limits:?}\n{}\n{}",
                    String::from_utf8_lossy(&forward),
                    String::from_utf8_lossy(&reverse)
                );
                pairs += 1;
                with_overlaps += usize::from(!expected.is_empty());
            }
        }
        // The pairs do try the finder: many have overlaps, many none.
        assert!(
            with_overlaps > pairs / 4 && with_overlaps < pairs,
            "{with_overlaps} of {pairs}"
        );
    }

    #[test]
    fn reads_that_share_their_ends_overlap_there() {
        // Forward read: first 50 bases; reverse read: last 50 bases.
        let found = within(&FRAGMENT[..50], &FRAGMENT[20..]);
        let overlap = Overlap {
            forward_start: 20,
            reverse_start: 0,
            length: 30,
            compared: 30,
            differences: 0,
        };
        assert_eq!(found, [overlap]);
        assert!(!overlap.is_staggered(50));
        assert_eq!(overlap.agreeing(), 30);
    }

    #[test]
    fn a_differing_base_does_not_hide_the_overlap() {
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[10] = if reverse[10] == b'A' { b'C' } else { b'A' };
        let found = within(&FRAGMENT[..50], &reverse);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(
            (
                found[0].forward_start,
                found[0].length,
                found[0].differences
            ),
            (20, 30, 1)
        );
    }

    /// A short overlap keeps the limits wherever its differing bases
    /// stand, at every limit that is sure: an overlap of as many bases
    /// as the limits ask for, with as many differing bases as they
    /// allow, at every place. (With stretches that had to agree, an
    /// overlap whose differences stood near its ends or were spread
    /// out was not seen: with one differing base within three of an
    /// end of 16 bases, and with most of what a lower share allows.)
    #[test]
    fn a_short_overlap_is_found_wherever_its_differing_bases_stand() {
        let fragment = bases(0x05E7_7A11, 284);
        let other = |base: u8| if base == b'A' { b'C' } else { b'A' };
        for (min_overlap, min_identity, shared) in [
            (16usize, 0.9, 16usize),
            (16, 0.9, 19),
            (16, 0.9, 24),
            (10, 0.9, 10),
            (11, 0.9, 11),
            (16, 0.8, 16),
            (16, 0.7, 16),
            (20, 0.7, 20),
            (8, 0.9, 9),
            (6, 1.0, 6),
        ] {
            let limits = Limits {
                min_overlap,
                min_identity,
                max_differences: None,
            };
            assert!(limits.are_sure(), "{limits:?}");
            // As many differing bases as the share allows.
            let allowed = (0..=shared)
                .rev()
                .find(|differences| limits.allows(shared, *differences))
                .unwrap();
            let mut finder = Finder::new(&limits);
            let forward = &fragment[..150];
            let start = 150 - shared;
            let truly = Overlap {
                forward_start: start,
                reverse_start: 0,
                length: shared,
                compared: shared,
                differences: allowed,
            };
            // The differing bases at every place, next to each other
            // and spread out.
            for first in 0..shared {
                for step in [1usize, 2, 3, 5] {
                    let mut reverse = fragment[start..start + 134].to_vec();
                    for which in 0..allowed {
                        let at = (first + which * step) % shared;
                        reverse[at] = other(fragment[start + at]);
                    }
                    let differing = reverse[..shared]
                        .iter()
                        .zip(&fragment[start..])
                        .filter(|(a, b)| a != b)
                        .count();
                    if differing != allowed {
                        // Two of the places were the same one.
                        continue;
                    }
                    // The reads fit in this one way alone, counted by
                    // hand: the fragment repeats nothing.
                    let fitting: Vec<Overlap> = by_hand(forward, &reverse)
                        .into_iter()
                        .filter(|way| limits.keeps(way.compared, way.differences))
                        .collect();
                    assert_eq!(fitting, [truly], "{limits:?}");
                    let found = finder.overlaps(forward, &reverse).to_vec();
                    let kept: Vec<Overlap> = found
                        .iter()
                        .copied()
                        .filter(|way| limits.keeps(way.compared, way.differences))
                        .collect();
                    assert_eq!(
                        kept,
                        [truly],
                        "{limits:?}, {shared} bases, from {first} every {step}"
                    );
                    let chosen = choose(&found, |way| limits.keeps(way.compared, way.differences));
                    assert_eq!(chosen, Choice::Here(truly));
                }
            }
        }
    }

    #[test]
    fn a_fragment_shorter_than_the_reads_gives_a_staggered_overlap() {
        // The fragment is bases 10..50; each read runs 8 bases past its
        // far end into something else.
        let mut forward = FRAGMENT[10..50].to_vec();
        forward.extend_from_slice(b"TTTTTTTT");
        let mut reverse = b"CCCCCCCC".to_vec();
        reverse.extend_from_slice(&FRAGMENT[10..50]);
        let found = within(&forward, &reverse);
        let overlap = Overlap {
            forward_start: 0,
            reverse_start: 8,
            length: 40,
            compared: 40,
            differences: 0,
        };
        assert_eq!(found, [overlap]);
        assert!(overlap.is_staggered(forward.len()));
    }

    #[test]
    fn unrelated_or_too_short_reads_have_no_overlap_within_the_limits() {
        let none: [Overlap; 0] = [];
        assert_eq!(within(&FRAGMENT[..30], &FRAGMENT[40..]), none);
        // Fifteen shared bases are one short of the limit: an overlap,
        // but none within the limits.
        let found = overlaps(&FRAGMENT[..35], &FRAGMENT[20..]);
        let short = Overlap {
            forward_start: 20,
            reverse_start: 0,
            length: 15,
            compared: 15,
            differences: 0,
        };
        assert_eq!(found, [short]);
        assert_eq!(choose(&found, usual), Choice::OutsideLimits(short));
        // Reads of a few bases, or of none, are laid like any others.
        assert_eq!(overlaps(b"ACGT", &FRAGMENT[20..]), none);
        assert_eq!(overlaps(&FRAGMENT[..50], b""), none);
        assert_eq!(overlaps(b"", b""), none);
        assert_eq!(choose(&[], usual), Choice::Nowhere);
        // The same rule for both reads: a read of 16 bases overlaps the
        // other on all of them, whichever of the two it is.
        let forward = within(&FRAGMENT[..16], &FRAGMENT[..40]);
        let reverse = within(&FRAGMENT[..40], &FRAGMENT[24..40]);
        assert_eq!(
            (forward.len(), reverse.len()),
            (1, 1),
            "{forward:?} {reverse:?}"
        );
        assert_eq!((forward[0].length, reverse[0].length), (16, 16));
    }

    #[test]
    fn a_base_that_was_not_read_is_no_difference_and_no_shared_base() {
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[12] = b'N';
        let found = within(&FRAGMENT[..50], &reverse);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(
            (found[0].length, found[0].compared, found[0].differences),
            (30, 29, 0)
        );
        // Sixteen places of which one was not read are fifteen bases
        // that can be compared: one short of the limit.
        let mut forward = FRAGMENT[..36].to_vec();
        forward[30] = b'N';
        let found = overlaps(&forward, &FRAGMENT[20..]);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!((found[0].length, found[0].compared), (16, 15));
        assert!(!usual(&found[0]));
        // Reads of which nothing was read share no base.
        let none: [Overlap; 0] = [];
        assert_eq!(overlaps(&[b'N'; 60], &[b'N'; 60]), none);
        assert_eq!(overlaps(&[b'N'; 60], &FRAGMENT[..60]), none);
    }

    /// A fragment that holds the same 30 bases twice, once where only
    /// the forward read reaches and once where only the reverse read
    /// does. The reads agree on a longer stretch where the two copies
    /// lie on each other than on the 18 bases they truly share.
    #[test]
    fn a_stretch_repeated_elsewhere_in_the_fragment_does_not_hide_the_overlap() {
        let mut fragment = bases(1, 182);
        let repeated = fragment[20..50].to_vec();
        fragment[130..160].copy_from_slice(&repeated);
        let (forward, reverse) = (&fragment[..100], &fragment[82..]);

        let truly = Overlap {
            forward_start: 82,
            reverse_start: 0,
            length: 18,
            compared: 18,
            differences: 0,
        };
        // The two copies on each other: the reads share 72 bases that
        // way and differ on most of the others.
        let copies = by_hand(forward, reverse)
            .into_iter()
            .find(|way| (way.forward_start, way.reverse_start) == (0, 28))
            .unwrap();
        assert_eq!(copies.length, 72);
        assert!(copies.differences > 20, "{copies:?}");
        // The longest stretch is not where the reads overlap: the whole
        // of a way decides.
        let found = overlaps(forward, reverse);
        assert_eq!(choose(&found, usual), Choice::Here(truly), "{found:?}");
        // Found in the other order, the answer is the same.
        let turned: Vec<Overlap> = found.iter().rev().copied().collect();
        assert_eq!(choose(&turned, usual), Choice::Here(truly));
    }

    /// Both reads end inside a run of the same two bases. They fit on
    /// each other in eight ways, two bases apart, and each way gives a
    /// merged read of another length that both reads confirm.
    #[test]
    fn reads_that_end_in_the_same_repeat_have_more_than_one_overlap() {
        let mut fragment = bases(2, 70);
        fragment.extend(b"AC".repeat(20));
        fragment.extend(bases(3, 70));
        // The run is bases 70..110 of the fragment; the reads share
        // bases 80..100.
        let (forward, reverse) = (&fragment[..100], &fragment[80..]);

        let found = overlaps(forward, reverse);
        let mut without_differences: Vec<usize> = found
            .iter()
            .filter(|overlap| overlap.differences == 0 && overlap.length >= 16)
            .map(|overlap| overlap.length)
            .collect();
        without_differences.sort_unstable();
        assert_eq!(without_differences, [16, 18, 20, 22, 24, 26, 28, 30]);
        assert_eq!(choose(&found, usual), Choice::Unclear);
        // Asking for a longer overlap leaves out the shorter ways. The
        // last one that is left is taken, right or not: the reads share
        // 20 bases here.
        let longest = found
            .iter()
            .filter(|overlap| usual(overlap))
            .map(|overlap| overlap.length)
            .max()
            .unwrap();
        assert!(longest >= 30);
        let chosen = choose(&found, |overlap| {
            overlap.length >= longest && usual(overlap)
        });
        assert!(
            matches!(chosen, Choice::Here(overlap) if overlap.length == longest),
            "{chosen:?}"
        );
    }

    #[test]
    fn an_overlap_is_chosen_by_the_limits_it_keeps() {
        let overlap = |forward_start, length, differences| Overlap {
            forward_start,
            reverse_start: 0,
            length,
            compared: length,
            differences,
        };
        let (long, short, poor) = (
            overlap(50, 100, 2),
            overlap(130, 20, 0),
            overlap(60, 90, 30),
        );

        // One keeps the limits: it is the overlap, whatever else was found.
        assert_eq!(choose(&[poor, long], usual), Choice::Here(long));
        // None keeps them: the one on which the reads agree on the most
        // bases says why.
        assert_eq!(choose(&[poor], usual), Choice::OutsideLimits(poor));
        assert_eq!(
            choose(&[poor, overlap(40, 110, 20)], usual),
            Choice::OutsideLimits(overlap(40, 110, 20))
        );
        // As many agreeing bases: the one with fewer differing ones,
        // then the one that starts first, in whatever order they come.
        let (few, many) = (overlap(70, 72, 12), overlap(40, 80, 20));
        assert_eq!(choose(&[many, few], usual), Choice::OutsideLimits(few));
        assert_eq!(choose(&[few, many], usual), Choice::OutsideLimits(few));
        let (early, late) = (overlap(10, 80, 20), overlap(11, 80, 20));
        assert_eq!(choose(&[late, early], usual), Choice::OutsideLimits(early));
        // Two keep them: the reads do not say which is right, however
        // much longer one is, and however many more differences the
        // limits allow it.
        assert_eq!(choose(&[long, short], usual), Choice::Unclear);
        assert_eq!(choose(&[short, poor, long], usual), Choice::Unclear);
        let any = |overlap: &Overlap| overlap.length >= 16;
        assert_eq!(choose(&[poor, long], any), Choice::Unclear);
        // A longer shortest overlap leaves one.
        assert_eq!(
            choose(&[long, short], |overlap| overlap.length >= 40
                && usual(overlap)),
            Choice::Here(long)
        );
    }
}
