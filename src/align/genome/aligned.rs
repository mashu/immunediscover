//! The alignment of a sequence at its place in a genome.
//!
//! The search counts the fewest bases that are not known to be equal
//! between a sequence and a stretch of the genome: the differences and the
//! bases that were not read ([`Nearness::unconfirmed`]). Here the
//! alignment that has this many is written out, so that the alignment
//! shown and the numbers reported always agree.
//!
//! Mostly several alignments have the fewest. The one taken is, in this
//! order: the one with the fewest differences (a base that was not read is
//! preferred to one that differs); the one with the fewest bases that
//! stand alone (a mismatch is preferred to a base of each sequence without
//! a partner); the one with the fewest gaps; the one that ends first on
//! the genome; and the one whose gaps stand furthest to the left on the
//! genome.
//!
//! The alignment begins with a base of the sequence, as the count does:
//! a base of the genome without a partner never stands before it.
//!
//! Letters are compared by the one rule of the program
//! ([`crate::distance::same_base`]): a pair with an N is neither equal nor
//! different, and is written `M`.

use super::nearness::Nearness;
use crate::distance::same_base;

/// What an alignment costs: four numbers in one, 32 bits each, so that
/// they are added in one step and compared in the order in which they
/// count. First what is not known to be equal, then the differences, then
/// the bases without a partner, then the gaps.
type Cost = u128;
const UNCONFIRMED: Cost = 1 << 96;
const DIFFERENCE: Cost = 1 << 64;
const ALONE: Cost = 1 << 32;
const GAP: Cost = 1;
/// The cost of an alignment that does not exist.
const NEVER: Cost = Cost::MAX;

/// What a pair of bases costs: nothing where they are equal.
fn cost_of_pair(sequence: u8, genome: u8) -> Cost {
    match same_base(sequence, genome) {
        Some(true) => 0,
        Some(false) => UNCONFIRMED + DIFFERENCE,
        None => UNCONFIRMED,
    }
}

/// What a base without a partner costs behind another one, and as the
/// first of a gap.
const NEXT_ALONE: Cost = UNCONFIRMED + DIFFERENCE + ALONE;
const FIRST_ALONE: Cost = NEXT_ALONE + GAP;

/// How an alignment ends in a cell: with a base of each sequence, with a
/// base only in the sequence, or with a base only in the genome.
const PAIR: u8 = 0;
const ONLY_SEQUENCE: u8 = 1;
const ONLY_GENOME: u8 = 2;

/// A sequence aligned to a stretch of a genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Aligned {
    pub(super) nearness: Nearness,
    /// First base of the stretch that belongs to the place, and the base
    /// after the last.
    pub(super) start: usize,
    pub(super) end: usize,
    /// The alignment along the stretch: `=` equal, `X` different, `M` a
    /// pair with an N, `I` base only in the sequence, `D` base only in the
    /// genome.
    pub(super) cigar: String,
}

/// The costs of the three ways to end in the cells of one row, by
/// diagonal.
struct Row {
    pair: Vec<Cost>,
    only_sequence: Vec<Cost>,
    only_genome: Vec<Cost>,
}

impl Row {
    fn new(width: usize) -> Self {
        Row {
            pair: vec![NEVER; width],
            only_sequence: vec![NEVER; width],
            only_genome: vec![NEVER; width],
        }
    }

    fn clear(&mut self) {
        self.pair.fill(NEVER);
        self.only_sequence.fill(NEVER);
        self.only_genome.fill(NEVER);
    }
}

/// The least of three costs with the way it belongs to; of equal costs
/// the first is taken.
fn least(costs: [(Cost, u8); 3]) -> (Cost, u8) {
    let mut best = costs[0];
    for other in &costs[1..] {
        if other.0 < best.0 {
            best = *other;
        }
    }
    best
}

fn add(cost: Cost, more: Cost) -> Cost {
    if cost == NEVER {
        NEVER
    } else {
        cost + more
    }
}

/// Align the whole of `sequence` inside `stretch`, starting on one of
/// the diagonals `starts` (position in the stretch minus position in the
/// sequence), with at most `most` bases that are not known to be equal.
/// `None` if that many do not suffice.
///
/// The cells within `most` diagonals of the start diagonals are filled:
/// no alignment with so few differences leaves them.
pub(super) fn aligned(
    sequence: &[u8],
    stretch: &[u8],
    starts: (isize, isize),
    most: usize,
) -> Option<Aligned> {
    let m = sequence.len();
    let n = stretch.len() as isize;
    let first = starts.0.max(0);
    let last = starts.1.min(n);
    if m == 0 || first > last {
        return None;
    }
    let most = most.min(m + stretch.len()) as isize;
    // Diagonals `lowest ..= lowest + width - 1`.
    let lowest = first - most;
    let width = (last - first + 2 * most + 1) as usize;
    let mut before = Row::new(width);
    let mut row = Row::new(width);
    // For every cell and way to end in it, the way of the cell before:
    // two bits each.
    let mut came_from = vec![0u8; (m + 1) * width];

    // No base of the sequence yet: the alignment starts here. It begins
    // with a base of the sequence, never with a base only in the genome
    // (as the count does): such a base is left out of the place instead.
    for j in first..=last {
        row.pair[(j - lowest) as usize] = 0;
    }
    for i in 1..=m {
        std::mem::swap(&mut before, &mut row);
        row.clear();
        let base = sequence[i - 1];
        for at in 0..width {
            let j = i as isize + lowest + at as isize;
            if j < 0 || j > n {
                continue;
            }
            let mut from_bits = 0u8;
            if j > 0 {
                let (cost, from) = least([
                    (before.pair[at], PAIR),
                    (before.only_sequence[at], ONLY_SEQUENCE),
                    (before.only_genome[at], ONLY_GENOME),
                ]);
                row.pair[at] = add(cost, cost_of_pair(base, stretch[j as usize - 1]));
                from_bits |= from;
            }
            if at + 1 < width {
                let (cost, from) = least([
                    (add(before.pair[at + 1], FIRST_ALONE), PAIR),
                    (add(before.only_sequence[at + 1], NEXT_ALONE), ONLY_SEQUENCE),
                    (add(before.only_genome[at + 1], FIRST_ALONE), ONLY_GENOME),
                ]);
                row.only_sequence[at] = cost;
                from_bits |= from << 2;
            }
            if at > 0 && j > 0 {
                let (cost, from) = least([
                    (add(row.pair[at - 1], FIRST_ALONE), PAIR),
                    (add(row.only_sequence[at - 1], FIRST_ALONE), ONLY_SEQUENCE),
                    (add(row.only_genome[at - 1], NEXT_ALONE), ONLY_GENOME),
                ]);
                row.only_genome[at] = cost;
                from_bits |= from << 4;
            }
            came_from[i * width + at] = from_bits;
        }
    }

    // The end: the least cost, and of equal ones the first on the genome.
    let mut end: Option<(Cost, usize, u8)> = None;
    for at in 0..width {
        for (cost, way) in [
            (row.pair[at], PAIR),
            (row.only_sequence[at], ONLY_SEQUENCE),
            (row.only_genome[at], ONLY_GENOME),
        ] {
            if cost != NEVER && end.is_none_or(|(least, _, _)| cost < least) {
                end = Some((cost, at, way));
            }
        }
    }
    let (cost, mut at, mut way) = end?;
    let unconfirmed = (cost / UNCONFIRMED) as usize;
    if unconfirmed as isize > most {
        return None;
    }

    // Back from the end to the start.
    let mut i = m;
    let end = (m as isize + lowest + at as isize) as usize;
    let mut letters: Vec<u8> = Vec::with_capacity(m + unconfirmed);
    loop {
        if i == 0 && way == PAIR {
            break;
        }
        let bits = came_from[i * width + at];
        let j = (i as isize + lowest + at as isize) as usize;
        match way {
            PAIR => {
                letters.push(match same_base(sequence[i - 1], stretch[j - 1]) {
                    Some(true) => b'=',
                    Some(false) => b'X',
                    None => b'M',
                });
                way = bits & 0b11;
                i -= 1;
            }
            ONLY_SEQUENCE => {
                letters.push(b'I');
                way = (bits >> 2) & 0b11;
                i -= 1;
                at += 1;
            }
            _ => {
                letters.push(b'D');
                way = (bits >> 4) & 0b11;
                at -= 1;
            }
        }
    }
    let start = (lowest + at as isize) as usize;
    letters.reverse();
    let unread = letters.iter().filter(|&&letter| letter == b'M').count();
    Some(Aligned {
        nearness: Nearness {
            length: m,
            differences: unconfirmed - unread,
            unread,
        },
        start,
        end,
        cigar: cigar_of(&letters),
    })
}

/// Runs of equal letters as numbers with the letter: `==X=` is `2=1X1=`.
fn cigar_of(letters: &[u8]) -> String {
    let mut text = String::new();
    let mut letters = letters.iter().copied().peekable();
    while let Some(letter) = letters.next() {
        let mut run = 1usize;
        while letters.next_if_eq(&letter).is_some() {
            run += 1;
        }
        text.push_str(&run.to_string());
        text.push(letter as char);
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::edits::{differences, Reach};

    struct Dice(u64);

    impl Dice {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, limit: usize) -> usize {
            (self.next() % limit as u64) as usize
        }

        fn sequence(&mut self, length: usize) -> Vec<u8> {
            (0..length).map(|_| b"ACGT"[self.below(4)]).collect()
        }
    }

    /// The numbers of `=`, `X`, `I` and `D` of a CIGAR.
    fn counts(cigar: &str) -> [usize; 4] {
        let mut found = [0; 4];
        let mut run = 0;
        for c in cigar.chars() {
            match c.to_digit(10) {
                Some(digit) => run = run * 10 + digit as usize,
                None => {
                    found["=XID".find(c).unwrap()] += run;
                    run = 0;
                }
            }
        }
        found
    }

    /// Whether `cigar` turns `sequence` into `stretch[start..end]`.
    fn holds(found: &Aligned, sequence: &[u8], stretch: &[u8]) -> bool {
        let (mut i, mut j) = (0, found.start);
        let mut run = 0;
        for c in found.cigar.chars() {
            if let Some(digit) = c.to_digit(10) {
                run = run * 10 + digit as usize;
                continue;
            }
            for _ in 0..run {
                match c {
                    '=' | 'X' => {
                        if (sequence[i] == stretch[j]) != (c == '=') {
                            return false;
                        }
                        i += 1;
                        j += 1;
                    }
                    'I' => i += 1,
                    _ => j += 1,
                }
            }
            run = 0;
        }
        i == sequence.len() && j == found.end
    }

    #[test]
    fn an_unchanged_sequence_is_all_equal() {
        let found = aligned(b"GATTACA", b"CCGATTACACC", (0, 4), 2).unwrap();
        assert_eq!(found.nearness.differences, 0);
        assert_eq!((found.start, found.end), (2, 9));
        assert_eq!(found.cigar, "7=");
    }

    #[test]
    fn a_mismatch_is_preferred_to_bases_without_a_partner() {
        // The last base differs: it is a mismatch, not a base left over.
        let found = aligned(b"GATTACA", b"CCGATTACGCC", (2, 2), 3).unwrap();
        assert_eq!(
            (found.nearness.differences, found.cigar.as_str()),
            (1, "6=1X")
        );
        assert_eq!((found.start, found.end), (2, 9));
        // And so for the first base.
        let found = aligned(b"GATTACA", b"CCTATTACACC", (0, 4), 3).unwrap();
        assert_eq!(
            (found.nearness.differences, found.cigar.as_str()),
            (1, "1X6=")
        );
        assert_eq!((found.start, found.end), (2, 9));
    }

    #[test]
    fn gaps_stand_together_and_to_the_left() {
        // Two of the four C are missing in the genome: the first two.
        let found = aligned(b"AAAACCCCGGGG", b"TTAAAACCGGGGTT", (0, 4), 4).unwrap();
        assert_eq!(
            (found.nearness.differences, found.cigar.as_str()),
            (2, "4=2I6=")
        );
        assert_eq!((found.start, found.end), (2, 12));
        // Two C more in the genome: the first two of its four.
        let genome = b"AATGCATGACGTCCCCGGATGTAGATAA";
        let found = aligned(b"TGCATGACGTCCGGATGTAGAT", genome, (0, 4), 4).unwrap();
        assert_eq!(
            (found.nearness.differences, found.cigar.as_str()),
            (2, "10=2D12=")
        );
        assert_eq!((found.start, found.end), (2, 26));
        // Where the sequence ends, bases of the genome are not taken in
        // to avoid a mismatch.
        let found = aligned(b"AAAACCGGGG", b"TTAAAACCCCGGGGTT", (0, 4), 4).unwrap();
        assert_eq!(
            (found.nearness.differences, found.cigar.as_str()),
            (2, "6=2X2=")
        );
        assert_eq!((found.start, found.end), (2, 12));
    }

    #[test]
    fn of_equal_places_the_first_on_the_genome_is_taken() {
        let found = aligned(b"CACACA", b"TTCACACACACACATT", (0, 10), 0).unwrap();
        assert_eq!(
            (found.start, found.end, found.nearness.differences),
            (2, 8, 0)
        );
    }

    #[test]
    fn more_differences_than_allowed_give_nothing() {
        assert!(aligned(b"GATTACA", b"CCGACCACACC", (0, 4), 1).is_none());
        assert!(aligned(b"GATTACA", b"CCGACCACACC", (0, 4), 2).is_some());
        assert!(aligned(b"", b"ACGT", (0, 1), 1).is_none());
        // No start diagonal inside the stretch.
        assert!(aligned(b"ACGT", b"ACGT", (9, 12), 1).is_none());
    }

    #[test]
    fn the_alignment_has_the_fewest_differences_there_are() {
        let mut dice = Dice(0x5EED_1234_ABCD_0001);
        let mut reach = Reach::default();
        for round in 0..300 {
            let length = 20 + dice.below(80);
            let sequence = dice.sequence(length);
            let mut core = sequence.clone();
            for _ in 0..dice.below(9) {
                let at = dice.below(core.len());
                match dice.below(3) {
                    0 => core[at] = b"ACGT"[dice.below(4)],
                    1 => core.insert(at, b"ACGT"[dice.below(4)]),
                    _ => {
                        core.remove(at);
                    }
                }
            }
            let before = dice.below(30);
            let mut stretch = dice.sequence(before);
            stretch.extend(core);
            let after = dice.below(30);
            stretch.extend(dice.sequence(after));
            let centre = before as isize;
            let starts = (
                centre - dice.below(8) as isize,
                centre + dice.below(8) as isize,
            );
            let limit = 30;
            let counted = differences(&sequence, &stretch, starts.0, starts.1, limit, &mut reach)
                .map(|count| count.differences);
            let found = aligned(&sequence, &stretch, starts, limit);
            assert_eq!(
                found.as_ref().map(|found| found.nearness.differences),
                counted,
                "round {round}"
            );
            let Some(found) = found else { continue };
            let [equal, different, only_sequence, only_genome] = counts(&found.cigar);
            assert_eq!(
                different + only_sequence + only_genome,
                found.nearness.differences
            );
            assert_eq!(equal + different + only_sequence, sequence.len());
            assert_eq!(equal + different + only_genome, found.end - found.start);
            assert!(holds(&found, &sequence, &stretch), "round {round}");
            // The same with exactly as many differences allowed.
            let again = aligned(&sequence, &stretch, starts, found.nearness.differences).unwrap();
            assert_eq!(again, found, "round {round}");
            if found.nearness.differences > 0 {
                assert!(
                    aligned(&sequence, &stretch, starts, found.nearness.differences - 1).is_none()
                );
            }
        }
    }

    /// The least of (not known to be equal, differences) over every way to
    /// lay the whole of `sequence` in `stretch` from a start in `starts`
    /// on, by the plain table over every cell.
    fn plain(sequence: &[u8], stretch: &[u8], starts: (isize, isize)) -> Option<(usize, usize)> {
        let more = |cost: Option<(usize, usize)>, unconfirmed: usize, differences: usize| {
            cost.map(|(a, b)| (a + unconfirmed, b + differences))
        };
        let least = |ways: [Option<(usize, usize)>; 3]| ways.into_iter().flatten().min();
        let begins = |at: usize| (starts.0..=starts.1).contains(&(at as isize));
        let mut row: Vec<Option<(usize, usize)>> = (0..=stretch.len())
            .map(|at| begins(at).then_some((0, 0)))
            .collect();
        for &base in sequence {
            let before = std::mem::take(&mut row);
            row.push(more(before[0], 1, 1));
            for (at, &facing) in stretch.iter().enumerate() {
                let pair = match same_base(base, facing) {
                    Some(true) => before[at],
                    Some(false) => more(before[at], 1, 1),
                    None => more(before[at], 1, 0),
                };
                row.push(least([
                    pair,
                    more(before[at + 1], 1, 1),
                    more(row[at], 1, 1),
                ]));
            }
        }
        row.into_iter().flatten().min()
    }

    #[test]
    fn a_base_that_was_not_read_is_not_known_to_be_equal_and_is_no_difference() {
        // A pair with an N is preferred to one that differs.
        let found = aligned(b"GATTACA", b"CCGATNACACC", (0, 4), 2).unwrap();
        let nearness = Nearness {
            length: 7,
            differences: 0,
            unread: 1,
        };
        assert_eq!((found.nearness, found.cigar.as_str()), (nearness, "3=1M3="));
        assert!(aligned(b"GATTACA", b"CCGATNACACC", (0, 4), 0).is_none());
        // The sequence is not laid on a stretch of N to leave out a
        // difference.
        let found = aligned(b"GATTACAGGT", b"CCGATTACTGGTNNNNNNNNNN", (0, 12), 9).unwrap();
        assert_eq!(found.cigar, "6=1X3=");

        let mut dice = Dice(0x5EED_4E4E_ABCD_0002);
        for round in 0..200 {
            let length = 20 + dice.below(60);
            let sequence = dice.sequence(length);
            let mut stretch = dice.sequence(10);
            stretch.extend(&sequence);
            stretch.extend(dice.sequence(10));
            for _ in 0..dice.below(4) {
                let at = dice.below(stretch.len());
                stretch[at] = b"ACGTN"[dice.below(5)];
                let at = dice.below(stretch.len());
                match dice.below(3) {
                    0 => stretch.insert(at, b"ACGTN"[dice.below(5)]),
                    1 => drop(stretch.remove(at)),
                    _ => {
                        let to = (at + dice.below(9)).min(stretch.len());
                        stretch[at..to].fill(b'N');
                    }
                }
            }
            let found = aligned(&sequence, &stretch, (4, 16), 40).unwrap();
            let nearness = found.nearness;
            assert_eq!(
                Some((nearness.unconfirmed(), nearness.differences)),
                plain(&sequence, &stretch, (4, 16)),
                "round {round}: {}",
                found.cigar
            );
        }
    }

    #[test]
    fn letters_are_written_in_runs() {
        assert_eq!(cigar_of(b"==X="), "2=1X1=");
        assert_eq!(cigar_of(b"IIDD=="), "2I2D2=");
        assert_eq!(cigar_of(b""), "");
    }
}
