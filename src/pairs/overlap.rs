//! Where the two reads of a pair overlap.
//!
//! The reads are compared without gaps: an insertion or deletion in one
//! read would be a sequencing error of a kind that is rare on the
//! instruments that produce read pairs, and allowing gaps would let
//! unrelated reads be joined.
//!
//! Every way of laying the two reads on each other is looked at
//! ([`Finder::overlaps`]). A way is an overlap when the reads agree on a
//! stretch of it: short words shared by both reads give the places to
//! look, and each is grown to both sides while it keeps matching. The
//! overlap is then everything the two reads share in that position,
//! whatever its quality.
//!
//! A short overlap can agree as a whole and hold no stretch that is long
//! enough: with one differing base three from the end of an overlap of
//! 16 bases the longest stretch has 13. So a way without such a stretch
//! is looked at once as a whole, and is an overlap when the reads agree
//! on the whole of it as they must on a stretch
//! ([`Overlap::agrees_as_a_whole`]). Every way that keeps the limits as
//! they are without options (16 bases, nine in ten agreeing) is found by
//! one of the two: such a way holds five bases in a row that agree.
//!
//! A stretch that agrees does not say that the whole overlap does, and a
//! fragment that repeats a part of itself gives more than one overlap.
//! Which of the overlaps found is the overlap of the pair is decided
//! over the whole of each, by the limits an overlap must keep
//! ([`choose`]): one that keeps them is taken, and more than one that
//! keep them leave the pair without an answer.

/// Length of the words that give candidate positions.
const WORD: usize = 5;
/// Number of different words (4 bases, [`WORD`] positions).
const WORDS: usize = 1 << (2 * WORD);
/// Marks the end of the positions of a word.
const NO_MORE: u32 = u32::MAX;
/// A stretch is not grown further once its score has fallen this far
/// below the best score reached.
const MAX_DROP: i32 = 8;
/// Score of a matching and of a differing pair of bases.
const MATCH: i8 = 1;
const MISMATCH: i8 = -2;
/// Share of matching bases a shortest allowed stretch must have.
const MIN_STRETCH_IDENTITY: f64 = 0.75;

/// The lowest score of a stretch that counts when the shortest has
/// `min_stretch` bases.
fn least_score(min_stretch: usize) -> f32 {
    (MIN_STRETCH_IDENTITY * min_stretch as f64) as f32
}

/// The number of a base that is not A, C, G or T: one that was not read.
const UNREAD: u8 = 4;

/// The bases as numbers: A, C, G and T (or U) are 0 to 3, anything else
/// is [`UNREAD`]. The search works on these, which spares it a decision
/// at every base.
const NUMBERS: [u8; 256] = {
    let mut numbers = [UNREAD; 256];
    numbers[b'A' as usize] = 0;
    numbers[b'C' as usize] = 1;
    numbers[b'G' as usize] = 2;
    numbers[b'T' as usize] = 3;
    numbers[b'U' as usize] = 3;
    numbers
};

/// Score of two bases lying on each other, by their numbers
/// (`first << 3 | second`). A base that was not read neither adds nor
/// takes away.
const SCORES: [i8; 64] = {
    let mut scores = [0i8; 64];
    let mut first = 0;
    while first < 4 {
        let mut second = 0;
        while second < 4 {
            scores[first << 3 | second] = if first == second { MATCH } else { MISMATCH };
            second += 1;
        }
        first += 1;
    }
    scores
};

#[inline]
fn pair_score(first: u8, second: u8) -> i32 {
    i32::from(SCORES[usize::from(first) << 3 | usize::from(second)])
}

/// The bases of a read as numbers.
fn numbered(sequence: &[u8], numbers: &mut Vec<u8>) {
    numbers.clear();
    numbers.extend(sequence.iter().map(|base| NUMBERS[usize::from(*base)]));
}

/// A stretch without gaps where the reads match well.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Stretch {
    /// First base of the stretch in the forward read.
    pub forward_start: usize,
    /// First base of the stretch in the turned-around reverse read.
    pub reverse_start: usize,
    pub length: usize,
    pub score: i32,
}

/// Everything two reads share when they lie on each other in one
/// position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Overlap {
    /// Bases of the forward read before the overlap.
    pub forward_start: usize,
    /// Bases of the turned-around reverse read before the overlap. Not 0
    /// only when the reverse read runs past the start of the forward read.
    pub reverse_start: usize,
    pub length: usize,
    /// Bases of the overlap that are not the same in both reads. A base
    /// that was not read (N) differs from every base but another N.
    pub differences: usize,
}

impl Overlap {
    /// The whole overlap of `forward` and the turned-around `reverse`
    /// when they lie on each other as `stretch` says.
    pub fn through(stretch: &Stretch, forward: &[u8], reverse: &[u8]) -> Self {
        let shared_before = stretch.forward_start.min(stretch.reverse_start);
        let forward_start = stretch.forward_start - shared_before;
        let reverse_start = stretch.reverse_start - shared_before;
        let length = (forward.len() - forward_start).min(reverse.len() - reverse_start);
        let differences = forward[forward_start..forward_start + length]
            .iter()
            .zip(&reverse[reverse_start..reverse_start + length])
            .filter(|(a, b)| a != b)
            .count();
        Overlap {
            forward_start,
            reverse_start,
            length,
            differences,
        }
    }

    /// Whether a read runs past the start of the other: the fragment is
    /// shorter than a read, and the ends that stick out are not part of
    /// it.
    pub fn is_staggered(&self, forward_length: usize) -> bool {
        self.reverse_start > 0 || self.forward_start + self.length < forward_length
    }

    /// The agreeing bases less twice the differing ones: the score of
    /// the whole overlap taken as one stretch.
    pub fn agreement(&self) -> i64 {
        self.length as i64 - 3 * self.differences as i64
    }

    /// Whether the reads agree on the whole overlap as they must on a
    /// stretch: the overlap is then one in its own right, and not a
    /// stretch that agrees inside reads that otherwise differ.
    pub fn agrees_as_a_whole(&self, min_stretch: usize) -> bool {
        self.agreement() as f32 >= least_score(min_stretch)
    }

    /// Whether the reads agree on at least `percent` per cent of the
    /// overlap. In whole numbers, so that 90 % of 150 bases is 135 and
    /// not a little more.
    pub fn agrees_on(&self, percent: usize) -> bool {
        100 * (self.length - self.differences) >= percent * self.length
    }
}

/// Which of the overlaps of two reads is the overlap of the pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Choice {
    /// The reads agree on no stretch, however they are laid.
    Nowhere,
    /// The one overlap that keeps the limits.
    Here(Overlap),
    /// More than one overlap keeps the limits. The fragment then repeats
    /// a part of itself, and how often cannot be read from two reads
    /// that both end inside the repeats: every one of these overlaps
    /// gives a merged read that both reads confirm, of another length.
    Unclear,
    /// No overlap keeps the limits; this is the one on which the reads
    /// agree best.
    OutsideLimits(Overlap),
}

/// Choose among the overlaps that [`Finder::overlaps`] found, searched
/// with stretches of at least `min_stretch` bases; `keeps` says whether
/// an overlap is within the limits that are set.
///
/// An overlap that keeps the limits is taken when it is the only one. A
/// second one stands against it when the reads agree on the whole of it
/// ([`Overlap::agrees_as_a_whole`]), which every overlap does that keeps
/// the limits as they are without options; with limits so wide that an
/// overlap keeps them whose reads agree on one stretch and differ
/// elsewhere, such an overlap does not stand against one that agrees
/// better. The order in which the overlaps were found plays no part.
pub fn choose(found: &[Overlap], min_stretch: usize, keeps: impl Fn(&Overlap) -> bool) -> Choice {
    // More agreement first, then the longer overlap, then the one that
    // starts first: an order that the reads alone decide.
    let rank = |overlap: &Overlap| {
        (
            overlap.agreement(),
            overlap.length,
            std::cmp::Reverse((overlap.forward_start, overlap.reverse_start)),
        )
    };
    let mut best: Option<Overlap> = None;
    let mut kept: [Option<Overlap>; 2] = [None, None];
    for overlap in found {
        if best.is_none_or(|other| rank(overlap) > rank(&other)) {
            best = Some(*overlap);
        }
        if !keeps(overlap) {
            continue;
        }
        if kept[0].is_none_or(|other| rank(overlap) > rank(&other)) {
            kept = [Some(*overlap), kept[0]];
        } else if kept[1].is_none_or(|other| rank(overlap) > rank(&other)) {
            kept[1] = Some(*overlap);
        }
    }
    match (kept, best) {
        ([Some(first), None], _) => Choice::Here(first),
        ([Some(first), Some(second)], _) => {
            if second.agrees_as_a_whole(min_stretch) || second.agreement() == first.agreement() {
                Choice::Unclear
            } else {
                Choice::Here(first)
            }
        }
        ([None, _], Some(best)) => Choice::OutsideLimits(best),
        ([None, _], None) => Choice::Nowhere,
    }
}

/// Finds the overlaps of two reads. Keeps its working memory between
/// reads; one per thread.
#[derive(Debug, Clone)]
pub struct Finder {
    /// The first position of each word in the forward read, and for
    /// every position the next one of the same word.
    first: Vec<u32>,
    next: Vec<u32>,
    /// The word starting at each position of the forward read.
    forward_words: Vec<u16>,
    /// The two reads as numbers ([`NUMBERS`]).
    forward: Vec<u8>,
    reverse: Vec<u8>,
    /// The ways of laying the reads on each other that are known to hold
    /// a stretch.
    holds: Vec<bool>,
    /// The ways that were looked at as a whole.
    judged: Vec<bool>,
    found: Vec<Overlap>,
}

impl Default for Finder {
    fn default() -> Self {
        Finder {
            first: vec![NO_MORE; WORDS],
            next: Vec::new(),
            forward_words: Vec::new(),
            forward: Vec::new(),
            reverse: Vec::new(),
            holds: Vec::new(),
            judged: Vec::new(),
            found: Vec::new(),
        }
    }
}

/// The word starting at every position of a read, given as numbers. In
/// a word a base that was not read counts as A, so that the positions
/// stay in step.
fn words(numbers: &[u8]) -> impl Iterator<Item = usize> + '_ {
    let mut word = 0usize;
    numbers.iter().enumerate().filter_map(move |(i, number)| {
        word = (word << 2 | usize::from(number & 3)) & (WORDS - 1);
        (i + 1 >= WORD).then_some(word)
    })
}

impl Finder {
    pub fn new() -> Self {
        Self::default()
    }

    /// Every way of laying the forward read and the turned-around
    /// reverse read on each other in which they agree on a stretch of at
    /// least `min_stretch` bases, or on the whole of an overlap of at
    /// least that many bases as they must on a stretch; given as the
    /// whole overlap of that way. Each way is given once, in an order
    /// that follows from the reads alone.
    ///
    /// Every word the reads share is followed, on every way it lies on,
    /// until that way is known to hold a stretch: a repeat in a read
    /// hides no overlap.
    pub fn overlaps(&mut self, forward: &[u8], reverse: &[u8], min_stretch: usize) -> &[Overlap] {
        self.found.clear();
        if reverse.len() < 2 * WORD || forward.len() < WORD {
            return &self.found;
        }
        let min_score = least_score(min_stretch);

        numbered(forward, &mut self.forward);
        numbered(reverse, &mut self.reverse);
        self.forward_words.clear();
        self.forward_words
            .extend(words(&self.forward).map(|word| word as u16));
        self.first.fill(NO_MORE);
        self.next.clear();
        self.next.resize(self.forward_words.len(), NO_MORE);
        for (position, word) in self.forward_words.iter().enumerate().rev() {
            let word = usize::from(*word);
            self.next[position] = self.first[word];
            self.first[word] = position as u32;
        }

        // A way is known by how far the start of the forward read lies
        // before that of the reverse read; counted so that it is never
        // below 0.
        self.holds.clear();
        self.holds.resize(forward.len() + reverse.len(), false);
        self.judged.clear();
        self.judged.resize(forward.len() + reverse.len(), false);
        for (reverse_at, word) in words(&self.reverse).enumerate() {
            let mut position = self.first[word];
            while position != NO_MORE {
                let forward_at = position as usize;
                position = self.next[forward_at];
                let way = forward_at + reverse.len() - reverse_at;
                if self.holds[way] {
                    continue;
                }
                let stretch = grow(&self.forward, &self.reverse, forward_at, reverse_at);
                if stretch.length >= min_stretch && stretch.score as f32 >= min_score {
                    self.holds[way] = true;
                    self.found
                        .push(Overlap::through(&stretch, forward, reverse));
                } else if !self.judged[way] {
                    // No stretch here is long enough. The reads may
                    // agree on the whole of this way all the same: a
                    // differing base near the end of a short overlap
                    // ends the stretch before its sixteenth base.
                    self.judged[way] = true;
                    let overlap = Overlap::through(&stretch, forward, reverse);
                    if overlap.length >= min_stretch && overlap.agrees_as_a_whole(min_stretch) {
                        self.holds[way] = true;
                        self.found.push(overlap);
                    }
                }
            }
        }
        &self.found
    }
}

/// Grow the word at `forward_at` / `reverse_at` to the right and then to
/// the left while the score keeps close to the best reached; the stretch
/// ends where the score was best. The reads are given as numbers.
fn grow(forward: &[u8], reverse: &[u8], forward_at: usize, reverse_at: usize) -> Stretch {
    let score_of = |(first, second): (&u8, &u8)| pair_score(*first, *second);
    let mut score: i32 = forward[forward_at..forward_at + WORD]
        .iter()
        .zip(&reverse[reverse_at..reverse_at + WORD])
        .map(score_of)
        .sum();
    let mut best = score;

    // Bases of the stretch behind the word, and before it.
    let mut behind = 0usize;
    let after = forward[forward_at + WORD..]
        .iter()
        .zip(&reverse[reverse_at + WORD..]);
    for (offset, pair) in after.enumerate() {
        score += score_of(pair);
        if score > best {
            best = score;
            behind = offset + 1;
        } else if best - score > MAX_DROP {
            break;
        }
    }

    score = best;
    let mut before = 0usize;
    let earlier = forward[..forward_at]
        .iter()
        .rev()
        .zip(reverse[..reverse_at].iter().rev());
    for (offset, pair) in earlier.enumerate() {
        score += score_of(pair);
        if score > best {
            best = score;
            before = offset + 1;
        } else if best - score > MAX_DROP {
            break;
        }
    }

    Stretch {
        forward_start: forward_at - before,
        reverse_start: reverse_at - before,
        length: before + WORD + behind,
        score: best,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FRAGMENT: &[u8] =
        b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCAT";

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

    fn overlaps(forward: &[u8], reverse: &[u8]) -> Vec<Overlap> {
        Finder::new().overlaps(forward, reverse, 16).to_vec()
    }

    /// The one overlap of two reads; none or several fail the test.
    fn find(forward: &[u8], reverse: &[u8]) -> Option<Overlap> {
        let found = overlaps(forward, reverse);
        assert!(found.len() <= 1, "{found:?}");
        found.first().copied()
    }

    /// The limits as they are without options: 16 bases, nine in ten
    /// agreeing.
    fn usual(overlap: &Overlap) -> bool {
        overlap.length >= 16 && overlap.agrees_on(90)
    }

    #[test]
    fn reads_that_share_their_ends_overlap_there() {
        // Forward read: first 50 bases; reverse read: last 50 bases.
        let overlap = find(&FRAGMENT[..50], &FRAGMENT[20..]).unwrap();
        assert_eq!(
            overlap,
            Overlap {
                forward_start: 20,
                reverse_start: 0,
                length: 30,
                differences: 0
            }
        );
        assert!(!overlap.is_staggered(50));
    }

    #[test]
    fn a_differing_base_does_not_hide_the_overlap() {
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[10] = if reverse[10] == b'A' { b'C' } else { b'A' };
        let overlap = find(&FRAGMENT[..50], &reverse).unwrap();
        assert_eq!(
            (overlap.forward_start, overlap.length, overlap.differences),
            (20, 30, 1)
        );
    }

    /// A short overlap with one differing base keeps the limits (16
    /// bases, nine in ten agreeing) wherever that base stands. (With the
    /// base within three of an end of 16 bases, two of 17 or one of 18,
    /// the longest stretch was shorter than 16 and the overlap was not
    /// seen: the pair was lost as "no overlap found", or merged in
    /// another way that a repeat offered, at a wrong length.)
    #[test]
    fn a_short_overlap_is_found_wherever_its_differing_base_stands() {
        let fragment = bases(0x05E7_7A11, 284);
        for shared in [16usize, 17, 18, 19, 20, 24] {
            let forward = &fragment[..150];
            let start = 150 - shared;
            for at in 0..shared {
                let mut reverse = fragment[start..start + 134].to_vec();
                reverse[at] = if reverse[at] == b'A' { b'C' } else { b'A' };
                let found = overlaps(forward, &reverse);
                let here: Vec<&Overlap> = found
                    .iter()
                    .filter(|overlap| overlap.forward_start == start)
                    .collect();
                assert_eq!(
                    here.len(),
                    1,
                    "{shared} bases, differing at {at}: {found:?}"
                );
                assert_eq!(
                    (here[0].length, here[0].differences),
                    (shared, 1),
                    "{shared} bases, differing at {at}"
                );
                assert!(usual(here[0]));
                assert_eq!(choose(&found, 16, usual), Choice::Here(*here[0]));
            }
        }
        // Two differing bases in 16 are no overlap, and neither are
        // fifteen bases that agree.
        let mut reverse = fragment[134..268].to_vec();
        for at in [2, 13] {
            reverse[at] = if reverse[at] == b'A' { b'C' } else { b'A' };
        }
        assert_eq!(find(&fragment[..150], &reverse), None);
        assert_eq!(find(&fragment[..150], &fragment[135..269]), None);
    }

    #[test]
    fn a_fragment_shorter_than_the_reads_gives_a_staggered_overlap() {
        // The fragment is bases 10..50; each read runs 8 bases past its
        // far end into something else.
        let mut forward = FRAGMENT[10..50].to_vec();
        forward.extend_from_slice(b"TTTTTTTT");
        let mut reverse = b"CCCCCCCC".to_vec();
        reverse.extend_from_slice(&FRAGMENT[10..50]);
        let overlap = find(&forward, &reverse).unwrap();
        assert_eq!(
            overlap,
            Overlap {
                forward_start: 0,
                reverse_start: 8,
                length: 40,
                differences: 0
            }
        );
        assert!(overlap.is_staggered(forward.len()));
    }

    #[test]
    fn unrelated_or_too_short_reads_have_no_overlap() {
        assert_eq!(find(&FRAGMENT[..30], &FRAGMENT[40..]), None);
        // Fifteen shared bases are one short of the smallest stretch.
        assert_eq!(find(&FRAGMENT[..35], &FRAGMENT[20..]), None);
        assert_eq!(find(b"ACGT", &FRAGMENT[20..]), None);
        assert_eq!(find(&FRAGMENT[..50], b"ACGTACGTA"), None);
        assert_eq!(choose(&[], 16, usual), Choice::Nowhere);
    }

    #[test]
    fn the_overlap_is_everything_shared_not_only_the_matching_stretch() {
        // The last bases of the forward read are wrong; the stretch ends
        // before them, the overlap does not.
        let mut forward = FRAGMENT[..50].to_vec();
        for base in &mut forward[44..] {
            *base = if *base == b'G' { b'T' } else { b'G' };
        }
        let (mut first, mut second) = (Vec::new(), Vec::new());
        numbered(&forward, &mut first);
        numbered(&FRAGMENT[20..], &mut second);
        let stretch = grow(&first, &second, 25, 5);
        assert!(stretch.forward_start + stretch.length <= 44);
        let overlap = find(&forward, &FRAGMENT[20..]).unwrap();
        assert_eq!(
            (overlap.forward_start, overlap.length, overlap.differences),
            (20, 30, 6)
        );
    }

    #[test]
    fn an_unread_base_counts_neither_for_nor_against() {
        let score = |first: u8, second: u8| {
            pair_score(NUMBERS[usize::from(first)], NUMBERS[usize::from(second)])
        };
        assert_eq!(score(b'N', b'A'), 0);
        assert_eq!(score(b'N', b'N'), 0);
        assert_eq!(score(b'A', b'A'), 1);
        assert_eq!(score(b'A', b'C'), -2);
        assert_eq!(score(b'T', b'U'), 1);
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[12] = b'N';
        // The stretch runs on through it; in the overlap it is a base
        // on which the reads differ.
        assert_eq!(find(&FRAGMENT[..50], &reverse).unwrap().differences, 1);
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

        let found = overlaps(forward, reverse);
        let truly = Overlap {
            forward_start: 82,
            reverse_start: 0,
            length: 18,
            differences: 0,
        };
        assert!(found.contains(&truly), "{found:?}");
        // The two copies on each other: the reads share 72 bases that
        // way and differ on most of the others.
        let copies = found
            .iter()
            .find(|overlap| (overlap.forward_start, overlap.reverse_start) == (0, 28))
            .expect("the copies give an overlap too");
        assert_eq!(copies.length, 72);
        assert!(copies.differences > 20, "{copies:?}");
        assert_eq!(found.len(), 2, "{found:?}");
        // The longest stretch is not where the reads overlap: the whole
        // of an overlap decides.
        assert_eq!(choose(&found, 16, usual), Choice::Here(truly));
        // No limit on the differences: both overlaps keep the limits,
        // but the reads agree on the whole of one alone.
        assert!(truly.agrees_as_a_whole(16) && !copies.agrees_as_a_whole(16));
        assert_eq!(
            choose(&found, 16, |overlap| overlap.length >= 16),
            Choice::Here(truly)
        );
        // Found in the other order, the answer is the same.
        let turned: Vec<Overlap> = found.iter().rev().copied().collect();
        assert_eq!(choose(&turned, 16, usual), Choice::Here(truly));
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
            .filter(|overlap| overlap.differences == 0)
            .map(|overlap| overlap.length)
            .collect();
        without_differences.sort_unstable();
        assert_eq!(without_differences, [16, 18, 20, 22, 24, 26, 28, 30]);
        assert_eq!(choose(&found, 16, usual), Choice::Unclear);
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
        let chosen = choose(&found, 16, |overlap| {
            overlap.length >= longest && overlap.agrees_on(90)
        });
        assert!(
            matches!(chosen, Choice::Here(overlap) if overlap.length == longest),
            "{chosen:?}"
        );
    }

    /// Every word of the overlap occurs nine times in the forward read
    /// before it; the search follows them all.
    #[test]
    fn words_that_occur_often_hide_no_overlap() {
        let shared = bases(4, 30);
        let mut forward = Vec::new();
        for round in 0..9u64 {
            for (at, word) in shared.windows(WORD).enumerate() {
                forward.extend_from_slice(word);
                forward.extend(bases(100 * round + at as u64, 3));
            }
        }
        forward.extend_from_slice(&shared);
        let mut reverse = shared.clone();
        reverse.extend(bases(5, 70));

        let found = overlaps(&forward, &reverse);
        let truly = Overlap {
            forward_start: forward.len() - 30,
            reverse_start: 0,
            length: 30,
            differences: 0,
        };
        assert_eq!(choose(&found, 16, usual), Choice::Here(truly), "{found:?}");
    }

    #[test]
    fn an_overlap_is_chosen_by_the_limits_it_keeps() {
        let overlap = |forward_start, length, differences| Overlap {
            forward_start,
            reverse_start: 0,
            length,
            differences,
        };
        let (long, short, poor) = (
            overlap(50, 100, 2),
            overlap(130, 20, 0),
            overlap(60, 90, 30),
        );

        // One keeps the limits: it is the overlap, whatever else was found.
        assert_eq!(choose(&[poor, long], 16, usual), Choice::Here(long));
        // None keeps them: the one on which the reads agree best says why.
        assert_eq!(choose(&[poor], 16, usual), Choice::OutsideLimits(poor));
        assert_eq!(
            choose(&[poor, overlap(40, 110, 20)], 16, usual),
            Choice::OutsideLimits(overlap(40, 110, 20))
        );
        // Two keep them: the reads do not say which is right, however
        // much longer one is.
        assert_eq!(choose(&[long, short], 16, usual), Choice::Unclear);
        assert_eq!(choose(&[short, poor, long], 16, usual), Choice::Unclear);
        // A longer shortest overlap leaves one.
        assert_eq!(
            choose(&[long, short], 16, |overlap| overlap.length >= 40
                && overlap.agrees_on(90)),
            Choice::Here(long)
        );
        // Without a limit on the differences every overlap keeps the
        // limits; one on whose whole the reads do not agree does not
        // stand against one on which they do.
        let any = |overlap: &Overlap| overlap.length >= 16;
        assert!(!poor.agrees_as_a_whole(16) && long.agrees_as_a_whole(16));
        assert_eq!(choose(&[poor, long], 16, any), Choice::Here(long));
        assert_eq!(choose(&[long, short, poor], 16, any), Choice::Unclear);
        // Two such overlaps: the better one, and none when they are
        // equally poor.
        let poorer = overlap(70, 80, 30);
        assert_eq!(choose(&[poorer, poor], 16, any), Choice::Here(poor));
        assert_eq!(
            choose(&[poor, overlap(10, 90, 30)], 16, any),
            Choice::Unclear
        );
        // Every overlap within the usual limits agrees as a whole: the
        // shortest with the most differences they allow.
        for length in 16..400 {
            assert!(overlap(0, length, length / 10).agrees_as_a_whole(16));
        }
    }

    #[test]
    fn the_share_that_agrees_is_counted_in_whole_bases() {
        let overlap = Overlap {
            forward_start: 0,
            reverse_start: 0,
            length: 150,
            differences: 15,
        };
        assert!(overlap.agrees_on(90) && !overlap.agrees_on(91));
        assert_eq!(overlap.agreement(), 150 - 45);
    }
}
