//! Where the two reads of a pair overlap.
//!
//! The reads are compared without gaps: an insertion or deletion in one
//! read would be a sequencing error of a kind that is rare on the
//! instruments that produce read pairs, and allowing gaps would let
//! unrelated reads be joined.
//!
//! The search goes the way of usearch: short words shared by both reads
//! give candidate positions, each candidate is grown to both sides while
//! it keeps matching, the best stretch decides how the reads lie on each
//! other, and the overlap is then everything the two reads share in that
//! position, whatever its quality.

/// Length of the words that give candidate positions.
const WORD: usize = 5;
/// Number of different words (4 bases, [`WORD`] positions).
const WORDS: usize = 1 << (2 * WORD);
/// A word that occurs more often in the first read is only followed from
/// its first positions.
const MAX_REPEATS: usize = 8;
/// A stretch is not grown further once its score has fallen this far
/// below the best score reached.
const MAX_DROP: i32 = 8;
/// Score of a matching and of a differing pair of bases.
const MATCH: i32 = 1;
const MISMATCH: i32 = -2;
/// Share of matching bases a shortest allowed stretch must have.
const MIN_STRETCH_IDENTITY: f64 = 0.75;

/// Position of a base in a word: A, C, G, T are 0 to 3 and anything else
/// counts as A, so that positions in the read stay in step.
#[inline]
fn letter(base: u8) -> usize {
    match base {
        b'C' => 1,
        b'G' => 2,
        b'T' | b'U' => 3,
        _ => 0,
    }
}

#[inline]
fn is_plain(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T' | b'U')
}

/// Score of two bases lying on each other. A base that is not A, C, G or
/// T (an N) neither adds nor takes away.
#[inline]
fn pair_score(a: u8, b: u8) -> i32 {
    if !is_plain(a) || !is_plain(b) {
        0
    } else if letter(a) == letter(b) {
        MATCH
    } else {
        MISMATCH
    }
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
}

impl Overlap {
    /// The whole overlap of reads of `forward_length` and `reverse_length`
    /// bases that lie on each other as `stretch` says.
    pub fn through(stretch: &Stretch, forward_length: usize, reverse_length: usize) -> Self {
        let shared_before = stretch.forward_start.min(stretch.reverse_start);
        let forward_start = stretch.forward_start - shared_before;
        let reverse_start = stretch.reverse_start - shared_before;
        Overlap {
            forward_start,
            reverse_start,
            length: (forward_length - forward_start).min(reverse_length - reverse_start),
        }
    }

    /// Whether a read runs past the start of the other: the fragment is
    /// shorter than a read, and the ends that stick out are not part of
    /// it.
    pub fn is_staggered(&self, forward_length: usize) -> bool {
        self.reverse_start > 0 || self.forward_start + self.length < forward_length
    }
}

/// Finds the best stretch of two reads. Keeps its working memory between
/// reads; one per thread.
#[derive(Debug, Clone)]
pub struct Finder {
    /// How often each word occurs in the forward read (at most
    /// [`MAX_REPEATS`] are counted).
    occurrences: Vec<u8>,
    /// Positions of each word in the forward read.
    positions: Vec<u32>,
    /// The word starting at each position of the reverse read.
    reverse_words: Vec<u16>,
}

impl Default for Finder {
    fn default() -> Self {
        Finder {
            occurrences: vec![0; WORDS],
            positions: vec![0; WORDS * MAX_REPEATS],
            reverse_words: Vec::new(),
        }
    }
}

/// The word starting at every position of `sequence`.
fn words(sequence: &[u8]) -> impl Iterator<Item = usize> + '_ {
    let mut word = 0usize;
    sequence.iter().enumerate().filter_map(move |(i, base)| {
        word = (word << 2 | letter(*base)) & (WORDS - 1);
        (i + 1 >= WORD).then_some(word)
    })
}

impl Finder {
    pub fn new() -> Self {
        Self::default()
    }

    /// The best-scoring stretch of at least `min_length` bases between
    /// the forward read and the turned-around reverse read, if there is
    /// one. Of equally good stretches the first found counts.
    pub fn best_stretch(
        &mut self,
        forward: &[u8],
        reverse: &[u8],
        min_length: usize,
    ) -> Option<Stretch> {
        if reverse.len() < 2 * WORD || forward.len() < WORD {
            return None;
        }
        let min_score = (MIN_STRETCH_IDENTITY * min_length as f64) as f32;

        self.occurrences.fill(0);
        for (position, word) in words(forward).enumerate() {
            let seen = usize::from(self.occurrences[word]);
            if seen < MAX_REPEATS {
                self.positions[word * MAX_REPEATS + seen] = position as u32;
                self.occurrences[word] += 1;
            }
        }
        self.reverse_words.clear();
        self.reverse_words.extend(words(reverse).map(|w| w as u16));

        let mut best: Option<Stretch> = None;
        let mut at = 0usize;
        'positions: while at < self.reverse_words.len() {
            let word = usize::from(self.reverse_words[at]);
            for k in 0..usize::from(self.occurrences[word]) {
                let forward_at = self.positions[word * MAX_REPEATS + k] as usize;
                let stretch = grow(forward, reverse, forward_at, at);
                if stretch.length >= min_length && stretch.score as f32 >= min_score {
                    if best.is_none_or(|b| stretch.score > b.score) {
                        best = Some(stretch);
                    }
                    // Go on behind the stretch that was found.
                    at = stretch.reverse_start + stretch.length;
                    continue 'positions;
                }
            }
            at += 1;
        }
        best
    }
}

/// Grow the word at `forward_at` / `reverse_at` to the right and then to
/// the left while the score keeps close to the best reached; the stretch
/// ends where the score was best.
fn grow(forward: &[u8], reverse: &[u8], forward_at: usize, reverse_at: usize) -> Stretch {
    let mut score: i32 = (0..WORD)
        .map(|j| pair_score(forward[forward_at + j], reverse[reverse_at + j]))
        .sum();
    let mut best = score;

    let mut last = WORD - 1;
    let mut offset = WORD;
    while forward_at + offset < forward.len() && reverse_at + offset < reverse.len() {
        score += pair_score(forward[forward_at + offset], reverse[reverse_at + offset]);
        if score > best {
            best = score;
            last = offset;
        } else if best - score > MAX_DROP {
            break;
        }
        offset += 1;
    }

    score = best;
    let mut first = 0usize;
    let mut back = 1usize;
    while back <= forward_at && back <= reverse_at {
        score += pair_score(forward[forward_at - back], reverse[reverse_at - back]);
        if score > best {
            best = score;
            first = back;
        } else if best - score > MAX_DROP {
            break;
        }
        back += 1;
    }

    Stretch {
        forward_start: forward_at - first,
        reverse_start: reverse_at - first,
        length: first + last + 1,
        score: best,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FRAGMENT: &[u8] =
        b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCAT";

    fn find(forward: &[u8], reverse: &[u8]) -> Option<Overlap> {
        Finder::new()
            .best_stretch(forward, reverse, 16)
            .map(|s| Overlap::through(&s, forward.len(), reverse.len()))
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
                length: 30
            }
        );
        assert!(!overlap.is_staggered(50));
    }

    #[test]
    fn a_differing_base_does_not_hide_the_overlap() {
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[10] = if reverse[10] == b'A' { b'C' } else { b'A' };
        let overlap = find(&FRAGMENT[..50], &reverse).unwrap();
        assert_eq!((overlap.forward_start, overlap.length), (20, 30));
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
                length: 40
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
    }

    #[test]
    fn the_overlap_is_everything_shared_not_only_the_matching_stretch() {
        // The last bases of the forward read are wrong; the stretch ends
        // before them, the overlap does not.
        let mut forward = FRAGMENT[..50].to_vec();
        for base in &mut forward[44..] {
            *base = if *base == b'G' { b'T' } else { b'G' };
        }
        let stretch = Finder::new()
            .best_stretch(&forward, &FRAGMENT[20..], 16)
            .unwrap();
        assert!(stretch.forward_start + stretch.length <= 44);
        let overlap = Overlap::through(&stretch, 50, 50);
        assert_eq!((overlap.forward_start, overlap.length), (20, 30));
    }

    #[test]
    fn an_unread_base_counts_neither_for_nor_against() {
        assert_eq!(pair_score(b'N', b'A'), 0);
        assert_eq!(pair_score(b'N', b'N'), 0);
        assert_eq!(pair_score(b'A', b'A'), 1);
        assert_eq!(pair_score(b'A', b'C'), -2);
        let mut reverse = FRAGMENT[20..].to_vec();
        reverse[12] = b'N';
        assert!(find(&FRAGMENT[..50], &reverse).is_some());
    }
}
