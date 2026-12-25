//! Two reads laid on each other, and the merged read they give.

use super::outcome::Placed;
use super::overlap::{as_dna, Place};
use super::quality::{self, Qualities, OFFSET};
use crate::seq::dna;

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
    /// Lay out a pair that [`super::merge::Merger::merge`] placed, from its two reads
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

/// The base that pairs with `base` on the other strand
/// ([`dna::other_strand`]), with U taken as T ([`as_dna`]): a letter for
/// several bases gives the letter for the bases that pair with them, any
/// other sign stays what it is.
pub(crate) fn complement(base: u8) -> u8 {
    dna::other_strand(as_dna(base))
}

/// Turn a read around: the other strand, read from its own start.
pub(super) fn turn(sequence: &mut [u8]) {
    sequence.reverse();
    for base in sequence {
        *base = complement(*base);
    }
}
