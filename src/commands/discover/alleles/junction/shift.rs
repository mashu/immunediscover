//! How two flanks of one side of a gene lie to one another: whether one
//! is the other after some bases more.

use super::starts::start_of;
use super::TELLING_BASES;
use crate::commands::discover::alleles::flanks::versions::differences_of;

/// How two flanks of one side of a gene lie to one another.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Shift {
    /// The bases the one has before the other begins. Fewer than zero:
    /// the bases the other has before the one begins.
    pub bases: isize,
    /// The differences between the two, these bases among them.
    pub differences: usize,
}

/// How `flank` lies to `other`, both outwards; `None` if they are two
/// flanks that have nothing to do with one another.
///
/// Without a shift they are one flank if they differ in few bases
/// ([`differences_of`]). With a shift the same holds for what is left,
/// and the first [`TELLING_BASES`] of it are the same letter for letter.
/// Of several ways the one with the fewest differences counts, of those
/// the one with the greatest shift: what can be a base of the gene is
/// one. Where each could be the longer one with the same right, that
/// shift says nothing.
pub(super) fn shift_between(flank: &[u8], other: &[u8], max_variation: f64) -> Option<Shift> {
    let mut nearest = differences_of(flank, other, max_variation).map(|differences| Shift {
        bases: 0,
        differences,
    });
    let furthest = (flank.len().max(other.len())).saturating_sub(TELLING_BASES);
    for bases in 1..=furthest {
        if nearest.is_some_and(|held| held.differences < bases) {
            break;
        }
        let beyond = |longer: &[u8], shorter: &[u8]| -> Option<usize> {
            let rest = longer.get(bases..)?;
            if start_of(rest)? != start_of(shorter)? {
                return None;
            }
            Some(bases + differences_of(rest, shorter, max_variation)?)
        };
        const NONE: usize = usize::MAX;
        let (longer, shorter) = (
            beyond(flank, other).unwrap_or(NONE),
            beyond(other, flank).unwrap_or(NONE),
        );
        let differences = longer.min(shorter);
        if longer != shorter && nearest.is_none_or(|held| differences <= held.differences) {
            let bases = bases as isize;
            nearest = Some(Shift {
                bases: if longer < shorter { bases } else { -bases },
                differences,
            });
        }
    }
    nearest
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::gotoh::tests::Dice;

    const MAX_VARIATION: f64 = 0.15;
    /// A flank of twenty bases, outwards, that begins with a heptamer.
    const FLANK: &str = "CACAGTGAATCAGCTTACGG";
    /// Another one, of another gene, with the same heptamer.
    const OTHER: &str = "CACAGTGTCGGATTCACTAG";

    /// The bases `flank` has before `other` begins.
    fn shift(flank: &str, other: &str) -> Option<isize> {
        shift_between(flank.as_bytes(), other.as_bytes(), MAX_VARIATION).map(|s| s.bases)
    }

    #[test]
    fn a_flank_that_follows_further_bases_begins_later_by_them() {
        for between in ["T", "TA", "CCG", "TTGAC", "CATTGACCAGT"] {
            let later = &format!("{between}{FLANK}")[..20];
            let bases = between.len() as isize;
            assert_eq!(shift(later, FLANK), Some(bases), "{between}");
            assert_eq!(shift(FLANK, later), Some(-bases), "{between}");
        }
        // The first base of the flank twice: what can be a base of the
        // gene is one.
        assert_eq!(shift(&format!("C{FLANK}")[..20], FLANK), Some(1));
        // One error in the flank changes nothing about it.
        assert_eq!(shift("TCACAGTGAATCACCTTACG", FLANK), Some(1));
    }

    #[test]
    fn a_change_inside_a_flank_moves_no_end() {
        assert_eq!(shift(FLANK, FLANK), Some(0));
        // Another first base, another base further on, a base more and a
        // base less behind the first.
        assert_eq!(shift("TACAGTGAATCAGCTTACGG", FLANK), Some(0));
        assert_eq!(shift("CACAGTGAATCACCTTACGG", FLANK), Some(0));
        assert_eq!(shift("CACTAGTGAATCAGCTTACG", FLANK), Some(0));
        assert_eq!(shift("CAAGTGAATCAGCTTACGGA", FLANK), Some(0));
        // Two genes that share no more than the heptamer.
        assert_eq!(shift(OTHER, FLANK), None);
        // Fewer than seven bases of a flank tell nothing.
        assert_eq!(shift("TTGACTTGACTTGACACAGT", FLANK), None);
    }

    #[test]
    fn two_flanks_lie_to_one_another_alike_whichever_is_named_first() {
        let mut dice = Dice(0x5eed_0012);
        let mut shifted = 0;
        for _ in 0..4000 {
            let mut flank: Vec<u8> = dice.sequence(20);
            if dice.below(2) == 0 {
                // Few letters: many ways to lay the two.
                flank
                    .iter_mut()
                    .for_each(|base| *base = b"AC"[usize::from(*base > b'C')]);
            }
            let mut other: Vec<u8> = {
                let more = dice.below(4);
                dice.sequence(more)
            };
            other.extend(&flank);
            for _ in 0..dice.below(3) {
                let at = dice.below(other.len());
                other[at] = dice.base();
            }
            other.truncate(20);
            let one = shift_between(&flank, &other, MAX_VARIATION);
            let two = shift_between(&other, &flank, MAX_VARIATION);
            let turned = two.map(|shift| Shift {
                bases: -shift.bases,
                ..shift
            });
            assert_eq!(one, turned, "{flank:?} {other:?}");
            shifted += usize::from(one.is_some_and(|shift| shift.bases != 0));
        }
        assert!(shifted > 1000, "{shifted}");
    }
}
