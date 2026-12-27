//! Which of two alleles a read shows when one lies inside the other.
//!
//! The longer one, as a rule: wherever it lies, the shorter one lies as
//! well. There is one case in which this is wrong. An allele that lacks
//! bases at the end of the gene is followed by the heptamer of the
//! recombination signal where the longer allele still has bases of its
//! own, and the first bases of the heptamer can be the very bases that
//! are missing: `GAGA` followed by `CACAGTG` holds the allele `GAGACA`
//! too. The same happens where the gene ends in a run of one base and
//! the allele has one fewer of them. The read then holds both, and all
//! reads of the donor do: counted for the longer allele, a donor would be
//! given an allele that it does not have.
//!
//! The heptamer tells the two apart. Recombination needs its three bases
//! next to the gene, `CAC`, and nearly every gene has them. So where two
//! alleles end at different places beside a signal, and the heptamer
//! stands at the end of the shorter one and not at that of the longer
//! one, the read shows the shorter one.

use super::flanks::{Side, HEPTAMER_BASES};
use super::signal::{HEPTAMER_AFTER, HEPTAMER_BEFORE};
use crate::distance::agree;
use crate::seq::search::Occurrence;
use crate::seq::slice::{after, before};
use crate::seq::GeneType;

/// Bases of the heptamer next to the gene that recombination needs.
pub(super) const NEEDED: usize = 3;
/// Bases of the seven that agree with the usual heptamer where there is
/// one, those that are needed among them. Chosen: a heptamer differs from
/// the usual one in one or two bases at most in all but a few genes, and
/// seven bases taken by chance are taken for one once in 250 times.
pub(super) const AGREEING: usize = 5;

/// Whether the needed bases of a heptamer stand next to the end `at` of a
/// gene, and whether the whole looks like one.
fn heptamer(read: &str, side: Side, at: usize) -> (bool, bool) {
    let (there, usual, needed) = match side {
        Side::After => (
            after(read, at, 0, HEPTAMER_BASES),
            HEPTAMER_AFTER,
            0..NEEDED,
        ),
        Side::Before => (
            before(read, at, 0, HEPTAMER_BASES),
            HEPTAMER_BEFORE,
            HEPTAMER_BASES - NEEDED..HEPTAMER_BASES,
        ),
    };
    // At the border of a read there is no telling.
    if there.len() < HEPTAMER_BASES {
        return (false, false);
    }
    let has_needed = there.get(needed.clone()) == usual.get(needed);
    let agreeing = there
        .bytes()
        .zip(usual.bytes())
        .filter(|&(a, b)| agree(a, b))
        .count();
    (has_needed, has_needed && agreeing >= AGREEING)
}

/// The number of the occurrence that a read shows at a place, of a gene of
/// the type `gene`. The occurrences are those of one place of the read:
/// the one that holds the others first, and of those that begin together
/// the longest first.
pub(super) fn shown_at(read: &str, place: &[Occurrence], gene: GeneType) -> usize {
    let [outer, inside @ ..] = place else {
        return 0;
    };
    let with_signal = Side::with_signal(gene);
    let end = |occurrence: &Occurrence, side: Side| match side {
        Side::Before => occurrence.start,
        Side::After => occurrence.end,
    };
    let fits_better = |inner: &Occurrence| {
        let mut apart = Side::BOTH
            .into_iter()
            .filter(|&side| end(inner, side) != end(outer, side))
            .peekable();
        // Of two that end alike nothing tells which it is, and neither
        // does the side without a signal.
        apart.peek().is_some()
            && apart.all(|side| {
                with_signal.contains(&side)
                    && !heptamer(read, side, end(outer, side)).0
                    && heptamer(read, side, end(inner, side)).1
            })
    };
    // Of several the longest, and of equally long ones the first.
    inside
        .iter()
        .enumerate()
        .filter(|(_, inner)| fits_better(inner))
        .max_by_key(|&(number, inner)| (inner.len(), std::cmp::Reverse(number)))
        .map_or(0, |(number, _)| number + 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::search::PatternSet;

    /// What a read shows of these alleles.
    fn shown(alleles: &[&str], read: &str, gene: GeneType) -> Vec<usize> {
        PatternSet::new(alleles)
            .unwrap()
            .occurrences_shown(read.as_bytes(), |place| shown_at(read, place, gene))
            .occurrences
            .iter()
            .map(|occurrence| occurrence.pattern)
            .collect()
    }

    #[test]
    fn the_heptamer_tells_which_of_two_v_alleles_a_read_shows() {
        // The second has two bases more, and the heptamer begins with the
        // same two.
        let alleles = ["TGTGCGAGAGA", "TGTGCGAGAGACA"];
        let v = |read: &str| shown(&alleles, read, GeneType::V);
        assert_eq!(v("TTTGTGCGAGAGACACAGTGTTT"), [0]);
        assert_eq!(v("TTTGTGCGAGAGACACACAGTGTTT"), [1]);
        // A heptamer that differs in two of its last four bases is one.
        assert_eq!(v("TTTGTGCGAGAGACACTATGTTT"), [0]);
        // Without a heptamer at either end, the longer one.
        assert_eq!(v("TTTGTGCGAGAGACATTTTTTTT"), [1]);
        // The read ends inside the heptamer: no telling.
        assert_eq!(v("TTTGTGCGAGAGACACAGT"), [1]);
    }

    #[test]
    fn a_d_gene_is_told_by_the_signal_on_either_side() {
        // IGHD1-1 and an allele with one G fewer at its beginning, each
        // with the bases that stand around it in the genome.
        let alleles = ["GGTACAACTGGAACGAC", "GTACAACTGGAACGAC"];
        let d = |read: &str| shown(&alleles, read, GeneType::D);
        assert_eq!(d("CCCGAGTCACGGTGGGTACAACTGGAACGACCACCGTGAGA"), [0]);
        assert_eq!(d("CCCGAGTCACGGTGGTACAACTGGAACGACCACCGTGAGA"), [1]);
        // At the other end: one C fewer before CACCGTG.
        let alleles = ["GGTACAACTGGAACGAC", "GGTACAACTGGAACGA"];
        let d = |read: &str| shown(&alleles, read, GeneType::D);
        assert_eq!(d("CACGGTGGGTACAACTGGAACGACCACCGTGAGA"), [0]);
        assert_eq!(d("CACGGTGGGTACAACTGGAACGACACCGTGAGA"), [1]);
    }

    #[test]
    fn the_side_without_a_signal_tells_nothing() {
        // A V allele of which the database has only a part, from the
        // third base on: the longer one, whatever stands before it.
        let alleles = ["CACAGTGCAGGTG", "CAGGTG"];
        assert_eq!(
            shown(&alleles, "TTCACAGTGCAGGTGCACAGTGTT", GeneType::V),
            [0]
        );
        // A J allele that is cut short at its splice site, likewise, though
        // the bases behind it look like a heptamer.
        let alleles = ["ACTACTGGCACAGTG", "ACTACTGG"];
        assert_eq!(
            shown(&alleles, "TTCACTGTGACTACTGGCACAGTGGTAAG", GeneType::J),
            [0]
        );
    }

    #[test]
    fn a_j_gene_is_told_by_the_signal_before_it() {
        let alleles = ["TGACTACTTTGACTAC", "ACTACTTTGACTAC"];
        let j = |read: &str| shown(&alleles, read, GeneType::J);
        // CACTGTG and then ACTAC: the TG belongs to the heptamer.
        assert_eq!(j("GGCACTGTGACTACTTTGACTACGTAAG"), [1]);
        assert_eq!(j("GGCACTGTGTGACTACTTTGACTACGTAAG"), [0]);
    }

    #[test]
    fn of_several_that_fit_the_longest_is_shown() {
        // The three end alike but for one base each; the heptamer stands
        // behind the first two only as far as the last base allows.
        let alleles = ["GAGA", "TGCGAGA", "TGCGAGACA"];
        assert_eq!(shown(&alleles, "TTTGCGAGACACAGTGTT", GeneType::V), [1]);
    }
}
