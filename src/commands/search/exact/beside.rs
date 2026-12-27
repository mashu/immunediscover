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
//! one, the read shows the shorter one ([`ends_at_inner`]).
//!
//! It also tells a gene of a few bases from the same bases elsewhere
//! ([`lies_there_by_chance`]).

use super::flanks::{Side, HEPTAMER_BASES};
use super::signal::{HEPTAMER_AFTER, HEPTAMER_BEFORE};
use crate::distance::agree;
use crate::seq::search::Occurrence;
use crate::seq::slice::{after, before};
use crate::seq::GeneType;

/// Bases of the heptamer next to the gene that recombination needs.
pub(super) const NEEDED: usize = 3;

/// How much of a heptamer stands next to the end `at` of a gene: whether
/// the needed bases do, and how many of the seven agree with the usual
/// one. `None` at the border of a read, where there is no telling.
fn heptamer(read: &str, side: Side, at: usize) -> Option<(bool, usize)> {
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
    if there.len() < HEPTAMER_BASES {
        return None;
    }
    let agreeing = there
        .bytes()
        .zip(usual.bytes())
        .filter(|&(a, b)| agree(a, b))
        .count();
    Some((there.get(needed.clone()) == usual.get(needed), agreeing))
}

/// Whether the signal on a side says that the gene ends at `inner` and not
/// at `outer`: the needed bases stand next to the one and not to the
/// other, and more of the seven agree there.
///
/// Held against the ends of all 331 human genes and alleles of them that
/// are one to six bases longer or shorter, this never takes the shorter
/// allele for a longer one that is there, and misses 45 of 2,365 that end
/// earlier. (To ask for five bases that agree, whatever stands at the
/// other end, misses 107: IGHD5-24 has `GGCCGTG`, of which four do.)
fn ends_at_inner(read: &str, side: Side, inner: usize, outer: usize) -> bool {
    let ends = (heptamer(read, side, inner), heptamer(read, side, outer));
    match ends {
        (Some((true, of_inner)), Some((false, of_outer))) => of_inner > of_outer,
        // The read ends inside the heptamer of the longer one.
        _ => false,
    }
}

/// The number of the occurrence that a read shows at a place, of a gene of
/// the type `gene`; `None` where nothing but chance put it there
/// ([`lies_there_by_chance`]). The occurrences are those of one place of
/// the read: the one that holds the others first, and of those that begin
/// together the longest first.
pub(super) fn shown_at(read: &str, place: &[Occurrence], gene: GeneType) -> Option<usize> {
    let [outer, inside @ ..] = place else {
        return None;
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
                    && ends_at_inner(read, side, end(inner, side), end(outer, side))
            })
    };
    // Of several the longest, and of equally long ones the first.
    let shown = inside
        .iter()
        .enumerate()
        .filter(|(_, inner)| fits_better(inner))
        .max_by_key(|&(number, inner)| (inner.len(), std::cmp::Reverse(number)))
        .map_or(0, |(number, _)| number + 1);
    (!lies_there_by_chance(read, &place[shown], gene)).then_some(shown)
}

/// Bases of an allele from which on it lies in a read as a gene, and not by
/// chance. The genes of a locus and what stands beside them are some
/// 10,000 bases, and a database has some ten alleles as short as this: one
/// of 8 bases lies there once or twice by chance, one of 12 in fewer than
/// one locus of a hundred.
const NOT_BY_CHANCE: usize = 12;

/// Whether an allele lies at a place that is no gene. A D gene can have so
/// few bases that they stand elsewhere too: the gene TRDD1 is `GAAATAGT`,
/// and 28 bases before it the human genome has `GATATAGT`. If one donor had
/// an allele with these bases, all would seem to. A gene with a signal on
/// both sides has the needed bases of a heptamer next to it on one of them
/// at least, also when the donor's own allele ends at another base on the
/// other.
fn lies_there_by_chance(read: &str, occurrence: &Occurrence, gene: GeneType) -> bool {
    let no_signal = |side: Side, at: usize| matches!(heptamer(read, side, at), Some((false, _)));
    Side::with_signal(gene) == Side::BOTH
        && occurrence.len() < NOT_BY_CHANCE
        && no_signal(Side::Before, occurrence.start)
        && no_signal(Side::After, occurrence.end)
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
        // Six bases agree, but not the three that are needed.
        assert_eq!(v("TTTGTGCGAGAGACATAGTGTTT"), [1]);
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
    fn a_heptamer_that_is_unlike_the_usual_one_still_tells() {
        // IGHD5-24 behind GGCCGTG, of which four bases are the usual ones,
        // and an allele with a G more at its beginning.
        let alleles = ["GTAGAGATGGCTACAATTAC", "GGTAGAGATGGCTACAATTAC"];
        let d = |read: &str| shown(&alleles, read, GeneType::D);
        assert_eq!(d("GGGTGCCAGGCCGTGGTAGAGATGGCTACAATTACCACAGTG"), [0]);
        assert_eq!(d("GGGTGCCAGGCCGTGGGTAGAGATGGCTACAATTACCACAGTG"), [1]);
    }

    #[test]
    fn a_short_d_gene_counts_only_where_a_signal_stands_beside_it() {
        // TRDD1 with what stands before it in the genome. There, 28 bases
        // before the gene, stands GATATAGT: here an allele, made up.
        let before = "CTCCATGTTCAAATAGATATAGTATTTTTTCACAGTAAATTCCCCAAAGTG";
        let (first, other) = ("GAAATAGT", "GATATAGT");
        let read = |allele: &str| format!("{before}{allele}CACTCAAACGAATAC");
        let found = |alleles: &[&str], read: &str| {
            let shown = PatternSet::new(alleles)
                .unwrap()
                .occurrences_shown(read.as_bytes(), |place| shown_at(read, place, GeneType::D));
            let at: Vec<(usize, usize)> = (shown.occurrences.iter())
                .map(|occurrence| (occurrence.pattern, occurrence.start))
                .collect();
            (at, shown.not_shown)
        };
        let both = [first, other];
        assert_eq!(
            found(&both, &read(first)),
            (vec![(0, before.len())], vec![1])
        );
        // A donor who has it: counted where the gene is, and not before.
        assert_eq!(
            found(&both, &read(other)),
            (vec![(1, before.len())], vec![])
        );
        // One side is enough: this donor's allele has a base more.
        let longer = format!("{before}{first}GCACTCAAACGAATAC");
        assert_eq!(found(&both, &longer).0, [(0, before.len())]);
        // At the border of the read there is no telling.
        assert_eq!(found(&both, "GTGATATAGTATTTTTTCAC").0, [(1, 2)]);
        // An allele of twelve bases does not lie anywhere by chance.
        let long = ["GATATAGTATTT"];
        assert_eq!(found(&long, &read(first)).0, [(0, 15)]);
    }

    /// Every end of a human gene beside a signal, as it stands in the
    /// reference genome, against alleles that end up to six bases before
    /// or behind it.
    #[test]
    fn the_ends_of_all_human_genes_are_told_and_never_taken_for_shorter_ones() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("scripts/data/genes-GRCh38.tsv.gz");
        let genes = crate::io::tsv::read_tsv(&path).unwrap();
        let column = |name: &str| genes.written(name).unwrap();
        let (segments, sequences) = (column("segment"), column("sequence"));
        let (befores, afters) = (column("before"), column("after"));
        let (mut ends, mut shorter, mut missed) = (0, 0, 0);
        for (row, bases) in sequences.iter().enumerate() {
            let gene: GeneType = segments[row].parse().unwrap();
            for &side in Side::with_signal(gene) {
                ends += 1;
                for apart in 1..=6 {
                    // Bases of the signal that belong to a longer allele,
                    // and those that a shorter one lacks.
                    let (more, less) = match side {
                        Side::After => (&afters[row][..apart], bases.len() - apart),
                        Side::Before => {
                            let before = &befores[row];
                            (&before[before.len() - apart..], apart)
                        }
                    };
                    // What a read of the allele `bases` shows, of two that
                    // end at `apart` bases from each other.
                    let read = |bases: &str| format!("{}{bases}{}", befores[row], afters[row]);
                    let start = befores[row].len();
                    let shows_inner = |bases: &str, inner: isize, outer: isize| {
                        let at = |out: isize| {
                            match side {
                                Side::After => (start + bases.len()).checked_add_signed(out),
                                Side::Before => start.checked_add_signed(-out),
                            }
                            .unwrap()
                        };
                        ends_at_inner(&read(bases), side, at(inner), at(outer))
                    };
                    let apart = apart as isize;
                    // The gene, with a longer and with a shorter allele known.
                    shorter += 1;
                    missed += usize::from(!shows_inner(bases, 0, apart));
                    assert!(!shows_inner(bases, -apart, 0), "row {row}, {apart}");
                    // The longer allele itself.
                    let longer = match side {
                        Side::After => format!("{bases}{more}"),
                        Side::Before => format!("{more}{bases}"),
                    };
                    assert!(!shows_inner(&longer, -apart, 0), "row {row}, {apart}");
                    // The shorter allele, where the signal begins with what
                    // it lacks, so that the gene can be read there too.
                    let (kept, lost) = match side {
                        Side::After => bases.split_at(less),
                        Side::Before => {
                            let (lost, kept) = bases.split_at(less);
                            (kept, lost)
                        }
                    };
                    if more == lost {
                        shorter += 1;
                        missed += usize::from(!shows_inner(kept, 0, apart));
                    }
                }
            }
        }
        assert_eq!((ends, shorter, missed), (361, 2365, 45));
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
