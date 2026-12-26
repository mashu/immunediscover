//! A sequence of a well as two others of the well joined: which two, where
//! the join lies, how many reads it has beside theirs, and what its bases
//! say.

use std::cmp::Reverse;

use super::hmm::{chimera_probability, Mutation, PRIOR};
use crate::distance::{differences_text, same_base};

/// A sequence of a well, as the table reports it.
#[derive(Debug, Clone)]
pub struct Reported<'a> {
    pub name: &'a str,
    pub sequence: &'a [u8],
    pub reads: i64,
}

/// The two sequences a third could be joined from, in one well.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Parents {
    /// The sequence it starts like and the one it ends like, as numbers
    /// in the list of the well.
    pub start: usize,
    pub end: usize,
    /// The bases where it is like both: the stretch in which the join lies.
    pub overlap: usize,
}

/// The bases at the start of `a` that are like those of `b`: up to the
/// first base that differs. An unread base differs from nothing.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .take_while(|(&x, &y)| same_base(x, y) != Some(false))
        .count()
}

/// The bases at the end of `a` that are like those of `b`.
fn common_suffix(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(&x, &y)| same_base(x, y) != Some(false))
        .count()
}

/// The bases that a sequence of `length` bases has in common with both
/// when it is like the first `prefix` bases of one and the last `suffix`
/// bases of another; `None` when they are fewer than `min_overlap`, or
/// when one of the two holds the sequence whole: that is no join.
fn overlap_of(length: usize, prefix: usize, suffix: usize, min_overlap: usize) -> Option<usize> {
    let fits = prefix < length && suffix < length && prefix + suffix >= length + min_overlap;
    fits.then(|| prefix + suffix - length)
}

/// Whether `own` starts like one of `others` and ends like another, the
/// two stretches sharing at least `min_overlap` bases. How many reads any
/// of them has is not asked.
pub fn starts_and_ends_like(own: &[u8], others: &[&[u8]], min_overlap: usize) -> bool {
    let fits: Vec<(usize, usize)> = (others.iter())
        .map(|other| (common_prefix(own, other), common_suffix(own, other)))
        .collect();
    (0..fits.len()).any(|start| {
        (0..fits.len()).any(|end| {
            let (prefix, suffix) = (fits[start].0, fits[end].1);
            start != end && overlap_of(own.len(), prefix, suffix, min_overlap).is_some()
        })
    })
}

/// The two sequences of a well that sequence `of` could be joined from:
/// both have more reads, it starts like the one and ends like the other,
/// and the two stretches share at least `min_overlap` bases. `None` when
/// there is no such pair.
///
/// Chimeras of two sequences form in proportion to what there is of
/// either. Of several pairs, the one is taken whose rarer sequence has
/// the most reads; of those, the one whose other sequence has the most;
/// of those, the one with the longest shared stretch. Two alleles of a
/// gene can fit alike where a third sequence joined to one of them does
/// not reach the bases by which they differ, or be a base apart: how far
/// a sequence fits says little about which of them it was made from, and
/// how much of it there is says more.
///
/// What is still equal is taken by name and by bases: the place of a
/// sequence in the list decides nothing.
pub fn parents_of(well: &[Reported<'_>], of: usize, min_overlap: usize) -> Option<Parents> {
    let own = &well[of];
    let length = own.sequence.len();
    // The sequences with more reads, most first, and how far each fits
    // from the start and from the end.
    let mut more: Vec<usize> = (0..well.len())
        .filter(|&other| well[other].reads > own.reads && well[other].sequence != own.sequence)
        .collect();
    more.sort_by_key(|&other| {
        let other = &well[other];
        (Reverse(other.reads), other.name, other.sequence)
    });
    let fits: Vec<(usize, usize)> = more
        .iter()
        .map(|&other| {
            let other = well[other].sequence;
            (
                common_prefix(own.sequence, other),
                common_suffix(own.sequence, other),
            )
        })
        .collect();
    let joined = |start: usize, end: usize| -> Option<Parents> {
        let overlap = overlap_of(length, fits[start].0, fits[end].1, min_overlap)?;
        Some(Parents {
            start: more[start],
            end: more[end],
            overlap,
        })
    };
    let mut best: Option<((i64, i64, usize), Parents)> = None;
    for rarer in 0..more.len() {
        let reads = well[more[rarer]].reads;
        if best.is_some_and(|((of_rarer, _, _), _)| of_rarer > reads) {
            break;
        }
        for other in 0..rarer {
            for parents in [joined(other, rarer), joined(rarer, other)]
                .into_iter()
                .flatten()
            {
                let rank = (reads, well[more[other]].reads, parents.overlap);
                if best.is_none_or(|(held, _)| rank > held) {
                    best = Some((rank, parents));
                }
            }
        }
    }
    best.map(|(_, parents)| parents)
}

/// How likely the bases of sequence `of` are those of a chimera of the
/// sequences of its well that have more reads: the model of CHMMera,
/// with those sequences as references.
pub fn probability_in(well: &[Reported<'_>], of: usize, mutation: Mutation) -> f64 {
    let own = &well[of];
    let references: Vec<&[u8]> = well
        .iter()
        .filter(|other| other.reads > own.reads && other.sequence != own.sequence)
        .map(|other| other.sequence)
        .collect();
    chimera_probability(own.sequence, &references, PRIOR, mutation)
}

/// At how many bases `sequence` differs from `other` when the two are
/// laid flush at the start (`at_start`) or flush at the end. A base
/// that has none of the other over it differs; an unread base differs
/// from nothing.
fn bases_apart(sequence: &[u8], other: &[u8], at_start: bool) -> usize {
    let differ = |(&a, &b): (&u8, &u8)| same_base(a, b) == Some(false);
    let differing = if at_start {
        sequence
            .iter()
            .zip(other)
            .filter(|&pair| differ(pair))
            .count()
    } else {
        sequence
            .iter()
            .rev()
            .zip(other.iter().rev())
            .filter(|&pair| differ(pair))
            .count()
    };
    differing + sequence.len().saturating_sub(other.len())
}

/// Where a sequence changes from the one it starts like to the one it
/// ends like, and what it does not share with either.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Join {
    /// The first and the last base of the stretch where it is like both,
    /// counted from 1: the join lies somewhere in it. Where the two parts
    /// only touch, the first is one more than the last, and the join lies
    /// between these two bases.
    pub stretch: (usize, usize),
    /// Where it differs from the one it starts like, and from the one it
    /// ends like, by position in each ([`crate::distance::differences`]).
    pub from_start: String,
    pub from_end: String,
}

impl Join {
    /// The join of `own`, which starts like `start` and ends like `end`.
    pub fn of(own: &[u8], start: &[u8], end: &[u8]) -> Join {
        let prefix = common_prefix(own, start);
        let suffix = common_suffix(own, end);
        let first = own.len().saturating_sub(suffix) + 1;
        Join {
            stretch: (first, prefix),
            from_start: differences_text(start, own),
            from_end: differences_text(end, own),
        }
    }
}

/// A sequence in a well in which it could be a chimera.
#[derive(Debug, Clone, PartialEq)]
pub struct Joined {
    /// The names of the two sequences it could be joined from.
    pub start: String,
    pub end: String,
    /// The bases where it is like both.
    pub overlap: usize,
    /// Where the join lies and how the sequence differs from the two.
    pub join: Join,
    /// Its reads beside those of the rarer of the two.
    pub ratio: f64,
    /// How likely its bases are those of a chimera.
    pub probability: f64,
    /// The one of the two it differs least from, and at how many bases.
    pub nearer: String,
    pub apart: usize,
}

/// Sequence `of` of a well as a join of two others of the well, with its
/// reads beside theirs and what its bases say. `None` when it is not
/// built like a join of two sequences with more reads.
pub fn join_in(
    well: &[Reported<'_>],
    of: usize,
    min_overlap: usize,
    mutation: Mutation,
) -> Option<Joined> {
    let parents = parents_of(well, of, min_overlap)?;
    let (start, end) = (&well[parents.start], &well[parents.end]);
    let rarer = start.reads.min(end.reads).max(1) as f64;
    let own = well[of].sequence;
    let (nearer, apart) = [
        (start.name, bases_apart(own, start.sequence, true)),
        (end.name, bases_apart(own, end.sequence, false)),
    ]
    .into_iter()
    .min_by_key(|&(_, apart)| apart)
    .expect("two sequences");
    Some(Joined {
        start: start.name.to_string(),
        end: end.name.to_string(),
        overlap: parents.overlap,
        join: Join::of(own, start.sequence, end.sequence),
        ratio: well[of].reads as f64 / rarer,
        probability: probability_in(well, of, mutation),
        nearer: nearer.to_string(),
        apart,
    })
}

#[cfg(test)]
mod tests {
    use super::super::hmm::BASE_MUTATION;
    use super::*;

    fn reported<'a>(name: &'a str, sequence: &'a str, reads: i64) -> Reported<'a> {
        Reported {
            name,
            sequence: sequence.as_bytes(),
            reads,
        }
    }

    // Two sequences that differ at bases 3 and 28 of 30, and the two
    // ways of joining them.
    const FIRST: &str = "ACGTACGTACGTACGTACGTACGTACGTAC";
    const SECOND: &str = "ACTTACGTACGTACGTACGTACGTACGAAC";
    const FIRST_THEN_SECOND: &str = "ACGTACGTACGTACGTACGTACGTACGAAC";

    #[test]
    fn a_join_needs_two_sequences_with_more_reads_and_a_shared_stretch() {
        let donor = [
            reported("A*01", FIRST, 500),
            reported("A*02", SECOND, 400),
            reported("A*01_S1", FIRST_THEN_SECOND, 20),
        ];
        // Like the first up to base 27, like the second from base 4 on:
        // 24 bases fit both.
        assert_eq!(
            parents_of(&donor, 2, 10),
            Some(Parents {
                start: 0,
                end: 1,
                overlap: 24
            })
        );
        // The two it is made of are no joins themselves.
        assert_eq!(parents_of(&donor, 0, 10), None);
        assert_eq!(parents_of(&donor, 1, 10), None);
        // A longer shared stretch than there is cannot be asked for.
        assert_eq!(parents_of(&donor, 2, 25), None);
        // With more reads than one of the two it is no join of them.
        let strong = [
            reported("A*01", FIRST, 500),
            reported("A*02", SECOND, 400),
            reported("A*01_S1", FIRST_THEN_SECOND, 450),
        ];
        assert_eq!(parents_of(&strong, 2, 10), None);
        // Without one of the two there is nothing to join.
        assert_eq!(
            parents_of(
                &donor[..1]
                    .iter()
                    .chain(&donor[2..])
                    .cloned()
                    .collect::<Vec<_>>(),
                1,
                10
            ),
            None
        );
    }

    #[test]
    fn the_two_may_be_of_different_genes_and_lengths() {
        // The start of one gene and the end of a longer one, alike over
        // twelve bases in the middle.
        let shared = "GGGTTTAAACCC";
        let one = format!("ACACACACAC{shared}TGTGTGTG");
        let other = format!("CTCTCTCTCTCTCT{shared}AGAGAGAGAG");
        let joined = format!("ACACACACAC{shared}AGAGAGAGAG");
        let donor = [
            reported("G1*01", &one, 300),
            reported("G2*01", &other, 200),
            reported("G1*01_S1", &joined, 9),
        ];
        assert_eq!(
            parents_of(&donor, 2, 10),
            Some(Parents {
                start: 0,
                end: 1,
                overlap: 12
            })
        );
    }

    #[test]
    fn the_join_lies_in_the_stretch_that_fits_both() {
        //           1234567890123456
        let start = b"AAAACCCCGGGGTTTT";
        let end = b"TAAACCCCGGGGTTTA";
        // Like `start` up to base 15, like `end` from base 2 on.
        let own = b"AAAACCCCGGGGTTTA";
        let join = Join::of(own, start, end);
        assert_eq!(join.stretch, (2, 15));
        assert_eq!(join.from_start, "16T>A");
        assert_eq!(join.from_end, "1T>A");
        // The stretch is as long as the overlap the parents are chosen by.
        let donor = [
            reported("own", "AAAACCCCGGGGTTTA", 5),
            reported("start", "AAAACCCCGGGGTTTT", 50),
            reported("end", "TAAACCCCGGGGTTTA", 60),
        ];
        let parents = parents_of(&donor, 0, 4).unwrap();
        assert_eq!(parents.overlap, 14);
        // Two that only touch share no base: the join lies between base 4
        // and base 5.
        let join = Join::of(b"AAAATTTT", b"AAAACCCC", b"GGGGTTTT");
        assert_eq!(join.stretch, (5, 4));
        assert_eq!(join.from_start, "5C>T;6C>T;7C>T;8C>T");
        // Of different lengths: the missing bases are named as such.
        let join = Join::of(b"AAAACCCCGGGG", b"AAAACCCCTTTTAA", b"TTCCCCGGGG");
        assert_eq!(join.stretch, (5, 8));
        assert!(join.from_end.contains("ins"), "{}", join.from_end);
    }

    #[test]
    fn the_bases_are_weighed_against_the_sequences_with_more_reads() {
        // Two alleles that differ at six bases, three near either end.
        let first = "ACGTTGCA".repeat(12);
        let mut second = first.clone().into_bytes();
        for place in [5, 14, 23, 60, 70, 88] {
            second[place] = if second[place] == b'A' { b'C' } else { b'A' };
        }
        let second = String::from_utf8(second).unwrap();
        let join = format!("{}{}", &first[..48], &second[48..]);
        // One base from the first allele: the base the second has at 88.
        let mut near = first.clone().into_bytes();
        near[88] = second.as_bytes()[88];
        let near = String::from_utf8(near).unwrap();
        let donor = [
            reported("A*01", &first, 500),
            reported("A*02", &second, 400),
            reported("A*01_S1", &join, 20),
            reported("A*01_S2", &near, 20),
        ];
        let chmmera = Mutation::Estimated(BASE_MUTATION);
        // Both are, base for base, a join of the two alleles.
        assert!(parents_of(&donor, 2, 10).is_some());
        assert!(parents_of(&donor, 3, 10).is_some());
        // Three bases of each say chimera; one base does not.
        assert!(probability_in(&donor, 2, chmmera) > 0.9);
        assert!(probability_in(&donor, 3, chmmera) < 0.5);
        // The alleles have nothing above them to be joined from.
        assert_eq!(probability_in(&donor, 0, chmmera), 0.0);
    }

    #[test]
    fn of_two_alleles_that_fit_the_one_with_more_reads_is_what_a_sequence_was_joined_from() {
        // The end of the sequence is that of A*02, and A*03 is a base
        // further away: by how far they fit, A*02 it is.
        let third = "ACTTACGTACGTACGTACGTACGTACGAAC";
        let second = "ACTTACGAACGTACGTACGTACGTACGAAC";
        let well = [
            reported("A*01", FIRST, 500),
            reported("A*02", third, 30),
            reported("A*03", second, 400),
            reported("A*01_S1", FIRST_THEN_SECOND, 20),
        ];
        let parents = parents_of(&well, 3, 10).unwrap();
        assert_eq!((parents.start, parents.end, parents.overlap), (0, 2, 19));
        // Beside the 30 reads of A*02, its 20 would be as many as an
        // allele has.
        let mutation = Mutation::Estimated(BASE_MUTATION);
        assert_eq!(join_in(&well, 3, 10, mutation).unwrap().ratio, 0.05);
        // With as many reads of either, the one that fits further.
        let mut even = well.clone();
        even[1].reads = 400;
        assert_eq!(parents_of(&even, 3, 10).unwrap().end, 1);
        // Where only A*02 shares a stretch as long as is asked for, it is
        // the one.
        assert_eq!(parents_of(&well, 3, 20).unwrap().end, 1);
    }
}
