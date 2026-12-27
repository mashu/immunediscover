//! The sequence an observation could be a copy of.
//!
//! Errors and chimeras are copies of something more abundant in the same
//! reaction. For every observation the more abundant sequences of the same
//! gene in the same well are examined: the nearest one becomes its
//! *parent*, and a sequence that starts like one of them and ends like
//! another is flagged as a join of two.
//!
//! A parent is a description, not a verdict: of two alleles of a donor
//! one difference apart, the one that drew fewer reads has the other as
//! its parent. Whether the reads of the parent can account for a sequence
//! is asked where the evidence is made
//! ([`artifact_rate`](super::artifact_rate)), of every sequence examined
//! here (`sources`): the nearest one need not be the one whose reads
//! account for it.

use std::collections::HashMap;

use super::{Join, Kind, Observation, Source};
use crate::distance::{hamming, levenshtein_within};

/// More abundant sequences examined per observation, most abundant first.
/// Chosen: a donor holds at most a handful of alleles of a gene (eight
/// covers a gene in four copies twice over), and what a sequence is a
/// copy of is among the abundant ones; the limit keeps a well with
/// thousands of sequences of a gene from costing their square.
const MAX_PARENTS: usize = 8;
/// Distances above this are not told apart. Chosen: the relations named
/// go up to "4+ differences", so any limit from four on gives the same
/// result; nine leaves room to tell near from far in the developer
/// report.
pub const DISTANCE_LIMIT: usize = 9;

/// Differences between two sequences: substitutions when the lengths agree
/// ([`hamming`]), edit distance otherwise ([`levenshtein_within`]); a base
/// that was not read is no difference in either. Anything above
/// [`DISTANCE_LIMIT`] is reported as `DISTANCE_LIMIT + 1`.
pub fn distance(a: &str, b: &str) -> usize {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let far = DISTANCE_LIMIT + 1;
    let within = if a.len() == b.len() {
        hamming(a, b)
    } else {
        levenshtein_within(a, b, DISTANCE_LIMIT)
    };
    within.map_or(far, |differences| differences.min(far))
}

/// Bases two sequences share at their start.
fn shared_start(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

/// Bases two sequences share at their end.
fn shared_end(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(x, y)| x == y)
        .count()
}

/// Whether `sequence` is the start of `other` followed by the end of
/// `other`: the same sequence, or one with a stretch left out or
/// repeated.
fn is_start_and_end_of(sequence: &[u8], other: &[u8]) -> bool {
    shared_start(sequence, other) + shared_end(sequence, other) >= sequence.len()
}

/// Where `sequence` could be the start of `head` joined to the end of
/// `tail`, without being made of either of them alone:
/// `(last_of_head, first_of_tail)`, counted from 1 in `sequence`. The
/// bases up to `last_of_head` fit the head alone, the bases from
/// `first_of_tail` on fit the tail alone, and those between the two fit
/// both, so that the join lies somewhere among them. The fit is exact: a
/// base that is in neither of the two at its place rules the pair out.
///
/// The three need not be of one length: alleles of a gene differ in
/// length, and the join of two such alleles has the length of one of
/// them or of neither. A sequence that is one of the two with a stretch
/// left out or repeated is a copy of that one with an error, not a join.
pub fn join_of(sequence: &str, head: &str, tail: &str) -> Option<(usize, usize)> {
    let (s, h, t) = (sequence.as_bytes(), head.as_bytes(), tail.as_bytes());
    let (start, end) = (shared_start(s, h), shared_end(s, t));
    if start + end < s.len() || is_start_and_end_of(s, h) || is_start_and_end_of(s, t) {
        return None;
    }
    Some((s.len() - end, start + 1))
}

/// Fill in `parent`, `sources`, `join_of_two` and `join` for every
/// observation.
pub fn assign(observations: &mut [Observation]) {
    let mut groups: HashMap<(usize, &str), Vec<usize>> = HashMap::new();
    for (i, o) in observations.iter().enumerate() {
        groups.entry((o.well, o.gene.as_str())).or_default().push(i);
    }
    struct Found {
        observation: usize,
        parent: Option<(usize, usize)>,
        sources: Vec<Source>,
        join: Option<Join>,
    }
    let mut found: Vec<Found> = Vec::new();
    for members in groups.values_mut() {
        members.sort_by(|&a, &b| {
            (observations[b].count.cmp(&observations[a].count))
                .then_with(|| observations[a].sequence.cmp(&observations[b].sequence))
        });
        for (rank, &i) in members.iter().enumerate() {
            let o = &observations[i];
            let candidates: Vec<usize> = members[..rank]
                .iter()
                .copied()
                .filter(|&j| observations[j].count > o.count)
                .take(MAX_PARENTS)
                .collect();
            // The nearest candidate; among equally near ones the most abundant.
            let mut parent: Option<(usize, usize)> = None;
            let mut sources = Vec::with_capacity(candidates.len() + 1);
            for &j in &candidates {
                let d = distance(&o.sequence, &observations[j].sequence);
                if parent.is_none_or(|(_, best)| d < best) {
                    parent = Some((j, d));
                }
                sources.push(Source {
                    kind: Kind::at(d),
                    reads: observations[j].count,
                });
            }
            // The first pair that fits, the most abundant sequences first.
            let join = candidates.iter().find_map(|&head| {
                candidates.iter().find_map(|&tail| {
                    if head == tail {
                        return None;
                    }
                    join_of(
                        &o.sequence,
                        &observations[head].sequence,
                        &observations[tail].sequence,
                    )
                    .map(|(last_of_head, first_of_tail)| Join {
                        head,
                        tail,
                        last_of_head,
                        first_of_tail,
                    })
                })
            });
            if let Some(join) = &join {
                sources.push(Source {
                    kind: Kind::JoinOfTwo,
                    reads: observations[join.head]
                        .count
                        .min(observations[join.tail].count),
                });
            }
            found.push(Found {
                observation: i,
                parent,
                sources,
                join,
            });
        }
    }
    for f in found {
        let evidence = &mut observations[f.observation].evidence;
        evidence.parent = f.parent;
        evidence.sources = f.sources;
        evidence.join_of_two = f.join.is_some();
        evidence.join = f.join;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;

    #[test]
    fn distance_counts_substitutions_and_indels() {
        assert_eq!(distance("ACGTACGT", "ACGTACGT"), 0);
        assert_eq!(distance("ACGTACGT", "ACGAACGA"), 2);
        assert_eq!(distance("ACGTACGT", "ACGACGT"), 1);
        assert_eq!(
            distance(&"A".repeat(30), &"C".repeat(30)),
            DISTANCE_LIMIT + 1
        );
        assert_eq!(
            distance(&"A".repeat(30), &"A".repeat(5)),
            DISTANCE_LIMIT + 1
        );
        // A base that was not read is no difference, whether the lengths
        // agree or not: one rule for both.
        assert_eq!(distance("ACGTACGT", "ACGNACGT"), 0);
        assert_eq!(distance("ACGTACGT", "ACGNACGTA"), 1);
        // Ten bases lost are more than the limit; nine are counted.
        let long = "ACGT".repeat(6);
        assert_eq!(distance(&long, &long[..14]), DISTANCE_LIMIT + 1);
        assert_eq!(distance(&long, &long[..15]), 9);
    }

    /// An error of a sequence has fewer reads than it. Two alleles with the
    /// same number of reads are not each other's error, in whatever order.
    #[test]
    fn a_sequence_with_as_many_reads_is_no_source() {
        for reads in [[30, 30], [31, 30]] {
            let mut observations: Vec<Observation> = ["ACGTACGT", "ACGTACGA"]
                .iter()
                .zip(reads)
                .map(|(sequence, reads)| observation(1, "G1", sequence, reads))
                .collect();
            assign(&mut observations);
            let of_the_second = (reads[0] > reads[1]).then_some((0, 1));
            assert_eq!(observations[0].evidence.parent, None);
            assert_eq!(observations[1].evidence.parent, of_the_second);
        }
    }

    #[test]
    fn the_join_says_which_bases_fit_which_of_the_two() {
        // Head and tail differ at bases 2 and 7. The sequence has the
        // head's base 2 and the tail's base 7: bases 1 to 2 are the
        // head's, bases 7 to 8 the tail's, and 3 to 6 fit both.
        assert_eq!(join_of("ACAAAATA", "ACAAAAAA", "AAAAAATA"), Some((2, 7)));
        // Where the two differ at neighbouring bases the join is known
        // to the base.
        assert_eq!(join_of("AAAATTTT", "AAAAAAAA", "TTTTTTTT"), Some((4, 5)));
        // One base that is in neither rules the pair out.
        assert_eq!(join_of("ACAGAATA", "ACAAAAAA", "AAAAAATA"), None);
        // The other way round it is not this sequence.
        assert_eq!(join_of("ACAAAATA", "AAAAAATA", "ACAAAAAA"), None);
        // Neither of the two is a join of itself and the other.
        assert_eq!(join_of("ACAAAAAA", "ACAAAAAA", "AAAAAATA"), None);
        assert_eq!(join_of("AAAAAATA", "ACAAAAAA", "AAAAAATA"), None);
    }

    #[test]
    fn sequences_of_unequal_length_join_too() {
        // The tail lacks three bases of the head (GGG) and differs from
        // it in its second and its last base.
        let (head, tail) = ("ACAAAGGGAAAAAA", "AAAAAAAAAAT");
        // Joined before the three bases: the length of the tail.
        assert_eq!(join_of("ACAAAAAAAAT", head, tail), Some((2, 6)));
        // Joined after them: the length of the head.
        assert_eq!(join_of("ACAAAGGGAAAAAT", head, tail), Some((8, 14)));
        // The start of the tail and the end of the head.
        assert_eq!(join_of("AAAAAGGGAAAAAA", tail, head), Some((2, 6)));
        // A base that is in neither rules the pair out.
        assert_eq!(join_of("ACAAATAAAAT", head, tail), None);
        // The head without the three bases is a copy of the head with an
        // error, although it ends like the other sequence.
        let other = "AAAAAAAAAAA";
        assert_eq!(join_of("ACAAAAAAAAA", head, other), None);
        // So is the head cut short, and the head with a base twice.
        assert_eq!(join_of("ACAAAGGGAAA", head, other), None);
        assert_eq!(join_of("ACAAAGGGGAAAAAA", head, other), None);
    }

    #[test]
    fn parent_is_the_nearest_more_abundant_sequence_of_the_gene() {
        let mut observations = vec![
            observation(0, "A", "AAAAAAAA", 100),
            observation(0, "A", "TTTTAAAA", 80),
            observation(0, "A", "AAAAAAAT", 5), // one from the first
            observation(0, "A", "AAAATTTT", 3), // nearest to the third; not a join
            observation(0, "A", "AAAAAAAA", 0),
            observation(1, "A", "AAAAAAAT", 9), // alone in its donor
            observation(0, "B", "AAAAAAAT", 9), // alone in its gene
        ];
        observations[4].sequence = "TTTTAAAT".to_string(); // head of the second, tail of the third
        observations[4].count = 2;
        assign(&mut observations);
        let parent = |i: usize| observations[i].evidence.parent;
        assert_eq!(parent(0), None);
        assert_eq!(parent(1), Some((0, 4)));
        assert_eq!(parent(2), Some((0, 1)));
        assert_eq!(parent(3), Some((2, 3)));
        assert_eq!(parent(4), Some((1, 1)));
        assert!(observations[4].evidence.join_of_two);
        // It starts like the second sequence and ends like the third:
        // bases 1 to 4 are the second's alone, base 8 the third's alone.
        assert_eq!(
            observations[4].evidence.join,
            Some(Join {
                head: 1,
                tail: 2,
                last_of_head: 4,
                first_of_tail: 8,
            })
        );
        // What it could be a copy of: each of the four more abundant
        // sequences, and the two it is joined from, of which the rarer
        // one (80 and 5 reads) limits it.
        let source = |kind, reads| Source { kind, reads };
        assert_eq!(
            observations[4].evidence.sources,
            [
                source(Kind::Far, 100),
                source(Kind::OneDifference, 80),
                source(Kind::Far, 5),
                source(Kind::Far, 3),
                source(Kind::JoinOfTwo, 5),
            ]
        );
        assert_eq!(
            observations[2].evidence.sources,
            [source(Kind::OneDifference, 100), source(Kind::Far, 80)]
        );
        assert!(observations[0].evidence.sources.is_empty());
        assert_eq!(observations[3].evidence.join, None);
        assert!(!observations[3].evidence.join_of_two && !observations[2].evidence.join_of_two);
        assert_eq!((parent(5), parent(6)), (None, None));
    }
}
