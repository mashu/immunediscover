//! Finding database alleles in reads, unchanged or with a few differences.
//!
//! The flanks of an allele are learned from the reads that show it
//! ([`super`]). Which reads those are is decided here.
//!
//! * A read **holds an allele unchanged** when the allele is a part of
//!   it. An occurrence that lies inside the occurrence of a longer
//!   allele in the same read does not count: at one place of a read the
//!   longest allele is what the read shows.
//! * A read **is near** the allele that can be turned into a part of it
//!   with the fewest differences, if that number is within the tolerance
//!   of the allele. Every allele has its own tolerance; with tolerance 0
//!   it is found unchanged or not at all. Alleles that are equally near
//!   are all reported.
//! * For alleles that are *watched*, every place of a read that is
//!   exactly one difference from the allele is reported as well
//!   ([`Locator::neighbours`]). These places are no occurrences. They
//!   tell whether the few reads that hold a short allele unchanged are
//!   reads of another sequence with a sequencing error.
//!
//! The search for differences is seeded: an allele cut into
//! `tolerance + 1` pieces cannot be within `tolerance` differences of a
//! read without one piece lying in it unchanged. The pieces of all
//! alleles are looked for in one pass, and only the places they point to
//! are verified, with a banded alignment. An allele of which few pieces
//! were found is far from the read, by as many differences as pieces are
//! missing; alleles are therefore verified with most pieces first, and
//! those that cannot be as near as the nearest found so far are left out.
//! A base of an allele that was not read (`N`) is no difference, and lies
//! in no read: a piece with one is not looked for and not missed, and the
//! allele is cut into as many more pieces.
//!
//! Most reads are near an allele that needs nothing from them, because
//! reads hold it unchanged. The caller says which alleles it wants
//! ([`Locator::nearest`]); a read that is nearer to another allele than
//! it can be to any of those is recognised before anything is aligned,
//! by laying that allele on the read without gaps and counting.

use std::collections::HashMap;

use crate::align::{place_near_diagonal, Placement};
use crate::error::Result;
use crate::seq::dna::UNREAD;
use crate::seq::search::PatternSet;

/// A sequence found in a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Located {
    /// Index of the sequence in the set given to [`Locator::new`].
    pub target: usize,
    /// 0-based position of the first read base of the match.
    pub start: usize,
    /// 0-based position one past the last read base of the match.
    pub end: usize,
    pub distance: usize,
}

/// Searches reads for a fixed set of sequences.
pub struct Locator<'a> {
    targets: &'a [String],
    exact: PatternSet,
    near: Option<Seeds>,
    neighbours: Option<Seeds>,
}

/// What a thread keeps from one read to the next, so that nothing is
/// allocated per read.
#[derive(Debug, Default)]
pub struct Scratch {
    near: Work,
    neighbours: Work,
}

/// A piece of some targets: where it lies in each of them.
struct Owner {
    target: usize,
    /// Number of the piece among the pieces of the target.
    piece: usize,
    /// Position of the piece in the target.
    offset: usize,
}

/// Pieces of the targets and what they belong to.
struct Seeds {
    pieces: PatternSet,
    owners: Vec<Vec<Owner>>,
    /// The most differences of every target (0 for targets without
    /// pieces).
    tolerance: Vec<usize>,
    /// The pieces of every target that are looked for: every difference
    /// of a read spoils one of them at most.
    looked_for: Vec<usize>,
    /// Words of [`Work::pieces`] that hold the pieces of one target.
    words: usize,
}

/// The pieces found in one read.
#[derive(Debug, Default)]
struct Work {
    /// One bit for every piece of every target: whether it lies in the
    /// read. Valid for the targets whose `stamp` is `read`.
    pieces: Vec<u64>,
    stamp: Vec<u32>,
    read: u32,
    /// The targets of which a piece lies in the read.
    touched: Vec<usize>,
    /// Target and diagonal (read position minus position in the target)
    /// of every piece found.
    hits: Vec<(usize, i64)>,
    /// The targets of which pieces lie in the read with the number of
    /// differences each has at least, those that may be nearest first.
    candidates: Vec<(usize, usize)>,
    /// The diagonals of the target at hand, ascending.
    diagonals: Vec<i64>,
}

impl Work {
    /// Where the pieces say `target` starts in the read.
    fn diagonals_of(&mut self, target: usize) {
        self.diagonals.clear();
        self.diagonals.extend(
            self.hits
                .iter()
                .filter(|hit| hit.0 == target)
                .map(|hit| hit.1),
        );
        self.diagonals.sort_unstable();
        self.diagonals.dedup();
    }
}

/// Whether `pattern`, laid on `text` at `diagonal` without a gap, differs
/// from it in at most `most` bases. A base of the pattern that hangs over
/// an end of the text is a difference.
fn fits_without_gaps(pattern: &[u8], text: &[u8], diagonal: i64, most: usize) -> bool {
    let (length, text_length) = (pattern.len() as i64, text.len() as i64);
    // The part of the pattern that lies on the text.
    let from = (-diagonal).clamp(0, length);
    let to = (text_length - diagonal).clamp(from, length);
    let mut differences = (length - (to - from)) as usize;
    if differences > most {
        return false;
    }
    if from == to {
        // Beside the text altogether.
        return true;
    }
    let on_text = &text[(from + diagonal) as usize..(to + diagonal) as usize];
    for (a, b) in pattern[from as usize..to as usize].iter().zip(on_text) {
        differences += usize::from(a != b);
        if differences > most {
            return false;
        }
    }
    true
}

/// Which of two placements of the same sequence is reported: the one
/// with fewer differences, then the one whose length is nearer to that of
/// the sequence, then the one that ends first.
fn placement_key(placement: &Placement, length: usize) -> (usize, usize, usize) {
    (
        placement.distance,
        (placement.end - placement.start).abs_diff(length),
        placement.end,
    )
}

/// The best placement of `pattern` in `text` with at most `limit`
/// differences that contains one of `diagonals` (ascending). `at_least`
/// is a number of differences the pattern is known to have at least.
///
/// The band is as narrow as the differences found need it, not as wide
/// as `limit` allows: an alignment with `d` differences that contains a
/// diagonal stays within `d` diagonals of it. So `d` is tried from
/// `at_least` upwards, doubling, and the first band in which the pattern
/// fits holds its best placement.
fn place(
    pattern: &[u8],
    text: &[u8],
    diagonals: &[i64],
    at_least: usize,
    limit: usize,
) -> Option<Placement> {
    let mut within = at_least.max(1).min(limit);
    loop {
        let mut best: Option<Placement> = None;
        let mut next = 0;
        while next < diagonals.len() {
            // Diagonals whose bands touch are verified in one band.
            let low = diagonals[next];
            let mut high = low;
            next += 1;
            while next < diagonals.len() && diagonals[next] - high <= 2 * within as i64 + 1 {
                high = diagonals[next];
                next += 1;
            }
            let spread = (high - low) as usize;
            let placed = place_near_diagonal(
                pattern,
                text,
                low + (spread / 2) as i64,
                within + spread.div_ceil(2),
                within,
            );
            if let Some(placed) = placed {
                let better = best.is_none_or(|held| {
                    placement_key(&placed, pattern.len()) < placement_key(&held, pattern.len())
                });
                if better {
                    best = Some(placed);
                }
            }
        }
        if best.is_some() || within >= limit {
            return best;
        }
        within = (2 * within + 1).min(limit);
    }
}

/// Fewest bases of a piece of a target that is cut into more pieces
/// because of its unread bases. Chosen: shorter ones lie in every read.
const SHORTEST_PIECE: usize = 6;

/// The pieces of `target` in which every base was read, `(number, start,
/// end)`: `wanted` of them, or as many as there are when the target is cut
/// no finer than into pieces of [`SHORTEST_PIECE`] bases. Without unread
/// bases these are `wanted` pieces of equal length.
fn pieces_read(target: &[u8], wanted: usize) -> Vec<(usize, usize, usize)> {
    let most = wanted.max(target.len() / SHORTEST_PIECE);
    let mut cut_into = wanted;
    loop {
        let read: Vec<(usize, usize, usize)> = (0..cut_into)
            .map(|piece| {
                let at = |piece: usize| piece * target.len() / cut_into;
                (piece, at(piece), at(piece + 1))
            })
            .filter(|&(_, from, to)| !target[from..to].contains(&UNREAD))
            .collect();
        if read.len() >= wanted || cut_into == most {
            return read;
        }
        cut_into = (cut_into + wanted - read.len()).min(most);
    }
}

impl Seeds {
    /// Seeds of the targets with a `tolerance` above 0.
    fn new(targets: &[String], tolerance: &[usize]) -> Result<Option<Self>> {
        let mut index: HashMap<&[u8], usize> = HashMap::new();
        let mut pieces: Vec<&[u8]> = Vec::new();
        let mut owners: Vec<Vec<Owner>> = Vec::new();
        let mut effective = vec![0; targets.len()];
        let mut looked_for = vec![0; targets.len()];
        let mut most_pieces = 1;
        for (target, sequence) in targets.iter().enumerate() {
            let bytes = sequence.as_bytes();
            // No more pieces than bases: every piece holds one at least.
            let most = tolerance[target].min(bytes.len().saturating_sub(1));
            if most == 0 {
                continue;
            }
            effective[target] = most;
            let read = pieces_read(bytes, most + 1);
            looked_for[target] = read.len();
            for (piece, from, to) in read {
                most_pieces = most_pieces.max(piece + 1);
                let part = &bytes[from..to];
                let slot = *index.entry(part).or_insert_with(|| {
                    pieces.push(part);
                    owners.push(Vec::new());
                    pieces.len() - 1
                });
                owners[slot].push(Owner {
                    target,
                    piece,
                    offset: from,
                });
            }
        }
        if pieces.is_empty() {
            return Ok(None);
        }
        Ok(Some(Seeds {
            pieces: PatternSet::new(pieces)?,
            owners,
            tolerance: effective,
            looked_for,
            words: most_pieces.div_ceil(64),
        }))
    }

    /// Note in `work` the pieces that lie in `read`, and the targets
    /// they belong to: those that may be nearest first.
    fn scan(&self, read: &[u8], work: &mut Work) {
        let (targets, words) = (self.tolerance.len(), self.words);
        if work.stamp.len() != targets || work.pieces.len() != targets * words {
            work.stamp = vec![0; targets];
            work.pieces = vec![0; targets * words];
            work.read = 0;
        }
        work.read = work.read.wrapping_add(1);
        if work.read == 0 {
            // Every number was used once: start again.
            work.stamp.fill(0);
            work.read = 1;
        }
        work.touched.clear();
        work.hits.clear();
        self.pieces.each_occurrence(read, |pattern, start, _| {
            for owner in &self.owners[pattern] {
                let target = owner.target;
                if work.stamp[target] != work.read {
                    work.stamp[target] = work.read;
                    work.pieces[target * words..(target + 1) * words].fill(0);
                    work.touched.push(target);
                }
                work.pieces[target * words + owner.piece / 64] |= 1 << (owner.piece % 64);
                work.hits.push((target, start as i64 - owner.offset as i64));
            }
        });
        work.candidates.clear();
        for &target in &work.touched {
            let found: u32 = work.pieces[target * words..(target + 1) * words]
                .iter()
                .map(|word| word.count_ones())
                .sum();
            // Every difference spoils one piece at most.
            work.candidates
                .push((self.looked_for[target] - found as usize, target));
        }
        work.candidates.sort_unstable();
    }

    /// Those of the targets nearest to `read`, each within its
    /// tolerance, that are `wanted` (all, without `wanted`).
    fn nearest(
        &self,
        targets: &[String],
        read: &str,
        wanted: Option<&[bool]>,
        work: &mut Work,
    ) -> Vec<Located> {
        let text = read.as_bytes();
        self.scan(text, work);
        let is_wanted = |target: usize| wanted.is_none_or(|wanted| wanted[target]);
        // No wanted target is nearer than this.
        let floor = work
            .candidates
            .iter()
            .find(|candidate| is_wanted(candidate.1))
            .map(|candidate| candidate.0);
        let Some(floor) = floor else {
            return Vec::new();
        };
        // Is the read nearer to another target for certain? Then it is
        // no read of a wanted one, and nothing is aligned.
        for at in 0..work.candidates.len() {
            let (at_least, target) = work.candidates[at];
            if at_least >= floor {
                break;
            }
            let most = self.tolerance[target].min(floor - 1);
            work.diagonals_of(target);
            let pattern = targets[target].as_bytes();
            if work
                .diagonals
                .iter()
                .any(|&diagonal| fits_without_gaps(pattern, text, diagonal, most))
            {
                return Vec::new();
            }
        }

        let mut fewest = usize::MAX;
        let mut found: Vec<Located> = Vec::new();
        for at in 0..work.candidates.len() {
            let (at_least, target) = work.candidates[at];
            if at_least > fewest {
                // The candidates come in the order of `at_least`.
                break;
            }
            if at_least == fewest && !is_wanted(target) {
                // As near as the nearest at best: it changes nothing.
                continue;
            }
            let limit = self.tolerance[target].min(fewest);
            work.diagonals_of(target);
            let pattern = targets[target].as_bytes();
            let Some(placed) = place(pattern, text, &work.diagonals, at_least, limit) else {
                continue;
            };
            if placed.distance < fewest {
                fewest = placed.distance;
                found.clear();
                if fewest < floor {
                    return Vec::new();
                }
            }
            if is_wanted(target) {
                found.push(Located {
                    target,
                    start: placed.start,
                    end: placed.end,
                    distance: placed.distance,
                });
            }
        }
        found.sort_by_key(|located| located.target);
        found
    }

    /// Every place of `read` that is exactly one difference from a
    /// target.
    fn one_difference(&self, targets: &[String], read: &str, work: &mut Work) -> Vec<Located> {
        let text = read.as_bytes();
        self.scan(text, work);
        let mut found: Vec<Located> = Vec::new();
        for at in 0..work.candidates.len() {
            let target = work.candidates[at].1;
            work.diagonals_of(target);
            for &diagonal in &work.diagonals {
                let placed = place_near_diagonal(targets[target].as_bytes(), text, diagonal, 1, 1);
                let Some(placed) = placed else { continue };
                let located = Located {
                    target,
                    start: placed.start,
                    end: placed.end,
                    distance: placed.distance,
                };
                if placed.distance == 1 && !found.contains(&located) {
                    found.push(located);
                }
            }
        }
        found.sort_by_key(|located| (located.target, located.start, located.end));
        found
    }
}

/// Of the unchanged occurrences in one read, those that do not lie
/// inside the occurrence of a longer target.
fn outermost(mut occurrences: Vec<Located>) -> Vec<Located> {
    let all = occurrences.clone();
    occurrences.retain(|inner| {
        !all.iter().any(|outer| {
            outer.start <= inner.start
                && inner.end <= outer.end
                && outer.end - outer.start > inner.end - inner.start
        })
    });
    occurrences
}

impl<'a> Locator<'a> {
    /// `tolerance[t]` is the largest number of differences at which a
    /// read still counts for target `t`. For the targets with
    /// `watched[t]`, [`Locator::neighbours`] reports the places one
    /// difference away.
    pub fn new(targets: &'a [String], tolerance: &[usize], watched: &[bool]) -> Result<Self> {
        let watching: Vec<usize> = watched.iter().map(|&w| usize::from(w)).collect();
        Ok(Locator {
            targets,
            exact: PatternSet::new(targets.iter().map(|t| t.as_bytes()))?,
            near: Seeds::new(targets, tolerance)?,
            neighbours: Seeds::new(targets, &watching)?,
        })
    }

    /// The targets `read` holds unchanged, in target order: of each the
    /// leftmost occurrence that does not lie inside the occurrence of a
    /// longer target.
    pub fn unchanged(&self, read: &str) -> Vec<Located> {
        let mut all: Vec<Located> = Vec::new();
        self.exact
            .each_occurrence(read.as_bytes(), |pattern, start, end| {
                all.push(Located {
                    target: pattern,
                    start,
                    end,
                    distance: 0,
                });
            });
        let mut found = outermost(all);
        found.sort_by_key(|located| (located.target, located.start));
        found.dedup_by_key(|located| located.target);
        found
    }

    /// Whether any target may differ from a read and still be near it.
    pub fn has_tolerance(&self) -> bool {
        self.near.is_some()
    }

    /// Those of the targets nearest to `read`, each within its
    /// tolerance, that are `wanted`. Nothing if a target that is not
    /// wanted is nearer than all of them.
    pub fn nearest(&self, read: &str, wanted: &[bool], scratch: &mut Scratch) -> Vec<Located> {
        match &self.near {
            Some(seeds) => seeds.nearest(self.targets, read, Some(wanted), &mut scratch.near),
            None => Vec::new(),
        }
    }

    /// The targets a read shows: those it holds unchanged, or, if there
    /// is none, the nearest target(s) within their tolerance.
    pub fn locate(&self, read: &str) -> Vec<Located> {
        let unchanged = self.unchanged(read);
        match &self.near {
            Some(seeds) if unchanged.is_empty() => {
                seeds.nearest(self.targets, read, None, &mut Work::default())
            }
            _ => unchanged,
        }
    }

    /// The places of `read` that are exactly one difference from a
    /// watched target and hold no watched target unchanged.
    pub fn neighbours(
        &self,
        read: &str,
        unchanged: &[Located],
        scratch: &mut Scratch,
    ) -> Vec<Located> {
        let Some(seeds) = &self.neighbours else {
            return Vec::new();
        };
        let mut found = seeds.one_difference(self.targets, read, &mut scratch.neighbours);
        // A place next to an unchanged occurrence is that occurrence read
        // with a shift, not another sequence.
        found.retain(|near| {
            !unchanged.iter().any(|exact| {
                exact.target == near.target && exact.start < near.end && near.start < exact.end
            })
        });
        found
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::distance::levenshtein;

    fn targets() -> Vec<String> {
        vec![
            "GATTACAGATTACACC".to_string(), // A*01
            "GATTACAGATTAGACC".to_string(), // A*02, one base from A*01
            "TTGCATGCATGCAAGG".to_string(), // B*01
        ]
    }

    fn hits(max_distance: usize, read: &str) -> Vec<(usize, usize, usize, usize)> {
        let targets = targets();
        Locator::new(&targets, &[max_distance; 3], &[false; 3])
            .unwrap()
            .locate(read)
            .into_iter()
            .map(|l| (l.target, l.start, l.end, l.distance))
            .collect()
    }

    #[test]
    fn exact_matches_need_no_tolerance_and_take_precedence() {
        let read = "AAAGATTACAGATTAGACCTTT";
        assert_eq!(hits(0, read), [(1, 3, 19, 0)]);
        // A*01 is one base away, but the read has an exact allele.
        assert_eq!(hits(2, read), [(1, 3, 19, 0)]);
    }

    #[test]
    fn without_an_exact_match_the_nearest_allele_is_taken() {
        // A*01 with one substitution (position 5 of the allele): distance 1
        // to A*01, distance 2 to A*02.
        let read = "AAAGATTAGAGATTACACCTTT";
        assert_eq!(hits(0, read), []);
        assert_eq!(hits(1, read), [(0, 3, 19, 1)]);
        assert_eq!(hits(3, read), [(0, 3, 19, 1)]);
    }

    #[test]
    fn equally_near_alleles_are_all_reported() {
        // Differs from both A alleles at their distinguishing base.
        let read = "AAAGATTACAGATTATACCTTT";
        assert_eq!(hits(1, read), [(0, 3, 19, 1), (1, 3, 19, 1)]);
    }

    #[test]
    fn indels_move_the_boundaries_not_the_flanks() {
        // B*01 with one base deleted: the match is 15 bases long and the
        // context starts right after it.
        let read = "CCCCTTGCATGATGCAAGGAAAA";
        assert_eq!(hits(1, read), [(2, 4, 19, 1)]);
        // Too far from everything.
        assert_eq!(hits(2, "ACGTACGTACGTACGTACGTACGT"), []);
    }

    #[test]
    fn every_allele_has_its_own_tolerance() {
        let targets = targets();
        // A*01 may differ in two bases, A*02 in none, B*01 in one.
        let locator = Locator::new(&targets, &[2, 0, 1], &[false; 3]).unwrap();
        let found = |read: &str| -> Vec<(usize, usize)> {
            locator
                .locate(read)
                .into_iter()
                .map(|l| (l.target, l.distance))
                .collect()
        };
        // One base from both A alleles: only A*01 may differ.
        assert_eq!(found("AAAGATTACAGATTATACCTTT"), [(0, 1)]);
        // Two bases from B*01: beyond its tolerance.
        assert_eq!(found("CCCCTTGCATGATGCAAGCAAAA"), []);
        // Two bases from A*01 (one from A*02, which may not differ).
        assert_eq!(found("AAAGATTACAGATTAGATCTTT"), [(0, 2)]);
    }

    #[test]
    fn only_the_wanted_alleles_are_reported_and_only_if_none_is_nearer() {
        let targets = targets();
        let locator = Locator::new(&targets, &[3; 3], &[false; 3]).unwrap();
        let mut scratch = Scratch::default();
        let mut found = |read: &str, wanted: [bool; 3]| -> Vec<(usize, usize)> {
            locator
                .nearest(read, &wanted, &mut scratch)
                .into_iter()
                .map(|l| (l.target, l.distance))
                .collect()
        };
        // One base from A*01, two from A*02.
        let read = "AAAGATTAGAGATTACACCTTT";
        assert_eq!(found(read, [true, true, true]), [(0, 1)]);
        assert_eq!(found(read, [true, false, false]), [(0, 1)]);
        // A*02 is within its tolerance, but the read is a read of A*01.
        assert_eq!(found(read, [false, true, false]), []);
        assert_eq!(found(read, [false, false, true]), []);
        // Equally near: each is reported if it is wanted.
        let read = "AAAGATTACAGATTATACCTTT";
        assert_eq!(found(read, [false, true, false]), [(1, 1)]);
        assert_eq!(found(read, [true, true, false]), [(0, 1), (1, 1)]);
        // The nearer allele has a base too many in the read: it is found
        // by alignment, and the other is still not reported.
        let read = "AAAGATTACAGGATTACACCTTT";
        assert_eq!(found(read, [true, false, false]), [(0, 1)]);
        assert_eq!(found(read, [false, true, false]), []);
    }

    #[test]
    fn an_allele_inside_a_longer_one_is_not_an_occurrence() {
        let targets = vec![
            "GATTACAGATTACACC".to_string(),
            "TTACAGATTA".to_string(), // a part of the first
            "CCCCGGGG".to_string(),
        ];
        let locator = Locator::new(&targets, &[0; 3], &[false; 3]).unwrap();
        let found = |read: &str| -> Vec<(usize, usize, usize)> {
            locator
                .locate(read)
                .into_iter()
                .map(|l| (l.target, l.start, l.end))
                .collect()
        };
        assert_eq!(found("AAGATTACAGATTACACCAA"), [(0, 2, 18)]);
        // By itself, and beside the longer one, it is one.
        assert_eq!(found("AATTACAGATTAAA"), [(1, 2, 12)]);
        assert_eq!(
            found("AAGATTACAGATTACACCAATTACAGATTAAACCCCGGGG"),
            [(0, 2, 18), (1, 20, 30), (2, 32, 40)]
        );
    }

    #[test]
    fn places_one_difference_from_a_watched_allele_are_found() {
        let targets = targets();
        let locator = Locator::new(&targets, &[0; 3], &[false, false, true]).unwrap();
        let mut scratch = Scratch::default();
        let mut near = |read: &str| -> Vec<(usize, usize, usize)> {
            let unchanged = locator.unchanged(read);
            locator
                .neighbours(read, &unchanged, &mut scratch)
                .into_iter()
                .map(|l| (l.target, l.start, l.end))
                .collect()
        };
        // B*01 with one base changed, with one missing, with one added.
        assert_eq!(near("CCCCTTGCATGCTTGCAAGGAAAA"), [(2, 4, 20)]);
        assert_eq!(near("CCCCTTGCATGATGCAAGGAAAA"), [(2, 4, 19)]);
        assert_eq!(near("CCCCTTGCATGCCATGCAAGGAAAA"), [(2, 4, 21)]);
        // Unchanged, two differences, or an allele that is not watched.
        assert_eq!(near("CCCCTTGCATGCATGCAAGGAAAA"), []);
        assert_eq!(near("CCCCTTGCTTGCTTGCAAGGAAAA"), []);
        assert_eq!(near("AAAGATTAGAGATTACACCTTT"), []);
    }

    /// A read can hold a gene twice, or a gene and one like it. The one with
    /// fewer differences is reported, whether it comes first or last.
    #[test]
    fn of_two_places_far_apart_the_nearer_one_is_kept() {
        let pattern = b"GATTACAGATTACACC";
        // Three and two bases differ.
        let (farther, nearer) = ("GATCACAGTTTACGCC", "GATCACAGATTACGCC");
        let between = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        for (first, second, at) in [(farther, nearer, 46), (nearer, farther, 0)] {
            let text = format!("{first}{between}{second}");
            let placed = place(pattern, text.as_bytes(), &[0, 46], 1, 3).unwrap();
            assert_eq!((placed.start, placed.distance), (at, 2));
        }
    }

    #[test]
    fn laying_a_sequence_on_a_read_counts_what_hangs_over() {
        let fits = |diagonal: i64, most: usize| {
            fits_without_gaps(b"GATTACA", b"CCGATGACACC", diagonal, most)
        };
        assert!(fits(2, 1) && !fits(2, 0));
        // Two bases before the read, three behind it.
        assert!(fits_without_gaps(b"GATTACA", b"TTACACC", -2, 2));
        assert!(!fits_without_gaps(b"GATTACA", b"TTACACC", -2, 1));
        assert!(fits_without_gaps(b"GATTACA", b"CCGATT", 2, 3));
        assert!(!fits_without_gaps(b"GATTACA", b"CCGATT", 2, 2));
        // Beside the read altogether.
        assert!(fits_without_gaps(b"GATTACA", b"CC", 40, 7));
        assert!(!fits_without_gaps(b"GATTACA", b"CC", -40, 6));
    }

    #[test]
    fn a_target_with_unread_bases_is_cut_into_as_many_pieces_without_them() {
        let read = |target: &str, wanted| -> Vec<(usize, usize)> {
            (pieces_read(target.as_bytes(), wanted).into_iter())
                .map(|(_, from, to)| (from, to))
                .collect()
        };
        let whole = "ACGTTGCAACGTTGCAACGTTGCA";
        assert_eq!(read(whole, 2), [(0, 12), (12, 24)]);
        let one = format!("{}N{}", &whole[..5], &whole[6..]);
        assert_eq!(read(&one, 2), [(8, 16), (16, 24)]);
        // No finer than into pieces of six bases.
        assert_eq!(read(&one, 4), [(6, 12), (12, 18), (18, 24)]);
        assert_eq!(read(&"N".repeat(24), 2), []);
    }

    /// The fewest differences between `pattern` and any part of `text`,
    /// from the whole table. An unread base of `pattern` is none.
    fn least_differences(pattern: &[u8], text: &[u8]) -> usize {
        // row[j]: `pattern[..i]` against the nearest part that ends at j.
        let mut row = vec![0usize; text.len() + 1];
        for i in 1..=pattern.len() {
            let mut diagonal = row[0];
            row[0] = i;
            for j in 1..=text.len() {
                let differs = pattern[i - 1] != text[j - 1] && pattern[i - 1] != UNREAD;
                let pair = diagonal + usize::from(differs);
                diagonal = row[j];
                row[j] = pair.min(row[j] + 1).min(row[j - 1] + 1);
            }
        }
        row.into_iter().min().unwrap_or(0)
    }

    /// The nearest alleles as the definition gives them.
    fn by_definition(targets: &[String], tolerance: &[usize], read: &str) -> Vec<(usize, usize)> {
        let mut nearest: Vec<(usize, usize)> = targets
            .iter()
            .enumerate()
            .map(|(target, sequence)| {
                (
                    target,
                    least_differences(sequence.as_bytes(), read.as_bytes()),
                )
            })
            .filter(|&(target, least)| least <= tolerance[target])
            .collect();
        let fewest = nearest.iter().map(|n| n.1).min().unwrap_or(0);
        nearest.retain(|n| n.1 == fewest);
        nearest
    }

    #[test]
    fn the_nearest_alleles_are_those_of_the_definition() {
        // Alleles of forty bases in two families, of which some have a
        // base that was not read, and reads made of them with up to four
        // changes of every kind.
        let mut state = 99u64;
        let mut next = move |bound: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % bound
        };
        let random = |length: usize, next: &mut dyn FnMut(u64) -> u64| -> Vec<u8> {
            (0..length).map(|_| b"ACGT"[next(4) as usize]).collect()
        };
        let mut targets: Vec<String> = Vec::new();
        for _ in 0..2 {
            let founder = random(40, &mut next);
            for member in 0..4 {
                let mut sequence = founder.clone();
                for _ in 0..member {
                    let at = next(40) as usize;
                    sequence[at] = b"ACGT"[next(4) as usize];
                }
                if member == 2 {
                    sequence[next(40) as usize] = UNREAD;
                }
                targets.push(String::from_utf8(sequence).unwrap());
            }
        }
        targets.dedup();
        let tolerance: Vec<usize> = (0..targets.len()).map(|t| 2 + t % 3).collect();
        let locator = Locator::new(&targets, &tolerance, &vec![false; targets.len()]).unwrap();
        let mut scratch = Scratch::default();
        for case in 0..300 {
            let mut inner = targets[next(targets.len() as u64) as usize]
                .clone()
                .into_bytes();
            for _ in 0..next(5) {
                let at = next(inner.len() as u64) as usize;
                match next(3) {
                    0 => inner[at] = b"ACGT"[next(4) as usize],
                    1 => inner.insert(at, b"ACGT"[next(4) as usize]),
                    _ => {
                        inner.remove(at);
                    }
                }
            }
            for base in inner.iter_mut().filter(|base| **base == UNREAD) {
                *base = b"ACGT"[next(4) as usize];
            }
            let mut read = random(6, &mut next);
            read.extend(inner);
            read.extend(random(6, &mut next));
            let read = String::from_utf8(read).unwrap();
            let expected = by_definition(&targets, &tolerance, &read);
            let all = vec![true; targets.len()];
            let located = locator.nearest(&read, &all, &mut scratch);
            let found: Vec<(usize, usize)> =
                located.iter().map(|l| (l.target, l.distance)).collect();
            assert_eq!(found, expected, "case {case}: {read}");
            // The match is where the distance says it is.
            for located in &located {
                let target = targets[located.target].as_bytes();
                let place = &read.as_bytes()[located.start..located.end];
                match target.contains(&UNREAD) {
                    true => assert_eq!(least_differences(target, place), located.distance),
                    false => assert_eq!(levenshtein(target, place), located.distance),
                }
            }
            // Asked for some alleles only, the answer is the same for them
            // or nothing at all.
            let wanted: Vec<bool> = (0..targets.len()).map(|t| (t + case) % 3 == 0).collect();
            let some: Vec<(usize, usize)> = locator
                .nearest(&read, &wanted, &mut scratch)
                .into_iter()
                .map(|l| (l.target, l.distance))
                .collect();
            let expected: Vec<(usize, usize)> = expected
                .into_iter()
                .filter(|(target, _)| wanted[*target])
                .collect();
            assert_eq!(some, expected, "case {case}, some alleles: {read}");
        }
    }
}
