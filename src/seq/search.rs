//! Exact multi-pattern search.
//!
//! [`PatternSet`] finds every pattern of a set in a text with a single
//! Aho-Corasick pass, which is what makes large databases practical. The
//! text is bytes: nothing is asked of it, and a place in it is counted
//! from 0 ([`Occurrence`]).
//!
//! One stretch of a text can hold several patterns: an allele that is a
//! part of a longer allele occurs wherever the longer one does. Such
//! occurrences are one place of the text ([`PatternSet::places`]): the
//! occurrence that lies inside no other, and those that lie inside it.
//! Which pattern the text shows at its places is answered by
//! [`PatternSet::outermost_occurrences`]: the longest. Whoever knows more
//! of the text than its letters says which it is of the patterns of a
//! place ([`PatternSet::occurrences_shown`]).

use aho_corasick::{AhoCorasick, MatchKind};

use crate::error::{Error, Result};

/// One pattern at one place of a text: the bytes `start..end`, counted
/// from 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Occurrence {
    /// Index of the pattern in the set.
    pub pattern: usize,
    /// The first byte of the pattern in the text.
    pub start: usize,
    /// One past its last byte.
    pub end: usize,
}

impl Occurrence {
    /// How many bytes it has.
    pub fn len(&self) -> usize {
        self.end - self.start
    }

    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }

    fn span(&self) -> (usize, usize) {
        (self.start, self.end)
    }

    /// Whether the two share a byte of the text.
    fn overlaps(&self, other: &Occurrence) -> bool {
        self.start < other.end && other.start < self.end
    }
}

/// The occurrences of the patterns in a text, place by place
/// ([`PatternSet::places`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Places {
    /// From left to right; of those that begin together the longest
    /// first, so that whatever holds an occurrence stands before it.
    occurrences: Vec<Occurrence>,
    /// Where every place begins in `occurrences`.
    firsts: Vec<usize>,
}

impl Places {
    /// Number of places.
    pub fn len(&self) -> usize {
        self.firsts.len()
    }

    pub fn is_empty(&self) -> bool {
        self.firsts.is_empty()
    }

    /// The places from left to right. Each is the occurrence that lies
    /// inside no other, followed by those that lie inside it: never
    /// empty.
    pub fn iter(&self) -> impl Iterator<Item = &[Occurrence]> + '_ {
        self.firsts.iter().enumerate().map(|(place, &first)| {
            let next = self
                .firsts
                .get(place + 1)
                .copied()
                .unwrap_or(self.occurrences.len());
            &self.occurrences[first..next]
        })
    }
}

/// What a text shows ([`PatternSet::outermost_occurrences`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Outermost {
    /// The patterns the text shows, each where it lies first, in the
    /// order of the patterns.
    pub occurrences: Vec<Occurrence>,
    /// `(shown, not shown)`: two patterns that overlap at a place of the
    /// text, neither inside the other, of which the first is what the
    /// text shows there. Every pair once, in the order of the patterns.
    pub overlapped: Vec<(usize, usize)>,
    /// The patterns that lie in the text, but only at places that show
    /// nothing, in the order of the patterns.
    pub not_shown: Vec<usize>,
}

/// A fixed set of non-empty patterns searched simultaneously.
#[derive(Debug)]
pub struct PatternSet {
    automaton: AhoCorasick,
    n_patterns: usize,
}

impl PatternSet {
    pub fn new<I, P>(patterns: I) -> Result<Self>
    where
        I: IntoIterator<Item = P>,
        P: AsRef<[u8]>,
    {
        let patterns: Vec<P> = patterns.into_iter().collect();
        if let Some(i) = patterns.iter().position(|p| p.as_ref().is_empty()) {
            return Err(Error::invalid(format!(
                "Sequence number {} is empty and cannot be searched for",
                i + 1
            )));
        }
        let automaton = AhoCorasick::builder()
            .match_kind(MatchKind::Standard)
            .build(&patterns)
            .map_err(|e| Error::invalid(format!("Cannot build search index: {e}")))?;
        Ok(PatternSet {
            automaton,
            n_patterns: patterns.len(),
        })
    }

    pub fn len(&self) -> usize {
        self.n_patterns
    }

    pub fn is_empty(&self) -> bool {
        self.n_patterns == 0
    }

    /// Call `found(pattern, start, end)` for every occurrence of every
    /// pattern in `text`, overlapping ones included, in order of their end
    /// position; `start..end` counts from 0.
    pub fn each_occurrence(&self, text: &[u8], mut found: impl FnMut(usize, usize, usize)) {
        for m in self.automaton.find_overlapping_iter(text) {
            found(m.pattern().as_usize(), m.start(), m.end());
        }
    }

    /// Every occurrence of every pattern in `text`, sorted into places.
    ///
    /// A place is a stretch of the text that one occurrence covers and
    /// no other occurrence reaches beyond on both sides: the occurrence
    /// that lies inside no other, with all those that lie inside it. (An
    /// occurrence inside two that overlap belongs to the later of them.)
    pub fn places(&self, text: &[u8]) -> Places {
        let mut occurrences: Vec<Occurrence> = Vec::new();
        self.each_occurrence(text, |pattern, start, end| {
            occurrences.push(Occurrence {
                pattern,
                start,
                end,
            })
        });
        // From left to right, and of those that start together the
        // longest first: whatever holds an occurrence comes before it.
        occurrences
            .sort_unstable_by(|a, b| (a.start, b.end, a.pattern).cmp(&(b.start, a.end, b.pattern)));
        let mut firsts = Vec::new();
        // The end of the place that is open: everything before starts no
        // later, so an occurrence that ends no later lies inside it.
        let mut reach = 0usize;
        for (index, occurrence) in occurrences.iter().enumerate() {
            if index == 0 || occurrence.end > reach {
                firsts.push(index);
                reach = occurrence.end;
            }
        }
        Places {
            occurrences,
            firsts,
        }
    }

    /// What `text` shows: the leftmost occurrence of every pattern at a
    /// place that no longer pattern takes, ordered by pattern index (i.e.
    /// database order).
    ///
    /// A stretch of a text is one thing, and the longest pattern there is
    /// what the text shows:
    ///
    /// * where an allele lies, every shorter allele that is a part of it
    ///   lies as well, and is not what was read;
    /// * two patterns that overlap, neither inside the other, are parts
    ///   of one longer sequence that the text holds. The text cannot be
    ///   both: the longer one is shown, of two equally long ones the one
    ///   that begins first. The pair is named in
    ///   [`Outermost::overlapped`], so that it can be said.
    ///
    /// A pattern that is not shown at one place still counts where the
    /// same text holds it at a place of its own. Patterns with the same
    /// letters occur at the same places and are all reported.
    pub fn outermost_occurrences(&self, text: &[u8]) -> Outermost {
        self.occurrences_shown(text, |_| Some(0))
    }

    /// As [`PatternSet::outermost_occurrences`], with `choose` to say
    /// which occurrence of a place is the one the text shows: it is given
    /// the occurrences of the place, the one that holds the others first,
    /// and hands back the number of one of them, or `None` where the place
    /// shows nothing.
    pub fn occurrences_shown(
        &self,
        text: &[u8],
        choose: impl Fn(&[Occurrence]) -> Option<usize>,
    ) -> Outermost {
        // Of every place the occurrence that is shown, and the patterns
        // with the same letters, which lie on the same bytes.
        let mut found: Vec<Occurrence> = Vec::new();
        let mut not_shown: Vec<usize> = Vec::new();
        for place in self.places(text).iter() {
            let shown = choose(place).and_then(|number| place.get(number));
            match shown.map(Occurrence::span) {
                Some(span) => {
                    let same = place.iter().filter(|occurrence| occurrence.span() == span);
                    found.extend(same.copied());
                }
                None => not_shown.extend(place.iter().map(|occurrence| occurrence.pattern)),
            }
        }
        // They come in the order of their places, which is not that of
        // where they begin when one inside another was chosen.
        found.sort_unstable_by_key(|occurrence| {
            (
                occurrence.start,
                std::cmp::Reverse(occurrence.end),
                occurrence.pattern,
            )
        });
        let mut overlapped: Vec<(usize, usize)> = Vec::new();
        // Of stretches that overlap, the longest; of equally long ones
        // the first. The longest are settled first, so that a stretch
        // gives way only to one that is itself shown.
        let crowded = found
            .windows(2)
            .any(|pair| pair[0].span() != pair[1].span() && pair[0].overlaps(&pair[1]));
        if crowded {
            let mut by_length: Vec<usize> = (0..found.len()).collect();
            by_length.sort_unstable_by_key(|&i| {
                (
                    std::cmp::Reverse(found[i].len()),
                    found[i].start,
                    found[i].pattern,
                )
            });
            let mut shown: Vec<usize> = Vec::new();
            let mut keep = vec![false; found.len()];
            for i in by_length {
                let this = found[i];
                let holder = shown
                    .iter()
                    .copied()
                    .find(|&k| found[k].span() != this.span() && found[k].overlaps(&this));
                match holder {
                    Some(k) => overlapped.push((found[k].pattern, this.pattern)),
                    None => {
                        keep[i] = true;
                        shown.push(i);
                    }
                }
            }
            let mut keep = keep.into_iter();
            found.retain(|_| keep.next().unwrap_or(true));
            overlapped.sort_unstable();
            overlapped.dedup();
        }
        // The leftmost of every pattern, in the order of the patterns.
        found.sort_unstable_by_key(|occurrence| (occurrence.pattern, occurrence.start));
        found.dedup_by_key(|occurrence| occurrence.pattern);
        not_shown.sort_unstable();
        not_shown.dedup();
        not_shown.retain(|pattern| {
            found
                .binary_search_by_key(pattern, |occurrence| occurrence.pattern)
                .is_err()
        });
        Outermost {
            occurrences: found,
            overlapped,
            not_shown,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `(pattern, start, end)` of what a text shows.
    fn outermost(patterns: &[&str], text: &str) -> Vec<(usize, usize, usize)> {
        PatternSet::new(patterns)
            .unwrap()
            .outermost_occurrences(text.as_bytes())
            .occurrences
            .into_iter()
            .map(|hit| (hit.pattern, hit.start, hit.end))
            .collect()
    }

    fn overlapped(patterns: &[&str], text: &str) -> Vec<(usize, usize)> {
        PatternSet::new(patterns)
            .unwrap()
            .outermost_occurrences(text.as_bytes())
            .overlapped
    }

    /// The places of a text, each as the texts of its occurrences.
    fn places<'a>(patterns: &[&'a str], text: &str) -> Vec<Vec<&'a str>> {
        PatternSet::new(patterns)
            .unwrap()
            .places(text.as_bytes())
            .iter()
            .map(|place| place.iter().map(|hit| patterns[hit.pattern]).collect())
            .collect()
    }

    #[test]
    fn a_place_is_an_occurrence_with_those_that_lie_inside_it() {
        let patterns = ["ACGTTGCA", "ACGTTG", "CGTTG", "GGG"];
        // The longest first, then what lies inside it from left to right.
        assert_eq!(
            places(&patterns, "TTACGTTGCATTGGG"),
            [vec!["ACGTTGCA", "ACGTTG", "CGTTG"], vec!["GGG"]]
        );
        // The text ends before the longest is complete.
        assert_eq!(places(&patterns, "TTACGTTGC"), [vec!["ACGTTG", "CGTTG"]]);
        assert!(places(&patterns, "TTTT").is_empty());
        assert!(places(&patterns, "").is_empty());
        // Two that overlap, neither inside the other, are two places.
        assert_eq!(
            places(&["ACGTAA", "TAACCG"], "ACGTAACCG"),
            [vec!["ACGTAA"], vec!["TAACCG"]]
        );
        // The same pattern at two places.
        let set = PatternSet::new(["ACG"]).unwrap();
        let found = set.places(b"ACGTACG");
        assert_eq!(found.len(), 2);
        let spans: Vec<(usize, usize)> = found
            .iter()
            .map(|place| (place[0].start, place[0].end))
            .collect();
        assert_eq!(spans, [(0, 3), (4, 7)]);
    }

    #[test]
    fn at_one_place_the_longest_pattern_is_found() {
        // The second pattern is the first without its last two letters,
        // the third lacks the first letter as well.
        let patterns = ["ACGTTGCA", "ACGTTG", "CGTTG"];
        assert_eq!(outermost(&patterns, "TTACGTTGCATT"), [(0, 2, 10)]);
        // The text ends before the longest is complete: the next longest.
        assert_eq!(outermost(&patterns, "TTACGTTGC"), [(1, 2, 8)]);
        assert_eq!(outermost(&patterns, "TTCGTTGC"), [(2, 2, 7)]);
        assert_eq!(outermost(&patterns, "TTTT"), []);
    }

    #[test]
    fn a_pattern_at_a_place_of_its_own_is_found_beside_a_longer_one() {
        let patterns = ["ACGTTGCA", "ACGTTG", "GGGCCC"];
        // The short pattern inside the long one, and once more after it.
        assert_eq!(
            outermost(&patterns, "ACGTTGCATTACGTTGTT"),
            [(0, 0, 8), (1, 10, 16)]
        );
        // Two patterns at different places.
        assert_eq!(
            outermost(&patterns, "GGGCCCTACGTTGCA"),
            [(0, 7, 15), (2, 0, 6)]
        );
        // A pattern at the start and at the end of a longer one.
        assert_eq!(outermost(&["CACGTCA", "CA"], "CACGTCA"), [(0, 0, 7)]);
        assert_eq!(
            outermost(&["CACGTCA", "CA"], "CACGTCACA"),
            [(0, 0, 7), (1, 7, 9)]
        );
    }

    /// Two patterns that overlap, neither inside the other, are parts of
    /// one sequence that the text holds: it shows one of them there.
    #[test]
    fn of_patterns_that_overlap_at_a_place_the_longest_is_shown() {
        // Equally long: the one that begins first.
        let pair = ["ACGTAA", "TAACCG"];
        assert_eq!(outermost(&pair, "ACGTAACCG"), [(0, 0, 6)]);
        assert_eq!(overlapped(&pair, "ACGTAACCG"), [(0, 1)]);
        // In whatever order they stand in the set.
        let turned = ["TAACCG", "ACGTAA"];
        assert_eq!(outermost(&turned, "ACGTAACCG"), [(1, 0, 6)]);
        assert_eq!(overlapped(&turned, "ACGTAACCG"), [(1, 0)]);
        // The longer one, also when it begins later.
        let longer = ["ACGTAA", "TAACCGG"];
        assert_eq!(outermost(&longer, "ACGTAACCGG"), [(1, 3, 10)]);
        assert_eq!(overlapped(&longer, "ACGTAACCGG"), [(1, 0)]);
        // The pattern that is not shown there counts at a place of its
        // own in the same text.
        assert_eq!(
            outermost(&pair, "ACGTAACCGTTTAACCG"),
            [(0, 0, 6), (1, 11, 17)]
        );
        assert_eq!(overlapped(&pair, "ACGTAACCGTTTAACCG"), [(0, 1)]);
        // Patterns that only touch do not overlap.
        assert_eq!(
            outermost(&["ACGT", "TTGG"], "ACGTTTGG"),
            [(0, 0, 4), (1, 4, 8)]
        );
        assert_eq!(overlapped(&["ACGT", "TTGG"], "ACGTTTGG"), []);
        // A pattern gives way only to one that is itself shown: the
        // second overlaps the first and is not shown, so the third,
        // which overlaps only the second, is.
        let chain = ["AAAACCCCGG", "CCGGTTTT", "TTTTAC"];
        assert_eq!(
            outermost(&chain, "AAAACCCCGGTTTTAC"),
            [(0, 0, 10), (2, 10, 16)]
        );
        assert_eq!(overlapped(&chain, "AAAACCCCGGTTTTAC"), [(0, 1)]);
        // Patterns with the same letters are one stretch, and both stay.
        assert_eq!(
            outermost(&["ACGTAA", "ACGTAA", "TAACCG"], "ACGTAACCG"),
            [(0, 0, 6), (1, 0, 6)]
        );
    }

    #[test]
    fn patterns_with_the_same_letters_are_found_together() {
        assert_eq!(
            outermost(&["ACGT", "ACGT", "CG"], "TTACGTACGT"),
            [(0, 2, 6), (1, 2, 6)]
        );
    }

    #[test]
    fn the_outermost_occurrences_agree_with_a_plain_search() {
        // Every pattern at every place, and whether a longer one holds it.
        let patterns = ["ACG", "CGT", "ACGT", "GTAC", "TACGTA", "A", "CGTACG"];
        let texts = ["ACGTACGTACG", "TTTACGTTTCGTAC", "GTACGTAGTAC", "A", ""];
        for text in texts {
            let mut every: Vec<(usize, usize, usize)> = Vec::new();
            for (number, pattern) in patterns.iter().enumerate() {
                for start in 0..text.len() {
                    if text[start..].starts_with(pattern) {
                        every.push((start, start + pattern.len(), number));
                    }
                }
            }
            // Not inside a longer one.
            let mut outer: Vec<(usize, usize, usize)> = every
                .iter()
                .copied()
                .filter(|&(start, end, _)| {
                    !every
                        .iter()
                        .any(|&(s, e, _)| s <= start && end <= e && e - s > end - start)
                })
                .collect();
            // Of those that overlap, the longest and then the first: one
            // after the other, each unless it overlaps one already shown.
            outer.sort_by_key(|&(start, end, pattern)| {
                (std::cmp::Reverse(end - start), start, pattern)
            });
            let mut shown: Vec<(usize, usize, usize)> = Vec::new();
            for (start, end, pattern) in outer {
                if !shown
                    .iter()
                    .any(|&(s, e, _)| (s, e) != (start, end) && s < end && start < e)
                {
                    shown.push((start, end, pattern));
                }
            }
            let mut expected: Vec<(usize, usize, usize)> = Vec::new();
            for (number, _) in patterns.iter().enumerate() {
                let leftmost = shown
                    .iter()
                    .filter(|&&(_, _, pattern)| pattern == number)
                    .map(|&(start, end, _)| (number, start, end))
                    .min();
                expected.extend(leftmost);
            }
            assert_eq!(outermost(&patterns, text), expected, "{text}");
            // Every occurrence is in one place, and every place begins
            // with the occurrence that holds the others.
            let found = PatternSet::new(patterns).unwrap().places(text.as_bytes());
            let mut in_places = 0;
            for place in found.iter() {
                in_places += place.len();
                for inner in place {
                    assert!(place[0].start <= inner.start && inner.end <= place[0].end);
                }
            }
            assert_eq!(in_places, every.len(), "{text}");
        }
    }

    /// The text is bytes: letters that are no bases, and bytes that are
    /// no letters, are places where no pattern lies.
    #[test]
    fn any_bytes_can_be_searched() {
        let set = PatternSet::new(["ACGT"]).unwrap();
        let text = "ACGéACGT\u{1F600}ACGT".as_bytes();
        let found = set.outermost_occurrences(text);
        assert_eq!(found.occurrences.len(), 1);
        assert_eq!(found.occurrences[0].start, 5);
        assert_eq!(set.places(&[0xFF, b'A', b'C', b'G', b'T', 0xC3]).len(), 1);
    }

    #[test]
    fn empty_patterns_are_rejected() {
        assert!(PatternSet::new(["A", ""]).is_err());
    }
}
