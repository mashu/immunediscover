//! Exact multi-pattern search.
//!
//! [`PatternSet`] finds every pattern of a set in a text with a single
//! Aho-Corasick pass, which is what makes large databases practical.
//!
//! One stretch of a text can hold several patterns: an allele that is a
//! part of a longer allele occurs wherever the longer one does, and two
//! alleles that are parts of one sequence, cut at different ends, both
//! lie where that sequence does. Which of them the text shows is
//! answered by [`PatternSet::outermost_occurrences`]: the longest. The
//! other functions report every pattern, whatever lies around it.

use aho_corasick::{AhoCorasick, MatchKind};

use crate::error::{Error, Result};

/// A leftmost occurrence of one pattern in a text.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Occurrence {
    /// Index of the pattern in the set.
    pub pattern: usize,
    /// 1-based position of the first matched character.
    pub start: usize,
    /// 1-based position of the last matched character.
    pub end: usize,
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

    /// Every occurrence of every pattern in `text`, overlapping ones
    /// included, in order of their end position.
    pub fn all_occurrences(&self, text: &str) -> Vec<Occurrence> {
        self.automaton
            .find_overlapping_iter(text)
            .map(|m| Occurrence {
                pattern: m.pattern().as_usize(),
                start: m.start() + 1,
                end: m.end(),
            })
            .collect()
    }

    /// Call `found(pattern, start, end)` for every occurrence of every
    /// pattern in `text`, overlapping ones included, in order of their end
    /// position; `start..end` counts from 0.
    pub fn each_occurrence(&self, text: &[u8], mut found: impl FnMut(usize, usize, usize)) {
        for m in self.automaton.find_overlapping_iter(text) {
            found(m.pattern().as_usize(), m.start(), m.end());
        }
    }

    /// Leftmost occurrence of every pattern present in `text`, ordered by
    /// pattern index (i.e. database order).
    pub fn first_occurrences(&self, text: &str) -> Vec<Occurrence> {
        let mut first: Vec<Option<(usize, usize)>> = vec![None; self.n_patterns];
        let mut hits = 0usize;
        for m in self.automaton.find_overlapping_iter(text) {
            let slot = &mut first[m.pattern().as_usize()];
            if slot.is_none_or(|(start, _)| m.start() < start) {
                hits += usize::from(slot.is_none());
                *slot = Some((m.start(), m.end()));
            }
        }
        let mut out = Vec::with_capacity(hits);
        for (pattern, slot) in first.into_iter().enumerate() {
            if let Some((start, end)) = slot {
                out.push(Occurrence {
                    pattern,
                    start: start + 1,
                    end,
                });
            }
        }
        out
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
    pub fn outermost_occurrences(&self, text: &str) -> Outermost {
        // (start, end, pattern), `start..end` from 0.
        let mut found: Vec<(usize, usize, usize)> = self
            .automaton
            .find_overlapping_iter(text)
            .map(|m| (m.start(), m.end(), m.pattern().as_usize()))
            .collect();
        let mut overlapped: Vec<(usize, usize)> = Vec::new();
        if found.len() > 1 {
            // From left to right, and of those that start together the
            // longest first: whatever holds an occurrence comes before it.
            found.sort_unstable_by(|a, b| (a.0, b.1, a.2).cmp(&(b.0, a.1, b.2)));
            let mut furthest = 0usize;
            let mut span = (usize::MAX, usize::MAX);
            let mut inside = false;
            found.retain(|&(start, end, _)| {
                if (start, end) != span {
                    // Everything before starts no later and is not the
                    // same stretch: one that ends no earlier is longer.
                    inside = furthest >= end;
                    furthest = furthest.max(end);
                    span = (start, end);
                }
                !inside
            });
            // Of stretches that overlap, the longest; of equally long
            // ones the first. The longest are settled first, so that a
            // stretch gives way only to one that is itself shown.
            let overlap =
                |a: (usize, usize, usize), b: (usize, usize, usize)| a.0 < b.1 && b.0 < a.1;
            let crowded = found.windows(2).any(|pair| {
                (pair[0].0, pair[0].1) != (pair[1].0, pair[1].1) && overlap(pair[0], pair[1])
            });
            if crowded {
                let mut by_length: Vec<usize> = (0..found.len()).collect();
                by_length.sort_unstable_by_key(|&i| {
                    let (start, end, pattern) = found[i];
                    (std::cmp::Reverse(end - start), start, pattern)
                });
                let mut shown: Vec<usize> = Vec::new();
                let mut keep = vec![false; found.len()];
                for i in by_length {
                    let this = found[i];
                    let holder = shown.iter().copied().find(|&k| {
                        (found[k].0, found[k].1) != (this.0, this.1) && overlap(found[k], this)
                    });
                    match holder {
                        Some(k) => overlapped.push((found[k].2, this.2)),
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
            found.sort_unstable_by_key(|&(start, _, pattern)| (pattern, start));
            found.dedup_by_key(|&mut (_, _, pattern)| pattern);
        }
        Outermost {
            occurrences: found
                .into_iter()
                .map(|(start, end, pattern)| Occurrence {
                    pattern,
                    start: start + 1,
                    end,
                })
                .collect(),
            overlapped,
        }
    }
}

/// 1-based inclusive range of the first occurrence of `needle` in `haystack`.
pub fn find_first(needle: &str, haystack: &str) -> Option<(usize, usize)> {
    memchr::memmem::find(haystack.as_bytes(), needle.as_bytes())
        .map(|start| (start + 1, start + needle.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reports_leftmost_occurrence_per_pattern_in_pattern_order() {
        let set = PatternSet::new(["GATT", "ACA", "TTT", "A"]).unwrap();
        let hits = set.first_occurrences("CGATTACAGATTACA");
        assert_eq!(
            hits,
            vec![
                Occurrence {
                    pattern: 0,
                    start: 2,
                    end: 5
                },
                Occurrence {
                    pattern: 1,
                    start: 6,
                    end: 8
                },
                Occurrence {
                    pattern: 3,
                    start: 3,
                    end: 3
                },
            ]
        );
    }

    #[test]
    fn duplicate_and_nested_patterns_are_all_reported() {
        let set = PatternSet::new(["ACGT", "ACGT", "CG"]).unwrap();
        let hits = set.first_occurrences("TTACGTACGT");
        assert_eq!(hits.len(), 3);
        assert!(hits.iter().all(|h| h.start == 3 || h.start == 4));
    }

    fn outermost(patterns: &[&str], text: &str) -> Vec<(usize, usize, usize)> {
        PatternSet::new(patterns)
            .unwrap()
            .outermost_occurrences(text)
            .occurrences
            .into_iter()
            .map(|hit| (hit.pattern, hit.start, hit.end))
            .collect()
    }

    fn overlapped(patterns: &[&str], text: &str) -> Vec<(usize, usize)> {
        PatternSet::new(patterns)
            .unwrap()
            .outermost_occurrences(text)
            .overlapped
    }

    #[test]
    fn at_one_place_the_longest_pattern_is_found() {
        // The second pattern is the first without its last two letters,
        // the third lacks the first letter as well.
        let patterns = ["ACGTTGCA", "ACGTTG", "CGTTG"];
        assert_eq!(outermost(&patterns, "TTACGTTGCATT"), [(0, 3, 10)]);
        // The text ends before the longest is complete: the next longest.
        assert_eq!(outermost(&patterns, "TTACGTTGC"), [(1, 3, 8)]);
        assert_eq!(outermost(&patterns, "TTCGTTGC"), [(2, 3, 7)]);
        assert_eq!(outermost(&patterns, "TTTT"), []);
    }

    #[test]
    fn a_pattern_at_a_place_of_its_own_is_found_beside_a_longer_one() {
        let patterns = ["ACGTTGCA", "ACGTTG", "GGGCCC"];
        // The short pattern inside the long one, and once more after it.
        assert_eq!(
            outermost(&patterns, "ACGTTGCATTACGTTGTT"),
            [(0, 1, 8), (1, 11, 16)]
        );
        // Two patterns at different places.
        assert_eq!(
            outermost(&patterns, "GGGCCCTACGTTGCA"),
            [(0, 8, 15), (2, 1, 6)]
        );
        // A pattern at the start and at the end of a longer one.
        assert_eq!(outermost(&["CACGTCA", "CA"], "CACGTCA"), [(0, 1, 7)]);
        assert_eq!(
            outermost(&["CACGTCA", "CA"], "CACGTCACA"),
            [(0, 1, 7), (1, 8, 9)]
        );
    }

    /// Two patterns that overlap, neither inside the other, are parts of
    /// one sequence that the text holds: it shows one of them there.
    #[test]
    fn of_patterns_that_overlap_at_a_place_the_longest_is_shown() {
        // Equally long: the one that begins first.
        let pair = ["ACGTAA", "TAACCG"];
        assert_eq!(outermost(&pair, "ACGTAACCG"), [(0, 1, 6)]);
        assert_eq!(overlapped(&pair, "ACGTAACCG"), [(0, 1)]);
        // In whatever order they stand in the set.
        let turned = ["TAACCG", "ACGTAA"];
        assert_eq!(outermost(&turned, "ACGTAACCG"), [(1, 1, 6)]);
        assert_eq!(overlapped(&turned, "ACGTAACCG"), [(1, 0)]);
        // The longer one, also when it begins later.
        let longer = ["ACGTAA", "TAACCGG"];
        assert_eq!(outermost(&longer, "ACGTAACCGG"), [(1, 4, 10)]);
        assert_eq!(overlapped(&longer, "ACGTAACCGG"), [(1, 0)]);
        // The pattern that is not shown there counts at a place of its
        // own in the same text.
        assert_eq!(
            outermost(&pair, "ACGTAACCGTTTAACCG"),
            [(0, 1, 6), (1, 12, 17)]
        );
        assert_eq!(overlapped(&pair, "ACGTAACCGTTTAACCG"), [(0, 1)]);
        // Patterns that only touch do not overlap.
        assert_eq!(
            outermost(&["ACGT", "TTGG"], "ACGTTTGG"),
            [(0, 1, 4), (1, 5, 8)]
        );
        assert_eq!(overlapped(&["ACGT", "TTGG"], "ACGTTTGG"), []);
        // A pattern gives way only to one that is itself shown: the
        // second overlaps the first and is not shown, so the third,
        // which overlaps only the second, is.
        let chain = ["AAAACCCCGG", "CCGGTTTT", "TTTTAC"];
        assert_eq!(
            outermost(&chain, "AAAACCCCGGTTTTAC"),
            [(0, 1, 10), (2, 11, 16)]
        );
        assert_eq!(overlapped(&chain, "AAAACCCCGGTTTTAC"), [(0, 1)]);
        // Patterns with the same letters are one stretch, and both stay.
        assert_eq!(
            outermost(&["ACGTAA", "ACGTAA", "TAACCG"], "ACGTAACCG"),
            [(0, 1, 6), (1, 1, 6)]
        );
    }

    #[test]
    fn patterns_with_the_same_letters_are_found_together() {
        assert_eq!(
            outermost(&["ACGT", "ACGT", "CG"], "TTACGTACGT"),
            [(0, 3, 6), (1, 3, 6)]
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
                    .map(|&(start, end, _)| (number, start + 1, end))
                    .min();
                expected.extend(leftmost);
            }
            assert_eq!(outermost(&patterns, text), expected, "{text}");
        }
    }

    #[test]
    fn agrees_with_naive_search() {
        let patterns = ["ACG", "CGT", "TTTT", "GA", "ACGTACGT"];
        let set = PatternSet::new(patterns).unwrap();
        let text = "GGACGTACGTTTGA";
        for hit in set.first_occurrences(text) {
            assert_eq!(
                find_first(patterns[hit.pattern], text),
                Some((hit.start, hit.end))
            );
        }
        assert!(find_first("TTTT", text).is_none());
    }

    #[test]
    fn empty_patterns_are_rejected() {
        assert!(PatternSet::new(["A", ""]).is_err());
    }
}
