//! Exact multi-pattern search.
//!
//! [`PatternSet`] finds every pattern of a set in a text with a single
//! Aho-Corasick pass, which is what makes large databases practical.
//!
//! One stretch of a text can hold several patterns: an allele that is a
//! part of a longer allele occurs wherever the longer one does. Which of
//! them the text shows is answered by
//! [`PatternSet::outermost_occurrences`]: the longest. The other
//! functions report every pattern, whatever lies around it.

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

    /// Leftmost occurrence of every pattern in `text` that does not lie
    /// inside an occurrence of a longer pattern, ordered by pattern index
    /// (i.e. database order).
    ///
    /// At one place of a text the longest pattern is what the text shows:
    /// where an allele lies, every shorter allele that is a part of it
    /// lies as well, and is not what was read. A pattern counts at a place
    /// of its own, also when it overlaps another pattern there without
    /// lying inside it, and also when the same text holds it elsewhere
    /// inside a longer one. Patterns with the same letters occur at the
    /// same places and are all reported.
    pub fn outermost_occurrences(&self, text: &str) -> Vec<Occurrence> {
        // (start, end, pattern), `start..end` from 0.
        let mut found: Vec<(usize, usize, usize)> = self
            .automaton
            .find_overlapping_iter(text)
            .map(|m| (m.start(), m.end(), m.pattern().as_usize()))
            .collect();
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
            // The leftmost of every pattern, in the order of the patterns.
            found.sort_unstable_by_key(|&(start, _, pattern)| (pattern, start));
            found.dedup_by_key(|&mut (_, _, pattern)| pattern);
        }
        found
            .into_iter()
            .map(|(start, end, pattern)| Occurrence {
                pattern,
                start: start + 1,
                end,
            })
            .collect()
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
            .into_iter()
            .map(|hit| (hit.pattern, hit.start, hit.end))
            .collect()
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
        // Patterns that overlap without one lying in the other both count.
        assert_eq!(
            outermost(&["ACGTAA", "TAACCG"], "ACGTAACCG"),
            [(0, 1, 6), (1, 4, 9)]
        );
        // A pattern at the start and at the end of a longer one.
        assert_eq!(outermost(&["CACGTCA", "CA"], "CACGTCA"), [(0, 1, 7)]);
        assert_eq!(
            outermost(&["CACGTCA", "CA"], "CACGTCACA"),
            [(0, 1, 7), (1, 8, 9)]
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
            let mut expected: Vec<(usize, usize, usize)> = Vec::new();
            for (number, _) in patterns.iter().enumerate() {
                let leftmost = every
                    .iter()
                    .filter(|&&(start, end, pattern)| {
                        pattern == number
                            && !every
                                .iter()
                                .any(|&(s, e, _)| s <= start && end <= e && e - s > end - start)
                    })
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
