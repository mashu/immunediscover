//! Index sequences as they are looked for in a read, and the patterns of
//! options that take one.
//!
//! An index is bases and is compared base by base: nothing of its text is
//! ever read as a pattern. A letter that stands for several bases
//! ([`crate::io::index_sheet::bases_of`]) fits each of them, and `N` fits
//! whatever the read shows at its place. Whether a text is an index is
//! asked where the text is read
//! ([`crate::io::index_sheet::index_in_bases`]); a character that is no
//! base fits nothing.

use fancy_regex::Regex;

use crate::error::{Error, Result};
use crate::io::index_sheet::bases_of;

/// Compile a user-supplied pattern, reporting failures with the pattern text.
pub fn compile(pattern: &str) -> Result<Regex> {
    Regex::new(pattern).map_err(|e| Error::Regex {
        pattern: pattern.to_string(),
        message: e.to_string(),
    })
}

/// The set of bases a character of a read is: one base, or none for
/// anything else (an unread base, a lower-case letter).
#[inline]
fn base_of_read(character: u8) -> u8 {
    match character {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 0,
    }
}

/// An index: a sequence of bases that a read carries at a known place.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Index {
    /// The index in upper case.
    letters: Vec<u8>,
    /// The bases every letter stands for, when a letter stands for more
    /// than one; without such letters the index is compared as it is.
    sets: Option<Vec<u8>>,
}

impl Index {
    /// The index written as `text`, in either case. A character that is
    /// no base fits no base of a read, so that an index that holds one
    /// stands nowhere.
    pub fn new(text: &str) -> Self {
        let letters = text.to_ascii_uppercase().into_bytes();
        let plain = letters
            .iter()
            .all(|letter| matches!(letter, b'A' | b'C' | b'G' | b'T'));
        let sets = (!plain).then(|| {
            letters
                .iter()
                .map(|letter| bases_of(*letter).unwrap_or(0))
                .collect()
        });
        Index { letters, sets }
    }

    /// The index as it is written, in upper case.
    pub fn text(&self) -> String {
        String::from_utf8_lossy(&self.letters).into_owned()
    }

    pub fn len(&self) -> usize {
        self.letters.len()
    }

    pub fn is_empty(&self) -> bool {
        self.letters.is_empty()
    }

    /// Whether the read shows the index from its base `at` on (0 for its
    /// first base).
    pub fn stands_at(&self, read: &[u8], at: usize) -> bool {
        let Some(part) = at.checked_add(self.len()).and_then(|end| read.get(at..end)) else {
            return false;
        };
        match &self.sets {
            None => part == self.letters,
            Some(sets) => sets
                .iter()
                .zip(part)
                .all(|(set, character)| *set == 15 || set & base_of_read(*character) != 0),
        }
    }

    /// Whether the read starts with the index.
    pub fn starts(&self, read: &[u8]) -> bool {
        self.stands_at(read, 0)
    }

    /// Whether the read ends with the index.
    pub fn ends(&self, read: &[u8]) -> bool {
        read.len()
            .checked_sub(self.len())
            .is_some_and(|at| self.stands_at(read, at))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::index_sheet::index_in_bases;

    #[test]
    fn an_index_is_compared_base_by_base() {
        let index = Index::new("acg");
        assert_eq!(index.len(), 3);
        assert_eq!(index.text(), "ACG");
        assert!(index.starts(b"ACGTT") && !index.starts(b"TACG") && !index.starts(b"AC"));
        assert!(index.ends(b"TTACG") && !index.ends(b"ACGT") && !index.ends(b"CG"));
        assert!(index.stands_at(b"TTACGTT", 2) && !index.stands_at(b"TTACGTT", 3));
        assert!(!index.stands_at(b"ACG", usize::MAX));
        // A read in lower case or with an unread base does not carry it.
        assert!(!index.starts(b"acgtt") && !index.starts(b"ANGTT"));
        assert!(Index::new("").is_empty());
    }

    #[test]
    fn a_letter_for_several_bases_fits_each_of_them() {
        let index = Index::new("ACGWTCA");
        assert!(index.starts(b"ACGATCAGG") && index.starts(b"ACGTTCAGG"));
        assert!(!index.starts(b"ACGCTCAGG") && !index.starts(b"ACGNTCAGG"));
        assert!(index.ends(b"GGACGTTCA"));
        // N stands for any base, and for a base that was not read.
        let any = Index::new("ANT");
        assert!(any.starts(b"ACT") && any.starts(b"ANT") && !any.starts(b"ACG"));
    }

    /// What was a pattern once is no index (the sheet and the option
    /// refuse it), and no character of it acts as a pattern: it stands
    /// in no read, not even in one that shows the very same characters.
    #[test]
    fn the_text_of_an_index_is_never_a_pattern() {
        for (text, other) in [
            ("AAAA|CCCC", '|'),
            ("ACG[AT]TCA", '['),
            ("AC.T", '.'),
            ("^ACGT", '^'),
            ("ACGT$", '$'),
            ("A{4}", '{'),
            ("AC GT", ' '),
        ] {
            assert_eq!(index_in_bases(text), Err(other), "{text}");
            let index = Index::new(text);
            for read in ["AAAA", "CCCC", "ACGATCA", "ACGT", "ACTT", text] {
                assert!(
                    !index.starts(read.as_bytes()) && !index.ends(read.as_bytes()),
                    "{text} in {read}"
                );
            }
        }
    }
}
