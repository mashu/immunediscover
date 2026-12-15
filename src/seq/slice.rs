//! Parts of a sequence by position.
//!
//! Inside the program a place in a sequence is counted from 0, and a
//! stretch is given by its first place and the place after its last, as
//! everywhere in Rust. Tables count from 1 and name the last place
//! itself; [`range`] takes positions written that way.
//!
//! A sequence that comes from a file is text that nobody has checked. A
//! part of it is asked for in bytes, and it may reach past the end of the
//! text, or begin or end inside a letter of several bytes. No function
//! here fails on any text: what lies outside the text is left out, and a
//! part that would cut a letter in two is cut at the whole letters inside
//! it. For a sequence of bases, where every letter is one byte, the part
//! is exactly what was asked for.

/// The bytes `start..end` of `text`, as far as they are there and make
/// whole letters.
fn part(text: &str, start: usize, end: usize) -> &str {
    let mut end = end.min(text.len());
    let mut start = start;
    while start < end && !text.is_char_boundary(start) {
        start += 1;
    }
    while end > start && !text.is_char_boundary(end) {
        end -= 1;
    }
    text.get(start..end).unwrap_or("")
}

/// The letters `first` to `last` of `text`, both included, counted from 1
/// as positions are written in the tables: an empty text when
/// `last < first`. Positions before the first letter or after the last
/// are left out.
pub fn range(text: &str, first: i64, last: i64) -> &str {
    if last < first {
        return "";
    }
    let start = usize::try_from(first.max(1) - 1).unwrap_or(usize::MAX);
    let end = usize::try_from(last.max(0)).unwrap_or(usize::MAX);
    part(text, start, end)
}

/// The `length` letters of `text` that end `skip` letters before the
/// place `at`: fewer where the text begins before them, none where it
/// begins before the last of them.
pub fn before(text: &str, at: usize, skip: usize, length: usize) -> &str {
    let end = at.saturating_sub(skip);
    part(text, end.saturating_sub(length), end)
}

/// The `length` letters of `text` that begin `skip` letters after the
/// place `at`: fewer where the text ends before the last of them, none
/// where it ends before the first.
pub fn after(text: &str, at: usize, skip: usize, length: usize) -> &str {
    let start = at.saturating_add(skip);
    part(text, start, start.saturating_add(length))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_range_holds_both_of_its_ends() {
        let s = "ABCDEFG";
        assert_eq!(range(s, 2, 4), "BCD");
        assert_eq!(range(s, 5, 4), "");
        assert_eq!(range(s, 1, 0), "");
        assert_eq!(range(s, 8, 7), "");
        assert_eq!(range(s, 1, 1), "A");
        assert_eq!(range(s, 7, 7), "G");
    }

    #[test]
    fn what_lies_outside_the_text_is_left_out() {
        let s = "ABCDEFG";
        assert_eq!(range(s, -3, 2), "AB");
        assert_eq!(range(s, 6, 100), "FG");
        assert_eq!(range(s, 8, 100), "");
        assert_eq!(range(s, i64::MIN, i64::MAX), s);
        assert_eq!(range("", 1, 5), "");
        // Before a place: the letters next to it, or further away.
        assert_eq!(before(s, 3, 0, 2), "BC");
        assert_eq!(before(s, 3, 1, 2), "AB");
        assert_eq!(before(s, 3, 2, 2), "A");
        assert_eq!(before(s, 3, 3, 2), "");
        assert_eq!(before(s, 0, 0, 2), "");
        assert_eq!(before(s, 100, 0, 2), "");
        assert_eq!(before(s, 3, usize::MAX, usize::MAX), "");
        // After a place.
        assert_eq!(after(s, 3, 0, 2), "DE");
        assert_eq!(after(s, 3, 2, 2), "FG");
        assert_eq!(after(s, 3, 3, 2), "G");
        assert_eq!(after(s, 3, 4, 2), "");
        assert_eq!(after(s, 7, 0, 2), "");
        assert_eq!(after(s, usize::MAX, usize::MAX, usize::MAX), "");
        assert_eq!(after(s, 0, 0, usize::MAX), s);
    }

    /// 'é' is two bytes. A part asked for in bytes may begin or end
    /// between them: it is cut at the whole letters inside it, whatever
    /// the positions.
    #[test]
    fn no_part_of_any_text_fails() {
        let s = "ACéGT";
        assert_eq!(s.len(), 6);
        for first in -2..9 {
            for last in -2..9 {
                let cut = range(s, first, last);
                assert!(s.contains(cut), "{first} {last}");
            }
        }
        // The first byte of the letter alone, the second alone, both.
        assert_eq!(range(s, 3, 3), "");
        assert_eq!(range(s, 4, 4), "");
        assert_eq!(range(s, 3, 4), "é");
        assert_eq!(range(s, 2, 3), "C");
        assert_eq!(range(s, 4, 5), "G");
        for at in 0..8 {
            for skip in 0..4 {
                for length in 0..8 {
                    assert!(s.contains(before(s, at, skip, length)));
                    assert!(s.contains(after(s, at, skip, length)));
                }
            }
        }
        assert_eq!(after(s, 2, 1, 2), "G");
        assert_eq!(before(s, 4, 1, 2), "C");
    }
}
