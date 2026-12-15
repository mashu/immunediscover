//! The letters of a sequence.
//!
//! Inside the program a sequence is written in upper case. A, C, G and T
//! are the four bases; N stands for a base that was not read. Any other
//! letter is no part of a sequence that can be compared: the commands say
//! what they do with a read or a database entry that holds one.
//!
//! An N says nothing about the base at its place. It is no agreement with
//! a base, not even with another N ([`same_base`]), and it is no base that
//! was read differently.

/// Complement of an IUPAC nucleotide code, in upper case.
pub fn complement(base: u8) -> Option<u8> {
    let upper = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'M' => b'K',
        b'R' => b'Y',
        b'W' => b'W',
        b'S' => b'S',
        b'Y' => b'R',
        b'K' => b'M',
        b'V' => b'B',
        b'H' => b'D',
        b'D' => b'H',
        b'B' => b'V',
        b'N' => b'N',
        _ => return None,
    };
    Some(upper)
}

/// Upper-case reverse complement, or `None` if a non-IUPAC character occurs.
pub fn reverse_complement(sequence: &str) -> Option<String> {
    sequence
        .bytes()
        .rev()
        .map(|b| complement(b).map(char::from))
        .collect()
}

/// The letter of a base that was not read.
pub const UNREAD: u8 = b'N';

/// Index of a base (A, C, G, T -> 0..=3). `None` for every other letter,
/// lower case included.
#[inline]
pub fn base_index(base: u8) -> Option<usize> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Whether `letter` is one of the four bases.
#[inline]
pub fn is_base(letter: u8) -> bool {
    base_index(letter).is_some()
}

/// Whether two letters are the same base. A letter that is no base (an N,
/// say) is the same as nothing, not even as itself: what was not read is
/// not known to agree.
#[inline]
pub(crate) fn same_base(a: u8, b: u8) -> bool {
    a == b && is_base(a)
}

/// Whether every letter of `sequence` is one of the four bases. Only
/// such a sequence says what was read at every place: no command reports
/// a sequence that holds another letter as a sequence that was found.
pub fn only_bases(sequence: &(impl AsRef<[u8]> + ?Sized)) -> bool {
    sequence.as_ref().iter().copied().all(is_base)
}

/// The first letter of `sequence` that is neither a base nor an N, with
/// its place (counted from 0, in letters). A sequence with such a letter
/// cannot be compared with another: the letter stands for nothing that
/// can be read. `None` for a sequence of A, C, G, T and N.
pub fn other_letter(sequence: &str) -> Option<(usize, char)> {
    // Almost every sequence is one of bases: look at the bytes first.
    if sequence.bytes().all(|b| is_base(b) || b == UNREAD) {
        return None;
    }
    sequence
        .chars()
        .enumerate()
        .find(|&(_, letter)| !matches!(letter, 'A' | 'C' | 'G' | 'T' | 'N'))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_complement_handles_ambiguity_codes() {
        assert_eq!(reverse_complement("ACGTN").as_deref(), Some("NACGT"));
        assert_eq!(reverse_complement("acgR").as_deref(), Some("YCGT"));
        assert_eq!(reverse_complement("AC-T"), None);
    }

    #[test]
    fn a_sequence_that_was_read_holds_the_four_bases_only() {
        assert!(only_bases("ACGTTGCA"));
        assert!(only_bases(""));
        for other in ["ACGNT", "acgt", "AC-GT", "ACG.T", "ACRT"] {
            assert!(!only_bases(other), "{other}");
        }
    }

    #[test]
    fn a_base_is_the_same_as_itself_and_an_unread_base_as_nothing() {
        for base in *b"ACGT" {
            assert!(same_base(base, base));
            assert!(!same_base(base, UNREAD));
            assert!(!same_base(UNREAD, base));
        }
        assert!(!same_base(b'A', b'C'));
        // What was not read is not known to agree with anything.
        assert!(!same_base(UNREAD, UNREAD));
        // No other letter is a base, whatever stands beside it.
        for other in *b"RY.-acgtn\xC3" {
            assert!(!same_base(other, other), "{}", other as char);
        }
    }

    #[test]
    fn a_letter_that_is_neither_a_base_nor_unread_is_found_with_its_place() {
        assert_eq!(other_letter("ACGTNNACGT"), None);
        assert_eq!(other_letter(""), None);
        assert_eq!(other_letter("ACGRT"), Some((3, 'R')));
        assert_eq!(other_letter("AC.GT"), Some((2, '.')));
        // Lower case is not what the program compares.
        assert_eq!(other_letter("ACgT"), Some((2, 'g')));
        // A letter of several bytes is one letter, and no base.
        assert_eq!(other_letter("ACGTéACGT"), Some((4, 'é')));
        assert_eq!(other_letter("ÅCGT"), Some((0, 'Å')));
    }
}
