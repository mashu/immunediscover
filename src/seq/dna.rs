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
//!
//! The other strand of a sequence is its reverse complement, in one of two
//! forms: [`reverse_complement`] for a sequence that must stand for bases
//! throughout (it refuses any other sign), [`reverse_complement_into`]
//! for one whose other signs are dealt with where it is compared (they
//! stay what they are). Both turn a letter with [`complement`].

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

/// Upper-case reverse complement, or `None` if a letter occurs that
/// stands for no bases (no IUPAC code). For a sequence that must be one
/// of bases throughout.
pub fn reverse_complement(sequence: &str) -> Option<String> {
    sequence
        .bytes()
        .rev()
        .map(|b| complement(b).map(char::from))
        .collect()
}

/// The letter on the other strand: the complement of a letter that
/// stands for bases ([`complement`]); any other sign stays what it is.
#[inline]
pub fn other_strand(letter: u8) -> u8 {
    complement(letter).unwrap_or(letter)
}

/// The reverse complement of `sequence`, written to `out`, letter by
/// letter as [`other_strand`] turns it: a letter that stands for several
/// bases becomes the letter for their complements (R, A or G, becomes
/// Y); any other sign stays what it is. For a sequence whose other
/// letters are dealt with where it is compared.
pub fn reverse_complement_into(sequence: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(sequence.iter().rev().map(|&letter| other_strand(letter)));
}

/// [`reverse_complement_into`], as a new sequence.
pub fn reverse_complement_bytes(sequence: &[u8]) -> Vec<u8> {
    let mut turned = Vec::with_capacity(sequence.len());
    reverse_complement_into(sequence, &mut turned);
    turned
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

/// Whether two letters of two sequences stand for the same base.
///
/// A base that was not read is written N. It says nothing: paired with
/// any letter it is neither a difference nor an agreement, and the answer
/// is `None`. Every other letter agrees only with itself, whether it is
/// written in upper or in lower case: A with A, and also R with R, for a
/// sequence that is written with such letters.
///
/// This is the one rule for every comparison of letters in the program:
/// the distances, the alignments, the search for alleles in reads and in
/// genomes, the comparisons of the analyze commands.
#[inline]
pub fn same_base(a: u8, b: u8) -> Option<bool> {
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    (a != UNREAD && b != UNREAD).then_some(a == b)
}

/// Whether two letters are one base ([`same_base`]).
#[inline]
pub fn agree(a: u8, b: u8) -> bool {
    same_base(a, b) == Some(true)
}

/// Whether two letters are a difference: both were read, and they are
/// not the same base ([`same_base`]).
#[inline]
pub fn differ(a: u8, b: u8) -> bool {
    same_base(a, b) == Some(false)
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
            assert!(agree(base, base));
            assert!(!agree(base, UNREAD));
            assert!(!agree(UNREAD, base));
        }
        assert!(!agree(b'A', b'C'));
        // What was not read is not known to agree with anything.
        assert!(!agree(UNREAD, UNREAD));
        assert!(!agree(b'n', b'n'));
        // A small letter is the base its capital is.
        for (small, capital) in [(b'a', b'A'), (b'c', b'C'), (b'g', b'G'), (b't', b'T')] {
            assert!(agree(small, capital) && agree(small, small));
        }
    }

    #[test]
    fn two_letters_agree_or_differ_and_what_was_not_read_is_neither() {
        // Every letter but N agrees only with itself, in either case.
        let letters = *b"ACGTRY-.";
        for a in letters {
            for b in letters {
                assert_eq!(same_base(a, b), Some(a == b));
                assert_eq!(differ(a, b), a != b);
            }
            for unread in *b"Nn" {
                assert_eq!(same_base(a, unread), None);
                assert_eq!(same_base(unread, a), None);
                assert!(!differ(a, unread) && !differ(unread, a));
            }
        }
        assert_eq!(same_base(b'a', b'A'), Some(true));
        assert_eq!(same_base(b'g', b'T'), Some(false));
    }

    #[test]
    fn the_other_strand_turns_every_letter_that_stands_for_bases() {
        let mut out = Vec::new();
        reverse_complement_into(b"ACGTN", &mut out);
        assert_eq!(out, b"NACGT");
        reverse_complement_into(b"AARYKM-.U", &mut out);
        assert_eq!(out, b"U.-KMRYTT");
        reverse_complement_into(b"", &mut out);
        assert!(out.is_empty());
        // Turning twice gives back what was turned.
        let letters = b"ACGTNRYKMSWBDHV-.U*";
        assert_eq!(
            reverse_complement_bytes(&reverse_complement_bytes(letters)),
            letters
        );
        // The strict form refuses what the lenient one leaves alone.
        assert_eq!(reverse_complement("AC-T"), None);
        assert_eq!(reverse_complement_bytes(b"AC-T"), b"A-GT");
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
