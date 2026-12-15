//! Comparing sequences.
//!
//! * [`search`]: the nearest subject of every read (the built-in
//!   aligner), with [`seeds`] (which subjects a read shares words with),
//!   [`edits`] (the least cost of a layout, counted without an alignment)
//!   and [`gotoh`] (the alignment that has it).
//! * [`genome`]: where sequences lie in a genome.
//! * [`banded`]: a sequence placed near a diagonal of a text.
//! * [`chance`]: how many differences a match may have before chance can
//!   explain it.
//!
//! Whether two letters agree is decided in one place for all of them
//! ([`crate::distance::same_base`]): a base that was not read (N) says
//! nothing, every other letter agrees only with itself.

pub mod banded;
pub mod chance;
pub mod edits;
pub mod genome;
pub mod gotoh;
pub mod search;
pub mod seeds;

pub use banded::{place_near_diagonal, Placement};

use crate::seq::dna::complement;

/// The reverse complement of upper-case `sequence`, written to `out`. A
/// letter that stands for several bases becomes the letter for their
/// complements (R, A or G, becomes Y); any other sign stays what it is.
pub(crate) fn reverse_complement_into(sequence: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(
        sequence
            .iter()
            .rev()
            .map(|&letter| complement(letter).unwrap_or(letter)),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_reverse_complement_turns_every_letter_that_stands_for_bases() {
        let mut out = Vec::new();
        reverse_complement_into(b"ACGTN", &mut out);
        assert_eq!(out, b"NACGT");
        reverse_complement_into(b"AARYKM-.", &mut out);
        assert_eq!(out, b".-KMRYTT");
        reverse_complement_into(b"", &mut out);
        assert!(out.is_empty());
    }
}
