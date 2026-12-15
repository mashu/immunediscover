//! The alleles of a database as they are looked for in reads.
//!
//! A search looks for a part of every allele: `search exact` for the
//! whole of it, `search heptamer` for the allele without its ends. What
//! follows from that is the same for every search:
//!
//! * A part that holds a letter which is no base (an N) says nothing
//!   certain at that place and never lies in the bases of a read: its
//!   allele is not looked for.
//! * Alleles with the same part are one thing to a read. The part is
//!   looked for once and stands for all of them, in the order of the
//!   database.

use std::collections::HashMap;

use crate::error::Result;
use crate::seq::dna::only_bases;
use crate::seq::search::PatternSet;

/// The sequences that are looked for, and the alleles they stand for.
/// Alleles are named by their place in the database, sequences by their
/// number among the patterns ([`LookedFor::patterns`]).
#[derive(Debug)]
pub struct LookedFor {
    patterns: PatternSet,
    /// For every sequence the alleles it is the part of, in the order of
    /// the database: never empty.
    alleles: Vec<Vec<usize>>,
    /// For every allele the sequence it is looked for by; `None` for an
    /// allele that is not looked for.
    sequence_of: Vec<Option<usize>>,
}

impl LookedFor {
    /// `parts` holds, for every allele of the database in its order, the
    /// part of it that is looked for. No part may be empty.
    pub fn of<'a>(parts: impl IntoIterator<Item = &'a [u8]>) -> Result<Self> {
        let mut number_of: HashMap<&[u8], usize> = HashMap::new();
        let mut sequences: Vec<&[u8]> = Vec::new();
        let mut alleles: Vec<Vec<usize>> = Vec::new();
        let mut sequence_of: Vec<Option<usize>> = Vec::new();
        for (allele, part) in parts.into_iter().enumerate() {
            if !part.is_empty() && !only_bases(part) {
                sequence_of.push(None);
                continue;
            }
            let sequence = *number_of.entry(part).or_insert_with(|| {
                sequences.push(part);
                alleles.push(Vec::new());
                sequences.len() - 1
            });
            if let Some(of_sequence) = alleles.get_mut(sequence) {
                of_sequence.push(allele);
            }
            sequence_of.push(Some(sequence));
        }
        Ok(LookedFor {
            patterns: PatternSet::new(sequences)?,
            alleles,
            sequence_of,
        })
    }

    /// Whether nothing is looked for.
    pub fn is_empty(&self) -> bool {
        self.alleles.is_empty()
    }

    /// The sequences, for the search of a read.
    pub fn patterns(&self) -> &PatternSet {
        &self.patterns
    }

    /// The alleles the sequence `sequence` stands for, in the order of
    /// the database.
    pub fn alleles_of(&self, sequence: usize) -> &[usize] {
        self.alleles.get(sequence).map_or(&[], Vec::as_slice)
    }

    /// The first allele of the database that `sequence` stands for.
    pub fn first_of(&self, sequence: usize) -> Option<usize> {
        self.alleles_of(sequence).first().copied()
    }

    /// The sequence that the allele `allele` is looked for by; `None`
    /// when it is not looked for.
    pub fn sequence_of(&self, allele: usize) -> Option<usize> {
        self.sequence_of.get(allele).copied().flatten()
    }

    /// The alleles that are not looked for, in the order of the database.
    pub fn not_looked_for(&self) -> impl Iterator<Item = usize> + '_ {
        self.sequence_of
            .iter()
            .enumerate()
            .filter(|(_, sequence)| sequence.is_none())
            .map(|(allele, _)| allele)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn looked_for(parts: &[&str]) -> LookedFor {
        LookedFor::of(parts.iter().map(|part| part.as_bytes())).unwrap()
    }

    #[test]
    fn a_part_is_looked_for_once_and_stands_for_every_allele_that_has_it() {
        let found = looked_for(&["ACGT", "TTGA", "ACGT", "GGCC", "TTGA", "ACGT"]);
        assert_eq!(found.patterns().len(), 3);
        // The sequences in the order they are first met, the alleles of
        // each in the order of the database.
        assert_eq!(found.alleles_of(0), [0, 2, 5]);
        assert_eq!(found.alleles_of(1), [1, 4]);
        assert_eq!(found.alleles_of(2), [3]);
        assert_eq!(found.first_of(1), Some(1));
        assert_eq!(found.sequence_of(5), Some(0));
        assert_eq!(found.sequence_of(3), Some(2));
        assert_eq!(found.not_looked_for().count(), 0);
        // Numbers that name nothing give nothing.
        assert!(found.alleles_of(3).is_empty());
        assert_eq!(found.first_of(9), None);
        assert_eq!(found.sequence_of(6), None);
    }

    #[test]
    fn a_part_with_a_letter_that_is_no_base_is_not_looked_for() {
        let found = looked_for(&["ACGT", "ACNT", "TTGA", "NNNN"]);
        assert_eq!(found.patterns().len(), 2);
        assert_eq!(found.not_looked_for().collect::<Vec<_>>(), [1, 3]);
        assert_eq!(found.sequence_of(1), None);
        assert_eq!(found.sequence_of(2), Some(1));
        assert!(!found.is_empty());
        // The read cannot show what is not looked for: an N of a read is
        // no N of an allele.
        assert!(found.patterns().places(b"TTACNTTT").is_empty());
        assert!(looked_for(&["ACNT"]).is_empty());
        assert!(looked_for(&[]).is_empty());
    }

    #[test]
    fn an_empty_part_is_refused() {
        assert!(LookedFor::of([b"ACGT".as_slice(), b"".as_slice()]).is_err());
    }
}
