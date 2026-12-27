//! Which gene a new sequence is an allele of: the one it lies in.
//!
//! A gene is a place in the genome, and what stands around a sequence in
//! the reads tells the place. By its own bases alone, a new sequence can
//! be as near to an allele of another gene as to those of its own, or
//! nearer: the D genes IGHD1-1 and IGHD1-20 differ in one base of 17. Put
//! down to the other gene, it would make two alleles of the one and leave
//! the other with one too few, and both genotypes would be wrong.
//!
//! So a new sequence is of the gene to which most of its reads were
//! matched, flanks included. It is asked once for every sequence, of the
//! reads of all donors together: the same sequence has one name and one
//! gene in all of them.
//!
//! The place decides only between genes of which reads show the flanks.
//! Those lent by a relative ([`Source::Relative`]) tell no place. And a
//! sequence that is in the database is the allele it is there, wherever
//! it lies.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::flanks::{Source, Subject};
use super::identity::{Library, Nearest};
use crate::seq::gene_of;

/// Where the sequences of a run lie.
pub(super) struct Places<'a> {
    /// The gene most reads of a sequence were matched to.
    of_sequence: HashMap<&'a str, &'a str>,
    /// The genes of which reads show the flanks.
    shown: HashSet<&'a str>,
}

impl<'a> Places<'a> {
    /// From `rows`: a sequence, the allele its reads were matched to, and
    /// how many they are.
    pub fn of(
        rows: impl IntoIterator<Item = (&'a str, &'a str, i64)>,
        subjects: &'a [Subject],
    ) -> Places<'a> {
        let mut reads: HashMap<&str, BTreeMap<&str, i64>> = HashMap::new();
        for (sequence, allele, count) in rows {
            let of_gene = reads.entry(sequence).or_default();
            *of_gene.entry(gene_of(allele)).or_default() += count;
        }
        let of_sequence = reads
            .into_iter()
            .filter_map(|(sequence, of_gene)| {
                // The first in the alphabet of genes with as many reads.
                let (gene, _) = of_gene.into_iter().rev().max_by_key(|&(_, reads)| reads)?;
                Some((sequence, gene))
            })
            .collect();
        let shown = subjects
            .iter()
            .filter(|subject| !matches!(subject.source, Source::Relative | Source::NoFlanks))
            .map(|subject| gene_of(&subject.allele))
            .collect();
        Places { of_sequence, shown }
    }

    /// The allele `sequence` is described by, given the one it is nearest
    /// to by its own bases: the nearest of the gene it lies in, if that is
    /// another gene and has one within `limit`.
    pub fn settle(
        &self,
        sequence: &str,
        nearest: Nearest,
        library: &Library,
        limit: usize,
    ) -> Nearest {
        let by_itself = gene_of(&library.entries()[nearest.entry].name);
        match self.of_sequence.get(sequence) {
            Some(gene)
                if nearest.distance > 0
                    && *gene != by_itself
                    && self.shown.contains(gene)
                    && self.shown.contains(by_itself) =>
            {
                library
                    .nearest_of_gene(sequence, gene, limit)
                    .unwrap_or(nearest)
            }
            _ => nearest,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::seq::Allele;

    fn library() -> Library {
        let alleles = vec![
            Allele::new("D1-1*01", "GGTACAACTGGAACGAC"),
            Allele::new("D1-20*01", "GGTATAACTGGAACGAC"),
            Allele::new("D3-3*01", "GTATTACGATTTTTGGAGTGG"),
        ];
        Library::new(vec![], alleles, None, Path::new("db.fasta")).unwrap()
    }

    fn subjects(sources: [Source; 3]) -> Vec<Subject> {
        ["D1-1*01", "D1-20*01", "D3-3*01"]
            .into_iter()
            .zip(sources)
            .map(|(allele, source)| Subject {
                name: format!("{allele}.f1"),
                allele: allele.to_string(),
                prefix: "CACTGTG".to_string(),
                suffix: "CACAGTG".to_string(),
                reads: 10,
                source,
            })
            .collect()
    }

    /// The allele and the differences `sequence` is described by, with
    /// `rows` of alleles and reads.
    fn settled(
        sequence: &str,
        rows: &[(&str, i64)],
        sources: [Source; 3],
        limit: usize,
    ) -> (String, usize) {
        let (library, subjects) = (library(), subjects(sources));
        let rows = rows
            .iter()
            .map(|&(allele, reads)| (sequence, allele, reads));
        let places = Places::of(rows, &subjects);
        let nearest = library.nearest(sequence, None, limit).unwrap();
        let found = places.settle(sequence, nearest, &library, limit);
        let name = library.entries()[found.entry].name.clone();
        (name, found.distance)
    }

    const SHOWN: [Source; 3] = [Source::Reads; 3];
    /// The base in which the two genes differ is a third one.
    const BETWEEN: &str = "GGTAGAACTGGAACGAC";

    #[test]
    fn a_new_sequence_is_of_the_gene_most_of_its_reads_lie_in() {
        let of = |rows: &[(&str, i64)]| settled(BETWEEN, rows, SHOWN, 5);
        assert_eq!(of(&[("D1-1*01", 40)]), ("D1-1*01".to_string(), 1));
        assert_eq!(of(&[("D1-20*01", 40)]), ("D1-20*01".to_string(), 1));
        // Of all donors together: one gene.
        let two = [("D1-1*01", 40), ("D1-20*01", 90), ("D1-1*01", 30)];
        assert_eq!(of(&two), ("D1-20*01".to_string(), 1));
        let as_many = [("D1-20*01", 40), ("D1-1*01", 40)];
        assert_eq!(of(&as_many), ("D1-1*01".to_string(), 1));
        // Also where it is nearer to the other gene by itself.
        let nearer = "GGTATAACTGGATCGAC";
        let found = settled(nearer, &[("D1-1*01", 40)], SHOWN, 5);
        assert_eq!(found, ("D1-1*01".to_string(), 2));
    }

    #[test]
    fn a_place_no_read_shows_decides_nothing() {
        for sources in [
            [Source::Reads, Source::Relative, Source::Reads],
            [Source::Relative, Source::Reads, Source::Reads],
            [Source::NoFlanks; 3],
        ] {
            let found = settled(BETWEEN, &[("D1-20*01", 40)], sources, 5);
            assert_eq!(found, ("D1-1*01".to_string(), 1), "{sources:?}");
        }
    }

    #[test]
    fn an_allele_of_the_database_and_one_too_far_from_the_gene_stay_what_they_are() {
        let known = "GGTATAACTGGAACGAC";
        let found = settled(known, &[("D1-1*01", 40)], SHOWN, 5);
        assert_eq!(found, ("D1-20*01".to_string(), 0));
        let found = settled(BETWEEN, &[("D3-3*01", 40)], SHOWN, 5);
        assert_eq!(found, ("D1-1*01".to_string(), 1));
    }
}
