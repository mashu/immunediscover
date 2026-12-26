//! What a sequence is: the allele of the database it is, or is nearest to.
//!
//! Reads are matched to alleles together with their flanks, and the
//! flanks have a say in which allele a read is matched to. What a
//! sequence *is* must not depend on that: the same sequence would be one
//! allele in one donor and another allele, of another gene, in the next.
//! So once the flanks are cut off, every sequence is looked up by itself:
//!
//! * a sequence that is in the library is that allele (distance 0);
//! * any other sequence belongs to the allele from which it differs in
//!   the fewest places, a changed, a missing and an added base each being
//!   one; of equally near alleles the first of the library. Where its
//!   reads, those of all donors together, lie in another gene, it is the
//!   nearest allele of that gene ([`super::place`]).
//!
//! The library holds the pseudogenes, if any were given, and after them
//! the alleles of the database. A sequence that is as near to a
//! pseudogene as to an allele is therefore taken for the pseudogene.
//!
//! An unread base differs from nothing ([`crate::distance`]). A sequence
//! that agrees with an entry at every base the entry has, where the entry
//! has an `N`, is therefore nearest to it with 0 differences, and is not
//! that allele: the database does not say what the allele has there. It
//! gets a name of its own like any other new sequence.
//!
//! The search goes as far as a limit (`--max-distance`): a sequence that
//! is further from every allele has no allele, and is not reported.

use std::collections::HashMap;
use std::path::Path;

use crate::distance::levenshtein_within;
use crate::error::{Error, Result};
use crate::seq::dna::only_bases;
use crate::seq::{gene_of, Allele};

/// Everything a sequence can be: the pseudogenes, then the alleles.
#[derive(Debug, Clone)]
pub struct Library {
    entries: Vec<Allele>,
    /// The first `pseudogenes` entries are pseudogenes.
    pseudogenes: usize,
    /// Sequence to the first entry with that sequence.
    by_sequence: HashMap<String, usize>,
}

/// The allele a sequence is, or is nearest to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nearest {
    /// Number of the entry in the library.
    pub entry: usize,
    /// Number of differences from it.
    pub distance: usize,
}

impl Library {
    /// The library of a run. `pseudogenes_file` and `alleles_file` are
    /// named in the message if the two contradict each other.
    pub fn new(
        pseudogenes: Vec<Allele>,
        alleles: Vec<Allele>,
        pseudogenes_file: Option<&Path>,
        alleles_file: &Path,
    ) -> Result<Self> {
        let contradiction = |what: String| -> Error {
            let pseudogenes_file =
                pseudogenes_file.map_or(String::new(), |path| path.display().to_string());
            Error::invalid(format!(
                "{what} is listed both in the known alleles ({}) and in the pseudogenes ({pseudogenes_file}). Reads of a pseudogene are left out, reads of an allele are reported: remove it from one of the two files",
                alleles_file.display()
            ))
        };
        let pseudo_names: HashMap<&str, &str> = pseudogenes
            .iter()
            .map(|p| (p.name.as_str(), p.sequence.as_str()))
            .collect();
        let pseudo_sequences: HashMap<&str, &str> = pseudogenes
            .iter()
            .map(|p| (p.sequence.as_str(), p.name.as_str()))
            .collect();
        for allele in &alleles {
            if pseudo_names.contains_key(allele.name.as_str()) {
                return Err(contradiction(format!("The name '{}'", allele.name)));
            }
            if let Some(pseudogene) = pseudo_sequences.get(allele.sequence.as_str()) {
                return Err(contradiction(format!(
                    "The sequence of the allele '{}' (pseudogene '{pseudogene}')",
                    allele.name
                )));
            }
        }
        let count = pseudogenes.len();
        let mut entries = pseudogenes;
        entries.extend(alleles);
        let mut by_sequence = HashMap::new();
        for (number, entry) in entries.iter().enumerate() {
            by_sequence.entry(entry.sequence.clone()).or_insert(number);
        }
        Ok(Library {
            entries,
            pseudogenes: count,
            by_sequence,
        })
    }

    /// Pseudogenes and alleles, in the order of the library.
    pub fn entries(&self) -> &[Allele] {
        &self.entries
    }

    /// The alleles of the database, without the pseudogenes.
    pub fn alleles(&self) -> &[Allele] {
        &self.entries[self.pseudogenes..]
    }

    pub fn is_pseudogene(&self, entry: usize) -> bool {
        entry < self.pseudogenes
    }

    /// The number of the entry with this name.
    pub fn numbers(&self) -> HashMap<&str, usize> {
        self.entries
            .iter()
            .enumerate()
            .map(|(number, entry)| (entry.name.as_str(), number))
            .collect()
    }

    /// The entry `sequence` is, or is nearest to, if any is within
    /// `limit` differences. `first` names an entry to compare with before
    /// the others (the one the reads were matched to is seldom far); it
    /// saves time and decides nothing.
    pub fn nearest(&self, sequence: &str, first: Option<usize>, limit: usize) -> Option<Nearest> {
        if let Some(&entry) = self.by_sequence.get(sequence) {
            return Some(Nearest { entry, distance: 0 });
        }
        let mut best: Option<Nearest> = None;
        if let Some(entry) = first.filter(|&entry| entry < self.entries.len()) {
            best = self
                .differences(sequence, entry, limit)
                .map(|distance| Nearest { entry, distance });
        }
        for entry in 0..self.entries.len() {
            if Some(entry) != first {
                self.compare(sequence, entry, limit, &mut best);
            }
        }
        best
    }

    /// The entry of `gene` that `sequence` is nearest to, if any is within
    /// `limit` differences.
    pub fn nearest_of_gene(&self, sequence: &str, gene: &str, limit: usize) -> Option<Nearest> {
        let mut best: Option<Nearest> = None;
        for (entry, held) in self.entries.iter().enumerate() {
            if gene_of(&held.name) == gene {
                self.compare(sequence, entry, limit, &mut best);
            }
        }
        best
    }

    /// The number of differences between `sequence` and an entry, if it
    /// is at most `limit`.
    fn differences(&self, sequence: &str, entry: usize, limit: usize) -> Option<usize> {
        let (a, b) = (sequence.as_bytes(), self.entries[entry].sequence.as_bytes());
        // Most sequences are a base or two from their allele: a narrow
        // look finds that, and only what it does not find is looked at
        // as far as the limit.
        let narrow = limit.min(2);
        levenshtein_within(a, b, narrow)
            .or_else(|| (narrow < limit).then(|| levenshtein_within(a, b, limit))?)
    }

    /// Make `entry` the nearest so far if it is nearer than `best`, or as
    /// near and earlier in the library.
    fn compare(&self, sequence: &str, entry: usize, limit: usize, best: &mut Option<Nearest>) {
        let wanted = match *best {
            Some(held) if entry < held.entry => held.distance,
            Some(held) => match held.distance.checked_sub(1) {
                Some(wanted) => wanted,
                None => return,
            },
            None => limit,
        };
        let entry_bases = self.entries[entry].sequence.as_bytes();
        if let Some(distance) = levenshtein_within(sequence.as_bytes(), entry_bases, wanted) {
            *best = Some(Nearest { entry, distance });
        }
    }

    /// The entries within `radius` differences of entry `of`.
    pub fn neighbours(&self, of: usize, radius: usize) -> Neighbours {
        let bases = self.entries[of].sequence.as_bytes();
        let (whole, unread): (Vec<usize>, Vec<usize>) = (0..self.entries.len())
            .filter(|&entry| entry != of)
            .partition(|&entry| only_bases(&self.entries[entry].sequence));
        let mut entries: Vec<(usize, usize)> = whole
            .into_iter()
            .filter_map(|entry| {
                let other = self.entries[entry].sequence.as_bytes();
                Some((levenshtein_within(bases, other, radius)?, entry))
            })
            .collect();
        entries.sort_unstable();
        Neighbours {
            of,
            radius,
            entries,
            unread,
        }
    }

    /// As [`Library::nearest`] with `neighbours.of` compared first, and
    /// the same answer. A sequence that is `d` differences from that
    /// entry cannot be as near to an entry that is more than `2 d` from
    /// it, so only its neighbours are compared, not the whole library.
    /// That holds among sequences of which every base is known. An unread
    /// base agrees with any, so that two sequences far from each other can
    /// both be near a third that has one: entries with such a base are
    /// always compared, and a sequence with one, or looked up from such an
    /// entry, is compared with the whole library.
    pub fn nearest_among(
        &self,
        sequence: &str,
        neighbours: &Neighbours,
        limit: usize,
    ) -> Option<Nearest> {
        if let Some(&entry) = self.by_sequence.get(sequence) {
            return Some(Nearest { entry, distance: 0 });
        }
        let first = neighbours.of;
        if !only_bases(sequence) || !only_bases(&self.entries[first].sequence) {
            return self.nearest(sequence, Some(first), limit);
        }
        let to_first = match self.differences(sequence, first, limit) {
            Some(to_first) if 2 * to_first <= neighbours.radius => to_first,
            // Far from the entry, or further than its neighbours are
            // known: every entry is compared.
            _ => return self.nearest(sequence, Some(first), limit),
        };
        let mut best = Some(Nearest {
            entry: first,
            distance: to_first,
        });
        for &(between, entry) in &neighbours.entries {
            let held = best.map_or(to_first, |held| held.distance);
            if between > to_first + held {
                // The neighbours come nearest first.
                break;
            }
            // The sequence is at least this far from the entry.
            if between.abs_diff(to_first) <= held {
                self.compare(sequence, entry, limit, &mut best);
            }
        }
        for &entry in &neighbours.unread {
            self.compare(sequence, entry, limit, &mut best);
        }
        best
    }
}

/// The entries near one entry of a library ([`Library::neighbours`]).
#[derive(Debug, Clone)]
pub struct Neighbours {
    of: usize,
    radius: usize,
    /// Differences from `of` and number of the entry, nearest first; of
    /// the entries whose bases are all known.
    entries: Vec<(usize, usize)>,
    /// The entries with a base that is not known, near or not.
    unread: Vec<usize>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn library() -> Library {
        Library::new(
            vec![Allele::new("P*01", "GGGGCCCCAAAATTTTGGGG")],
            vec![
                Allele::new("A*01", "ACGTACGTACGTACGTACGT"),
                Allele::new("A*02", "ACGTACGTACGAACGTACGT"),
                Allele::new("B*01", "TTGCAGGCCATACGGATCTT"),
                // The sequence of A*02 once more.
                Allele::new("C*01", "ACGTACGTACGAACGTACGT"),
            ],
            Some(Path::new("pseudo.fasta")),
            Path::new("db.fasta"),
        )
        .unwrap()
    }

    fn name(library: &Library, found: Option<Nearest>) -> Option<(&str, usize)> {
        found.map(|n| (library.entries()[n.entry].name.as_str(), n.distance))
    }

    #[test]
    fn a_sequence_of_the_database_is_that_allele() {
        let library = library();
        // Whatever it is compared with first, and of two alleles with one
        // sequence the first.
        for first in [None, Some(0), Some(1), Some(3), Some(4)] {
            let found = library.nearest("ACGTACGTACGAACGTACGT", first, 3);
            assert_eq!(name(&library, found), Some(("A*02", 0)));
        }
        assert!(library.is_pseudogene(0));
        assert!(!library.is_pseudogene(1));
        assert_eq!(library.alleles().len(), 4);
        assert_eq!(library.numbers()["B*01"], 3);
    }

    #[test]
    fn another_sequence_belongs_to_the_nearest_allele() {
        let library = library();
        // One base from A*01, two from A*02: changed, missing, added.
        for sequence in [
            "ACGTACCTACGTACGTACGT",
            "ACGTACTACGTACGTACGT",
            "ACGTACGGTACGTACGTACGT",
        ] {
            for first in [None, Some(0), Some(2), Some(3)] {
                let found = library.nearest(sequence, first, 5);
                assert_eq!(name(&library, found), Some(("A*01", 1)), "{sequence}");
            }
        }
    }

    #[test]
    fn of_equally_near_alleles_the_first_of_the_library_is_taken() {
        let library = library();
        // One base from A*01 and one from A*02 (and so from C*01).
        let between = "ACGTACGTACGCACGTACGT";
        for first in [None, Some(1), Some(2), Some(4)] {
            let found = library.nearest(between, first, 5);
            assert_eq!(name(&library, found), Some(("A*01", 1)));
        }
        // As near to a pseudogene as to an allele: the pseudogene.
        let library = Library::new(
            vec![Allele::new("P*01", "ACGTACGTACGAACGTACGT")],
            vec![Allele::new("A*01", "ACGTACGTACGTACGTACGT")],
            None,
            Path::new("db.fasta"),
        )
        .unwrap();
        let found = library.nearest(between, Some(1), 5).unwrap();
        assert!(library.is_pseudogene(found.entry));
    }

    #[test]
    fn what_is_far_from_every_allele_has_no_allele() {
        let library = library();
        let far = "CATCATCATCATCATCATCA";
        assert_eq!(library.nearest(far, Some(1), 3), None);
        assert_eq!(library.nearest(far, None, 3), None);
        // Four bases from A*01: found with a limit of four, not of three.
        let four = "TCGTAGGTACCTACGTACGA";
        assert_eq!(library.nearest(four, None, 3), None);
        let found = library.nearest(four, Some(3), 4);
        assert_eq!(name(&library, found), Some(("A*01", 4)));
    }

    #[test]
    fn an_allele_with_an_unread_base_is_nearest_to_what_agrees_beside_it() {
        let library = Library::new(
            Vec::new(),
            vec![
                Allele::new("A*01", "ACGTACGTACGTACGTACGT"),
                Allele::new("A*02", "ACGTTCGTACGNNNNNACGT"),
            ],
            None,
            Path::new("db.fasta"),
        )
        .unwrap();
        // Four bases from A*01, and A*02 as far as the database tells it.
        let read = "ACGTTCGTACGATGTTACGT";
        for first in [0, 1] {
            let neighbours = library.neighbours(first, 10);
            let found = library.nearest_among(read, &neighbours, 5);
            assert_eq!(name(&library, found), Some(("A*02", 0)), "from {first}");
        }
    }

    #[test]
    fn looking_among_the_neighbours_gives_the_answer_of_the_whole_library() {
        // Families of related sequences, some of them twice in the
        // library, and sequences made of them with up to five changes.
        let mut state = 7u64;
        let mut next = move |bound: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % bound
        };
        let change = |bases: &mut Vec<u8>, changes: u64, next: &mut dyn FnMut(u64) -> u64| {
            for _ in 0..changes {
                let at = next(bases.len() as u64) as usize;
                match next(3) {
                    0 => bases[at] = b"ACGT"[next(4) as usize],
                    1 => bases.insert(at, b"ACGT"[next(4) as usize]),
                    _ => {
                        bases.remove(at);
                    }
                }
            }
        };
        let mut alleles: Vec<Allele> = Vec::new();
        for family in 0..3 {
            let founder: Vec<u8> = (0..30).map(|_| b"ACGT"[next(4) as usize]).collect();
            for member in 0..5 {
                let mut bases = founder.clone();
                change(&mut bases, member % 4, &mut next);
                // One of every family has a stretch that was not read, as
                // some alleles of the public databases have.
                if member == 3 {
                    let from = next(bases.len() as u64 - 6) as usize;
                    bases[from..from + 6].fill(b'N');
                }
                let name = format!("F{family}*0{member}");
                alleles.push(Allele::new(&name, std::str::from_utf8(&bases).unwrap()));
            }
        }
        // The last two are pseudogenes, unless they are alleles as well.
        let mut pseudogenes = alleles.split_off(13);
        pseudogenes.retain(|p| alleles.iter().all(|a| a.sequence != p.sequence));
        let library = Library::new(pseudogenes, alleles, None, Path::new("db.fasta")).unwrap();
        let entries = library.entries().len();
        for case in 0..400 {
            let of = next(entries as u64) as usize;
            let mut bases = library.entries()[of].sequence.clone().into_bytes();
            // Reads have a base there.
            for base in bases.iter_mut().filter(|base| **base == b'N') {
                *base = b"ACGT"[next(4) as usize];
            }
            change(&mut bases, next(6), &mut next);
            if case % 20 == 0 {
                bases[4] = b'N';
            }
            let sequence = String::from_utf8(bases).unwrap();
            for (limit, radius) in [(3, 6), (5, 10), (5, 4), (8, 0)] {
                let expected = library.nearest(&sequence, None, limit);
                // Whatever entry it is looked up from.
                for first in [of, next(entries as u64) as usize] {
                    let neighbours = library.neighbours(first, radius);
                    assert_eq!(
                        library.nearest_among(&sequence, &neighbours, limit),
                        expected,
                        "case {case}: {sequence} from entry {first}, limit {limit}, radius {radius}"
                    );
                    assert_eq!(library.nearest(&sequence, Some(first), limit), expected);
                }
            }
        }
    }

    #[test]
    fn an_allele_cannot_also_be_a_pseudogene() {
        let both = |pseudo: Allele| {
            Library::new(
                vec![pseudo],
                vec![Allele::new("A*01", "ACGTACGT")],
                Some(Path::new("pseudo.fasta")),
                Path::new("db.fasta"),
            )
            .unwrap_err()
            .to_string()
        };
        let by_name = both(Allele::new("A*01", "TTTT"));
        assert!(
            by_name.contains("The name 'A*01' is listed both"),
            "{by_name}"
        );
        assert!(by_name.contains("db.fasta") && by_name.contains("pseudo.fasta"));
        let by_sequence = both(Allele::new("P*01", "ACGTACGT"));
        assert!(
            by_sequence.contains("The sequence of the allele 'A*01' (pseudogene 'P*01')"),
            "{by_sequence}"
        );
    }
}
