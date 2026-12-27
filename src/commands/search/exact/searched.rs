//! Which alleles of the database are looked for in the reads, and which
//! of them a read shows at a place.

use super::beside::shown_at;
use crate::commands::search::{not_looked_for, some_of};
use crate::error::{Error, Result};
use crate::logging::{counted, with_thousands};
use crate::seq::looked_for::LookedFor;
use crate::seq::{Allele, GeneType};

/// The alleles of a database that are looked for in the reads, each as
/// it stands there ([`LookedFor`]).
///
/// Not every allele can be told in a read. One that holds a letter other
/// than A, C, G and T says nothing certain at that place, and never lies
/// unchanged in a read: it is not looked for. Alleles with the same
/// sequence are one thing to a read: it is counted once, for the first of
/// them in the database. And a place of a read is one thing: of alleles
/// that lie there one inside the other, or overlapping, the read counts
/// for one: the longest, unless the recombination signal stands beside a
/// shorter one ([`shown_at`]).
pub struct Searched {
    looked_for: LookedFor,
    gene: GeneType,
}

/// What becomes of an allele of the database in the search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fate {
    /// It is looked for, and counted under its own name.
    Own,
    /// A read that shows it is counted under the name of this allele,
    /// which has the same sequence and stands before it.
    As(usize),
    /// It is not looked for.
    NotLookedFor,
}

impl Searched {
    /// The alleles of a database of genes of the type `gene`.
    pub fn of(db: &[Allele], gene: GeneType) -> Result<Self> {
        let looked_for = LookedFor::of(db.iter().map(|allele| allele.sequence.as_bytes()))?;
        if looked_for.is_empty() && !db.is_empty() {
            return Err(Error::invalid(
                "every allele of the database holds a letter other than A, C, G and T, so none of them can lie unchanged in a read. Give a database with the sequences written out",
            ));
        }
        Ok(Searched { looked_for, gene })
    }

    /// What becomes of allele `number` of the database.
    pub fn fate(&self, number: usize) -> Fate {
        let first = self
            .looked_for
            .sequence_of(number)
            .and_then(|sequence| self.looked_for.first_of(sequence));
        match first {
            None => Fate::NotLookedFor,
            Some(first) if first == number => Fate::Own,
            Some(first) => Fate::As(first),
        }
    }

    /// What is said of the alleles that are not looked for under their
    /// own name: one line for each of the two reasons, if it applies.
    pub fn messages(&self, db: &[Allele]) -> Vec<String> {
        let mut messages: Vec<String> = not_looked_for(db, &self.looked_for, "they hold")
            .into_iter()
            .collect();
        let same_sequence: Vec<String> = db
            .iter()
            .enumerate()
            .filter_map(|(number, allele)| match self.fate(number) {
                Fate::As(first) => Some(format!("{} (as {})", allele.name, db.get(first)?.name)),
                _ => None,
            })
            .collect();
        if !same_sequence.is_empty() {
            messages.push(format!(
                "{} of {} alleles have the sequence of an allele that stands before them in the database. A read cannot tell them apart: it is counted once, under the name of the first: {}",
                same_sequence.len(),
                db.len(),
                some_of(same_sequence)
            ));
        }
        messages
    }

    /// The alleles a read shows, in the order of the database, each where
    /// it lies first: `(allele, start, end)`, the places counted from 0
    /// and the end not included.
    ///
    /// Where an allele lies, every shorter allele that is a part of it
    /// lies as well. The read shows the longer one, unless the
    /// recombination signal says that the gene ends where the shorter
    /// one does ([`shown_at`]).
    pub(super) fn in_read(&self, read: &str) -> impl Iterator<Item = Place> + '_ {
        self.shown_in(read).places.into_iter()
    }

    /// The alleles a read shows ([`Searched::in_read`]), and those that lie
    /// in it and are not counted.
    pub(super) fn shown_in(&self, read: &str) -> InRead {
        let found = self
            .looked_for
            .patterns()
            .occurrences_shown(read.as_bytes(), |place| shown_at(read, place, self.gene));
        // A sequence is counted for the first allele that has it.
        let allele = |sequence: usize| self.looked_for.first_of(sequence);
        let places = found
            .occurrences
            .into_iter()
            .filter_map(|hit| Some((allele(hit.pattern)?, hit.start, hit.end)))
            .collect();
        let overlapped = found
            .overlapped
            .into_iter()
            .filter_map(|(counted, not)| Some((allele(counted)?, allele(not)?)))
            .collect();
        let by_chance = found.not_shown.into_iter().filter_map(allele).collect();
        InRead {
            places,
            overlapped,
            by_chance,
        }
    }
}

/// What is said of alleles that lie in reads where no gene is: `alleles`
/// with the number of reads.
pub(super) fn by_chance_message(db: &[Allele], alleles: &[(usize, usize)]) -> String {
    format!(
        "Not counted where they stand without a recombination signal on either side, as so few bases lie in a read by chance: {}",
        some_of(alleles.iter().map(|&(allele, reads)| {
            let allele = &db[allele];
            format!(
                "{} ({} bases, in {})",
                allele.name,
                allele.sequence.len(),
                counted(reads, "read", "reads")
            )
        }))
    )
}

/// What is said of reads that hold two alleles overlapping at one place:
/// `pairs` are `(counted, not counted)` with the number of reads.
pub(super) fn overlap_message(db: &[Allele], reads: usize, pairs: &[(Overlap, usize)]) -> String {
    let mut pairs = pairs.to_vec();
    // The pairs with the most reads first, then in the order of the database.
    pairs.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let named = pairs.iter().map(|&((counted, not), reads)| {
        format!(
            "{} and not {} ({})",
            db[counted].name,
            db[not].name,
            if reads == 1 {
                "1 read".to_string()
            } else {
                format!("{} reads", with_thousands(reads))
            }
        )
    });
    format!(
        "{} two database sequences that overlap at one place of the read, neither inside the other. A read is one molecule there, so it is counted for one of them: the longer, or the one that begins first when they are equally long. Counted: {}. Two sequences that overlap like this are parts of one sequence, cut at different ends; a read that holds both cannot tell which it is, so check these entries of the database",
        if reads == 1 {
            "1 read holds".to_string()
        } else {
            format!("{} reads hold", with_thousands(reads))
        },
        some_of(named)
    )
}

/// An allele in a read: `(allele, start, end)`, counted from 0, the end
/// not included.
pub(super) type Place = (usize, usize, usize);

/// Two alleles that overlap at a place of a read, neither inside the
/// other: `(counted, not counted)`.
pub(super) type Overlap = (usize, usize);

/// The alleles that lie in a read.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct InRead {
    /// Those it shows.
    pub(super) places: Vec<Place>,
    /// The pairs that overlap: the read is one molecule there and counts
    /// for the longer of the two.
    pub(super) overlapped: Vec<Overlap>,
    /// Those that lie only where no gene is ([`super::beside`]).
    pub(super) by_chance: Vec<usize>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn db(alleles: &[(&str, &str)]) -> Vec<Allele> {
        alleles
            .iter()
            .map(|(name, sequence)| Allele::new(*name, *sequence))
            .collect()
    }

    fn shown(searched: &Searched, db: &[Allele], read: &str) -> Vec<(String, usize, usize)> {
        searched
            .in_read(read)
            .map(|(allele, start, end)| (db[allele].name.clone(), start, end))
            .collect()
    }

    #[test]
    fn a_read_shows_the_longest_allele_at_a_place() {
        // *02 is *01 with three more bases; *03 is a part of both.
        let db = db(&[
            ("G*01", "ACGTACGGTT"),
            ("G*02", "ACGTACGGTTCAG"),
            ("G*03", "GTACGG"),
            ("H*01", "TTTTGGGG"),
        ]);
        let searched = Searched::of(&db, GeneType::V).unwrap();
        let names = |read: &str| -> Vec<String> {
            shown(&searched, &db, read)
                .into_iter()
                .map(|hit| hit.0)
                .collect()
        };
        assert_eq!(names("CCACGTACGGTTCAGCC"), ["G*02"]);
        assert_eq!(names("CCACGTACGGTTCACC"), ["G*01"]);
        assert_eq!(names("CCGTACGGCC"), ["G*03"]);
        // Two alleles at two places of a read both count.
        assert_eq!(names("ACGTACGGTTCAGAATTTTGGGG"), ["G*02", "H*01"]);
        // The shorter allele on its own after the longer one: both. The
        // longer one takes the first 13 bases; two bases on, the shorter
        // one has its 10 bases to itself.
        assert_eq!(
            shown(&searched, &db, "ACGTACGGTTCAGAAACGTACGGTTAA"),
            [("G*01".to_string(), 15, 25), ("G*02".to_string(), 0, 13)]
        );
        // The signal does not stand behind the longer allele here, but
        // not behind the shorter one either.
        assert_eq!(names("CCACGTACGGTTCAGCACAGTG"), ["G*02"]);
        // Here it stands behind the shorter one: its last base and the
        // heptamer spell the end of the longer one.
        assert_eq!(names("CCACGTACGGTTCACAGTGCC"), ["G*01"]);
        assert!(searched.messages(&db).is_empty());
        assert!((0..4).all(|allele| searched.fate(allele) == Fate::Own));
    }

    #[test]
    fn an_allele_with_a_letter_that_is_no_base_is_not_looked_for() {
        let db = db(&[("G*01", "ACGTNCGGTT"), ("G*02", "ACGTACGGTT")]);
        let searched = Searched::of(&db, GeneType::V).unwrap();
        // The read holds an N where the allele does: N stands for a base
        // that is not known, in either, and they are not known to agree.
        assert!(shown(&searched, &db, "CCACGTNCGGTTCC").is_empty());
        assert_eq!(shown(&searched, &db, "CCACGTACGGTTCC").len(), 1);
        assert_eq!(searched.fate(0), Fate::NotLookedFor);
        assert_eq!(searched.fate(1), Fate::Own);
        assert_eq!(
            searched.messages(&db),
            ["1 of 2 alleles are not looked for, because they hold letters other than A, C, G and T and cannot lie unchanged in a read: G*01"]
        );
        // A database of such alleles alone has nothing to look for.
        let error = Searched::of(&db[..1], GeneType::V)
            .err()
            .unwrap()
            .to_string();
        assert!(error.contains("every allele of the database"), "{error}");
    }

    #[test]
    fn alleles_with_one_sequence_are_counted_once_under_the_first_name() {
        let db = db(&[
            ("G*02", "ACGTACGGTT"),
            ("H*01", "TTTTGGGG"),
            ("G*01", "ACGTACGGTT"),
        ]);
        let searched = Searched::of(&db, GeneType::V).unwrap();
        // The allele lies in the bases 3 to 12 of the read.
        assert_eq!(
            shown(&searched, &db, "CCACGTACGGTTCC"),
            [("G*02".to_string(), 2, 12)]
        );
        assert_eq!(searched.fate(0), Fate::Own);
        assert_eq!(searched.fate(2), Fate::As(0));
        let messages = searched.messages(&db);
        assert_eq!(messages.len(), 1);
        assert!(
            messages[0].contains("under the name of the first: G*01 (as G*02)"),
            "{messages:?}"
        );
    }
}
