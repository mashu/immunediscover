//! Where an allele ends in a read.
//!
//! The alleles of the database are looked for without their last bases
//! (`--ignore-end`), so that an allele is found whose end is not the one
//! the database has. Where a read holds such a shortened allele, the end
//! is decided by what follows it, by the first of these rules that
//! applies:
//!
//! 1. A heptamer stands where the database has the end of the allele:
//!    the sequence ends there. This is the usual case. The bases before
//!    the heptamer are those of the read, so an allele whose last bases
//!    differ from the database shows as a sequence of its own.
//! 2. A listed heptamer stands further on, or earlier: the sequence runs
//!    up to the first one after the shortened allele. This is how an
//!    allele that is longer or shorter than the database has it is seen.
//! 3. No heptamer is recognised, but the read holds an allele of the
//!    database unchanged: the read is one of that allele. An allele is
//!    never cut short because its heptamer was not recognised.
//! 4. Seven bases within `--max-heptamer-distance` of a listed heptamer
//!    stand further on: the sequence runs up to the first of them.
//! 5. Otherwise the read does not say where the allele ends, and is not
//!    counted for it.
//!
//! Several shortened alleles can lie at one place of a read: an allele
//! that is a part of a longer one lies wherever the longer one does. They
//! are taken together, and the place gives one sequence.

use std::cmp::Reverse;
use std::collections::HashMap;
use std::path::Path;

use crate::distance::hamming;
use crate::error::{Error, Result};
use crate::seq::search::PatternSet;
use crate::seq::Allele;

pub const HEPTAMER_LENGTH: usize = 7;

/// Whether every letter is one of the four bases.
pub fn is_bases(sequence: &[u8]) -> bool {
    sequence
        .iter()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

/// The heptamers that end an allele.
#[derive(Debug, Clone)]
pub struct Heptamers {
    listed: Vec<[u8; HEPTAMER_LENGTH]>,
    /// Differences allowed between seven bases of a read and a listed
    /// heptamer.
    max_distance: usize,
}

impl Heptamers {
    /// The heptamers `listed` for `chain` in the file `source`.
    pub fn new(listed: &[String], max_distance: usize, source: &Path, chain: &str) -> Result<Self> {
        let mut heptamers: Vec<[u8; HEPTAMER_LENGTH]> = Vec::new();
        for written in listed {
            let heptamer = written.trim().to_ascii_uppercase();
            let Ok(bases) = <[u8; HEPTAMER_LENGTH]>::try_from(heptamer.as_bytes()) else {
                return Err(Error::invalid(format!(
                    "{}: the heptamer '{written}' of {chain} is not {HEPTAMER_LENGTH} bases long",
                    source.display()
                )));
            };
            if !is_bases(&bases) {
                return Err(Error::invalid(format!(
                    "{}: the heptamer '{written}' of {chain} holds a letter other than A, C, G \
                     and T, which stands for no base of a read. Write the heptamers out; \
                     --max-heptamer-distance accepts those that differ from a listed one",
                    source.display()
                )));
            }
            if !heptamers.contains(&bases) {
                heptamers.push(bases);
            }
        }
        if heptamers.is_empty() {
            return Err(Error::invalid(format!(
                "{} lists no heptamers for the chain {chain}: its list is empty",
                source.display()
            )));
        }
        Ok(Heptamers {
            listed: heptamers,
            max_distance,
        })
    }

    /// Fewest differences between a listed heptamer and the seven bases
    /// of `read` from `at`; `None` where the read has no seven bases.
    fn differences_at(&self, read: &[u8], at: usize) -> Option<usize> {
        let bases = read.get(at..at.checked_add(HEPTAMER_LENGTH)?)?;
        self.listed
            .iter()
            .filter_map(|heptamer| hamming(heptamer, bases))
            .min()
    }

    /// The first place from `from` on where seven bases are within
    /// `allowed` differences of a listed heptamer. The last seven bases
    /// of the read are looked at too.
    fn first_from(&self, read: &[u8], from: usize, allowed: usize) -> Option<usize> {
        let places = (read.len() + 1).saturating_sub(HEPTAMER_LENGTH);
        (from..places).find(|&at| {
            self.differences_at(read, at)
                .is_some_and(|differences| differences <= allowed)
        })
    }

    /// The seven bases of `read` from `at`, when they are a heptamer.
    fn at(&self, read: &[u8], at: usize) -> Option<[u8; HEPTAMER_LENGTH]> {
        let differences = self.differences_at(read, at)?;
        if differences > self.max_distance {
            return None;
        }
        read.get(at..at + HEPTAMER_LENGTH)?.try_into().ok()
    }
}

/// By which rule the end of a sequence was decided. The earlier the
/// surer: of two sequences that share bases of a read, the one decided by
/// the earlier rule is what the read shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Rule {
    /// A heptamer stands where the database has the end of the allele.
    DatabaseEnd,
    /// A listed heptamer stands elsewhere after the shortened allele.
    ListedHeptamer,
    /// No heptamer is recognised; the read holds an allele unchanged.
    Unchanged,
    /// Seven bases near a listed heptamer stand after the shortened allele.
    NearHeptamer,
}

/// A sequence found in a read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Found {
    /// Where the sequence lies in the read: its first base, counted from
    /// 0, and one past its last.
    pub span: (usize, usize),
    /// Where the shortened allele lies that led to it, likewise.
    pub searched: (usize, usize),
    /// Which of the sequences looked for that was ([`Searched::found_by`]).
    pub pattern: usize,
    /// The seven bases after the sequence, when they are a heptamer.
    pub heptamer: Option<[u8; HEPTAMER_LENGTH]>,
    rule: Rule,
}

/// What a read shows.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct InRead {
    /// The sequences, in the order they lie in the read.
    pub found: Vec<Found>,
    /// Places with an allele whose end the read does not tell.
    pub without_end: usize,
    /// Sequences left out because they hold a letter that is no base.
    pub other_letters: usize,
}

/// A shortened allele in a read: first base (from 0), one past the last,
/// and which of the sequences looked for it is.
type Occurrence = (usize, usize, usize);

/// The alleles as they are looked for: without the bases that
/// `--ignore-start` and `--ignore-end` leave out.
pub struct Searched {
    patterns: PatternSet,
    /// For every sequence looked for, the alleles it is the shortened
    /// form of, in the order of the database.
    groups: Vec<Vec<u32>>,
    ignore_end: usize,
    /// Alleles that are not looked for: the part that would be looked
    /// for holds a letter that is no base.
    other_letters: Vec<u32>,
}

/// How many names a message lists before it says how many more there are.
const NAMED: usize = 8;

impl Searched {
    /// The alleles of `db`, read from `source`, without `ignore_start`
    /// bases at their start and `ignore_end` at their end.
    pub fn of(
        db: &[Allele],
        ignore_start: usize,
        ignore_end: usize,
        source: &Path,
    ) -> Result<Self> {
        let mut number_of: HashMap<&[u8], usize> = HashMap::new();
        let mut shortened: Vec<&[u8]> = Vec::new();
        let mut groups: Vec<Vec<u32>> = Vec::new();
        let mut other_letters = Vec::new();
        for (number, allele) in db.iter().enumerate() {
            let bases = allele.sequence.as_bytes();
            if bases.len() <= ignore_start.saturating_add(ignore_end) {
                return Err(Error::invalid(format!(
                    "{}: the allele {} has {} bases, and --ignore-start {ignore_start} with \
                     --ignore-end {ignore_end} leave none of them to look for. Lower the two \
                     options, or take the allele out of the database",
                    source.display(),
                    allele.name,
                    bases.len()
                )));
            }
            let part = &bases[ignore_start..bases.len() - ignore_end];
            if !is_bases(part) {
                other_letters.push(number as u32);
                continue;
            }
            let at = *number_of.entry(part).or_insert_with(|| {
                shortened.push(part);
                groups.push(Vec::new());
                shortened.len() - 1
            });
            groups[at].push(number as u32);
        }
        if shortened.is_empty() {
            return Err(Error::invalid(format!(
                "{}: every allele holds a letter other than A, C, G and T in the part that is \
                 looked for, so none of them can lie in a read. Give a database with the \
                 sequences written out",
                source.display()
            )));
        }
        Ok(Searched {
            patterns: PatternSet::new(shortened)?,
            groups,
            ignore_end,
            other_letters,
        })
    }

    /// What is said about the alleles before the reads are gone through.
    pub fn messages(&self, db: &[Allele]) -> Vec<String> {
        let mut messages = Vec::new();
        if !self.other_letters.is_empty() {
            let mut names: Vec<&str> = self
                .other_letters
                .iter()
                .take(NAMED)
                .map(|&allele| db[allele as usize].name.as_str())
                .collect();
            let more = self.other_letters.len().saturating_sub(NAMED);
            let and_more = format!("and {more} more");
            if more > 0 {
                names.push(&and_more);
            }
            messages.push(format!(
                "{} of {} alleles are not looked for, because the part of them that is looked \
                 for holds letters other than A, C, G and T and cannot lie in a read: {}",
                self.other_letters.len(),
                db.len(),
                names.join(", ")
            ));
        }
        messages
    }

    /// The alleles whose shortened form is the sequence `pattern` that
    /// was looked for.
    pub fn found_by(&self, pattern: usize) -> &[u32] {
        &self.groups[pattern]
    }

    /// The sequences `read` shows.
    pub fn in_read(&self, db: &[Allele], heptamers: &Heptamers, read: &str) -> InRead {
        let bases = read.as_bytes();
        let mut occurrences: Vec<Occurrence> = Vec::new();
        self.patterns.each_occurrence(bases, |pattern, start, end| {
            occurrences.push((start, end, pattern))
        });
        let mut in_read = InRead::default();
        if occurrences.is_empty() {
            return in_read;
        }
        // From left to right, and of those that start together the
        // longest first: whatever holds an occurrence comes before it.
        occurrences.sort_unstable_by(|a, b| (a.0, b.1, a.2).cmp(&(b.0, a.1, b.2)));
        let mut candidates: Vec<Found> = Vec::new();
        let mut first = 0;
        while first < occurrences.len() {
            // A place: an occurrence that lies in no other, and those
            // that lie in it.
            let reach = occurrences[first].1;
            let mut next = first + 1;
            while next < occurrences.len() && occurrences[next].1 <= reach {
                next += 1;
            }
            match self.end_at(db, heptamers, bases, &occurrences[first..next]) {
                Some(found) => candidates.push(found),
                None => in_read.without_end += 1,
            }
            first = next;
        }
        // Two sequences that share bases of the read are two accounts of
        // one gene: the surer stays, and of two equally sure the longer.
        candidates
            .sort_by_key(|found| (found.rule, Reverse(found.span.1 - found.span.0), found.span));
        let mut kept: Vec<Found> = Vec::new();
        for candidate in candidates {
            let apart = |other: &Found| {
                candidate.span.1 <= other.span.0 || other.span.1 <= candidate.span.0
            };
            if kept.iter().all(apart) {
                kept.push(candidate);
            }
        }
        kept.sort_by_key(|found| found.span);
        // A read counts once for a sequence, and a sequence with a letter
        // that is no base is not one.
        let mut seen: Vec<&[u8]> = Vec::new();
        kept.retain(|found| {
            let sequence = &bases[found.span.0..found.span.1];
            if !is_bases(sequence) {
                in_read.other_letters += 1;
                return false;
            }
            if seen.contains(&sequence) {
                return false;
            }
            seen.push(sequence);
            true
        });
        in_read.found = kept;
        in_read
    }

    /// The sequence at one place of a read: `place` holds the shortened
    /// alleles that lie there, the one that holds the others first.
    fn end_at(
        &self,
        db: &[Allele],
        heptamers: &Heptamers,
        read: &[u8],
        place: &[Occurrence],
    ) -> Option<Found> {
        let found = |rule: Rule, (start, end, pattern): Occurrence, last: usize| Found {
            span: (start, last),
            searched: (start, end),
            pattern,
            heptamer: heptamers.at(read, last),
            rule,
        };
        // 1. Where the database has the end of an allele that lies here:
        //    a listed heptamer first, then one near a listed heptamer.
        let mut allowed = vec![0];
        if heptamers.max_distance > 0 {
            allowed.push(heptamers.max_distance);
        }
        for allowed in allowed {
            for &occurrence in place {
                let last = occurrence.1 + self.ignore_end;
                if heptamers
                    .differences_at(read, last)
                    .is_some_and(|differences| differences <= allowed)
                {
                    return Some(found(Rule::DatabaseEnd, occurrence, last));
                }
            }
        }
        // 2. The first listed heptamer after the longest of them.
        let longest = place[0];
        if let Some(last) = heptamers.first_from(read, longest.1, 0) {
            return Some(found(Rule::ListedHeptamer, longest, last));
        }
        // 3. An allele of the database, unchanged: the longest.
        let unchanged = place
            .iter()
            .filter(|&&(_, end, pattern)| {
                read.get(end..end + self.ignore_end).is_some_and(|ends| {
                    self.groups[pattern]
                        .iter()
                        .any(|&allele| db[allele as usize].sequence.as_bytes().ends_with(ends))
                })
            })
            .max_by_key(|&&(start, end, _)| (end - start, Reverse(start)));
        if let Some(&occurrence) = unchanged {
            return Some(found(
                Rule::Unchanged,
                occurrence,
                occurrence.1 + self.ignore_end,
            ));
        }
        // 4. The first seven bases near a listed heptamer, the nearest
        //    number of differences first.
        (1..=heptamers.max_distance).find_map(|allowed| {
            heptamers
                .first_from(read, longest.1, allowed)
                .map(|last| found(Rule::NearHeptamer, longest, last))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn heptamers(max_distance: usize) -> Heptamers {
        Heptamers::new(
            &["CACAGTG".to_string(), "cacaatg".to_string()],
            max_distance,
            Path::new("heptamers.json"),
            "IGHV",
        )
        .unwrap()
    }

    #[test]
    fn a_listed_heptamer_is_found_before_a_nearer_one_that_is_not() {
        // The bases from the second on are one difference from a
        // heptamer, those from the tenth on are a heptamer.
        let read = b"TCACTGTGGCACAGTGAAAA";
        assert_eq!(heptamers(1).first_from(read, 0, 0), Some(9));
        assert_eq!(heptamers(1).first_from(read, 0, 1), Some(1));
        assert_eq!(heptamers(1).first_from(b"TCACTGTGGAAAAAAAA", 0, 0), None);
    }

    #[test]
    fn the_last_seven_bases_of_a_read_are_looked_at() {
        assert_eq!(heptamers(0).first_from(b"AACACAGTG", 0, 0), Some(2));
        assert_eq!(heptamers(1).first_from(b"CACAGT", 0, 1), None);
        assert_eq!(heptamers(0).first_from(b"AACACAGTGA", 3, 0), None);
        // Listed in lower case, found in the upper case of the reads.
        assert_eq!(heptamers(0).first_from(b"AACACAATG", 0, 0), Some(2));
    }

    #[test]
    fn a_list_that_cannot_be_used_is_refused() {
        let refused = |listed: &[&str]| {
            let listed: Vec<String> = listed.iter().map(|h| h.to_string()).collect();
            Heptamers::new(&listed, 1, Path::new("list.json"), "IGKV")
                .unwrap_err()
                .to_string()
        };
        assert!(refused(&["CACAGTG", "CACAG"])
            .contains("list.json: the heptamer 'CACAG' of IGKV is not 7 bases long"));
        assert!(refused(&["CACNGTG"]).contains("holds a letter other than A, C, G and T"));
        assert!(refused(&[]).contains("list.json lists no heptamers for the chain IGKV"));
    }

    /// An allele of 20 bases, and the same with another end.
    const FIRST: &str = "GGATCCGATTACAGGCTTAA";
    const OTHER_END: &str = "GGATCCGATTACAGGCGGCC";

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHV1-1*01", FIRST),
            Allele::new("IGHV1-1*02", OTHER_END),
        ]
    }

    /// The sequences a read shows, with their heptamers.
    fn shown(
        db: &[Allele],
        ignore: (usize, usize),
        max_distance: usize,
        read: &str,
    ) -> Vec<(String, String)> {
        let searched = Searched::of(db, ignore.0, ignore.1, Path::new("db.fasta")).unwrap();
        searched
            .in_read(db, &heptamers(max_distance), read)
            .found
            .iter()
            .map(|found| {
                (
                    read[found.span.0..found.span.1].to_string(),
                    found
                        .heptamer
                        .map(|bases| String::from_utf8_lossy(&bases).into_owned())
                        .unwrap_or_default(),
                )
            })
            .collect()
    }

    fn one(sequence: &str, heptamer: &str) -> Vec<(String, String)> {
        vec![(sequence.to_string(), heptamer.to_string())]
    }

    #[test]
    fn alleles_with_one_shortened_form_give_one_sequence() {
        let db = db();
        // The two alleles are the same without their last four bases, so
        // both are found in a read of either. The read is one sequence.
        for allele in [FIRST, OTHER_END] {
            let read = format!("TT{allele}CACAGTGTTT");
            assert_eq!(shown(&db, (0, 4), 1, &read), one(allele, "CACAGTG"));
        }
    }

    #[test]
    fn the_bases_before_the_heptamer_are_those_of_the_read() {
        let db = db();
        // The last base is another: a sequence of its own.
        let read = "TTGGATCCGATTACAGGCTTACCACAGTGTTT";
        assert_eq!(
            shown(&db, (0, 4), 1, read),
            one("GGATCCGATTACAGGCTTAC", "CACAGTG")
        );
        // Three bases more before the heptamer, two bases fewer.
        let longer = format!("TT{FIRST}TGACACAGTGTTT");
        assert_eq!(
            shown(&db, (0, 4), 1, &longer),
            one("GGATCCGATTACAGGCTTAATGA", "CACAGTG")
        );
        let shorter = "TTGGATCCGATTACAGGCTTCACAGTGTTT";
        assert_eq!(
            shown(&db, (0, 4), 1, shorter),
            one("GGATCCGATTACAGGCTT", "CACAGTG")
        );
    }

    #[test]
    fn an_allele_is_not_cut_short_where_no_heptamer_is_recognised() {
        let db = db();
        // The read ends with the allele; seven bases follow that are two
        // differences from a heptamer; nothing like a heptamer follows.
        for after in ["", "CTCAGTCTTTTTTTT", "TTTTTTTTTTTT"] {
            let read = format!("TT{FIRST}{after}");
            assert_eq!(shown(&db, (0, 4), 1, &read), one(FIRST, ""), "{after}");
        }
        // An end the database does not have, and no heptamer: the read
        // does not say where the allele ends.
        let searched = Searched::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        let unknown = searched.in_read(&db, &heptamers(1), "TTGGATCCGATTACAGGCACGTTTTTTTTTT");
        assert!(unknown.found.is_empty());
        assert_eq!(unknown.without_end, 1);
    }

    #[test]
    fn the_heptamer_where_the_database_has_the_end_comes_before_one_further_on() {
        let db = db();
        // One difference from a heptamer after the allele, and a listed
        // heptamer ten bases on.
        let read = format!("TT{FIRST}CACTGTGTTTTTTTTTTCACAGTGTT");
        assert_eq!(shown(&db, (0, 4), 1, &read), one(FIRST, "CACTGTG"));
        // Held to listed heptamers only, the sequence runs up to the
        // listed one.
        let long = format!("{FIRST}CACTGTGTTTTTTTTTT");
        assert_eq!(shown(&db, (0, 4), 0, &read), one(&long, "CACAGTG"));
    }

    #[test]
    fn seven_bases_near_a_heptamer_end_a_sequence_that_is_not_in_the_database() {
        let db = db();
        // An end the database does not have, then one difference from a
        // heptamer.
        let read = "TTGGATCCGATTACAGGCACCACTGTGTTTTTTTTTT";
        assert_eq!(
            shown(&db, (0, 4), 1, read),
            one("GGATCCGATTACAGGCAC", "CACTGTG")
        );
        assert_eq!(shown(&db, (0, 4), 0, read), vec![]);
    }

    #[test]
    fn at_one_place_the_longest_allele_gives_the_sequence() {
        // The second allele is the first without its first three bases
        // and its last two.
        let db = vec![
            Allele::new("IGHV1-1*01", FIRST),
            Allele::new("IGHV1-1*03", &FIRST[3..18]),
        ];
        let read = format!("TT{FIRST}CACAGTGTTT");
        assert_eq!(shown(&db, (0, 4), 1, &read), one(FIRST, "CACAGTG"));
        // A read that ends as the shorter allele does is a read of it.
        let read = format!("TT{}CACAGTGTTT", &FIRST[..18]);
        assert_eq!(shown(&db, (0, 4), 1, &read), one(&FIRST[3..18], "CACAGTG"));
    }

    #[test]
    fn a_sequence_with_a_letter_that_is_no_base_is_left_out() {
        let db = db();
        let searched = Searched::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        let in_read = searched.in_read(&db, &heptamers(1), "TTGGATCCGATTACAGGCTNAACACAGTGTT");
        assert!(in_read.found.is_empty());
        assert_eq!(in_read.other_letters, 1);
        // An allele with such a letter in the part that is looked for is
        // not looked for; one with it in the last bases is.
        let db = vec![
            Allele::new("IGHV1-1*01", FIRST),
            Allele::new("IGHV2-1*01", "ACGTNACGTACGTACGTAAA"),
            Allele::new("IGHV3-1*01", "TTGACCATGACCATGACCNA"),
        ];
        let searched = Searched::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        assert_eq!(
            searched.messages(&db),
            [
                "1 of 3 alleles are not looked for, because the part of them that is looked for \
              holds letters other than A, C, G and T and cannot lie in a read: IGHV2-1*01"
            ]
        );
        // The read cannot hold the N: it shows a sequence of its own.
        let read = "TTGACCATGACCATGACCGACACAGTGTT";
        assert_eq!(
            shown(&db, (0, 4), 1, read),
            one("TTGACCATGACCATGACCGA", "CACAGTG")
        );
    }

    #[test]
    fn an_allele_too_short_for_what_is_left_out_is_refused() {
        let refused = Searched::of(&db(), 12, 8, Path::new("db.fasta"))
            .err()
            .unwrap()
            .to_string();
        assert!(refused.contains(
            "db.fasta: the allele IGHV1-1*01 has 20 bases, and --ignore-start 12 with \
             --ignore-end 8 leave none of them to look for"
        ));
    }
}
