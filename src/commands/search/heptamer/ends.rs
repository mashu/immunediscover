//! Where an allele ends in a read.
//!
//! The alleles of the database are looked for without their last bases
//! (`--ignore-end`), so that an allele is found whose end is not the one
//! the database has. Where a read holds such a shortened allele, the end
//! is decided by what follows it, by the first of these rules that
//! applies:
//!
//! 1. A heptamer stands where the database has the end of an allele that
//!    lies here: the sequence ends there. This is the usual case. The
//!    bases before the heptamer are those of the read, so an allele whose
//!    last bases differ from the database shows as a sequence of its own.
//!    Of several such ends, the one whose seven bases are nearest to a
//!    listed heptamer, and of equally near ones that of the longest
//!    allele. Two places that share bases cannot both be the heptamer:
//!    where seven bases nearer to a listed one overlap those at the end of
//!    the database, they are the heptamer, and the sequence ends there.
//! 2. A listed heptamer stands further on, or earlier: the sequence runs
//!    up to the first one after the shortened allele that is within
//!    [`REACH`] of the end of the database. This is how an allele that is
//!    longer or shorter than the database has it is seen.
//! 3. No heptamer is recognised, but the read holds an allele of the
//!    database unchanged: the read is one of that allele. An allele is
//!    never cut short because its heptamer was not recognised.
//! 4. Seven bases within `--max-heptamer-distance` of a listed heptamer
//!    stand elsewhere within the same reach: the sequence runs up to the
//!    nearest of them, and of equally near ones to the first.
//! 5. Otherwise the read does not say where the allele ends, and is not
//!    counted for it.
//!
//! Several shortened alleles can lie at one place of a read: an allele
//! that is a part of a longer one lies wherever the longer one does. They
//! are taken together ([`PatternSet::places`]), and the place gives one
//! sequence.
//!
//! Seven bases of a read are compared with a listed heptamer base by
//! base ([`agree`]): a base that was not read agrees with none.
//!
//! [`PatternSet::places`]: crate::seq::search::PatternSet::places

use std::cmp::Reverse;
use std::ops::Range;
use std::path::Path;

use crate::commands::search::not_looked_for;
use crate::distance::agree;
use crate::error::{Error, Result};
use crate::seq::dna::only_bases;
use crate::seq::looked_for::LookedFor;
use crate::seq::search::Occurrence;
use crate::seq::Allele;

pub const HEPTAMER_LENGTH: usize = 7;

/// The seven bases of a heptamer.
pub type Heptamer = [u8; HEPTAMER_LENGTH];

/// Bases of the shorter of the two spacers of a recombination signal, the
/// one behind the V genes of kappa; it is 23 behind those of the heavy
/// chain and of lambda.
const SHORTEST_SPACER: usize = 12;

/// How many bases behind the end the database gives an allele a heptamer
/// is still taken for the end of that allele.
///
/// Derived: where the database is right, the signal of the gene begins at
/// that end, and its heptamer and its spacer fill the next bases, 19 at
/// least. A gene that ended still further out would have a whole heptamer
/// and spacer of a signal for its last bases. Weighed against what is
/// lost and gained: the alleles of one gene end at most two bases apart
/// (in the 561 V alleles of KIARVA), so that the reach also holds entries
/// of a database whose last bases are missing, up to 19 of them; and in
/// random bases one of the heptamers that are built in stands within 19
/// bases in one of 170 (heavy chain) to one of 110 (lambda), but within
/// the 100 bases a read may show behind the gene in one of 35 to one of
/// 23. A read whose heptamer lies further out is one of an allele that it
/// holds unchanged, or does not say where the allele ends.
const REACH: usize = HEPTAMER_LENGTH + SHORTEST_SPACER;

/// The heptamers that end an allele.
#[derive(Debug, Clone)]
pub struct Heptamers {
    listed: Vec<Heptamer>,
    /// Bases of seven that may differ from a listed heptamer.
    max_distance: usize,
}

impl Heptamers {
    /// The heptamers `listed` for `chain` in the file `source`.
    pub fn new(listed: &[String], max_distance: usize, source: &Path, chain: &str) -> Result<Self> {
        let mut heptamers: Vec<Heptamer> = Vec::new();
        for written in listed {
            let heptamer = written.trim().to_ascii_uppercase();
            let Ok(bases) = Heptamer::try_from(heptamer.as_bytes()) else {
                return Err(Error::invalid(format!(
                    "{}: the heptamer '{written}' of {chain} is not {HEPTAMER_LENGTH} bases long",
                    source.display()
                )));
            };
            if !only_bases(&bases) {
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

    /// In how many of their places the seven bases of `read` from `at`
    /// are not the bases of the listed heptamer nearest to them; `None`
    /// where the read has no seven bases.
    fn apart_at(&self, read: &[u8], at: usize) -> Option<usize> {
        let bases = read.get(at..at.checked_add(HEPTAMER_LENGTH)?)?;
        self.listed
            .iter()
            .map(|heptamer| {
                heptamer
                    .iter()
                    .zip(bases)
                    .filter(|&(&listed, &read)| !agree(listed, read))
                    .count()
            })
            .min()
    }

    /// The places `among` where the read has seven bases. The last seven
    /// bases of the read are among them.
    fn places(read: &[u8], among: Range<usize>) -> Range<usize> {
        let end = (read.len() + 1).saturating_sub(HEPTAMER_LENGTH);
        among.start..among.end.min(end)
    }

    /// The first of the places `among` where a listed heptamer stands.
    fn first_listed(&self, read: &[u8], among: Range<usize>) -> Option<usize> {
        Self::places(read, among).find(|&at| self.apart_at(read, at) == Some(0))
    }

    /// The one of the places `among` whose seven bases are nearest to a
    /// listed heptamer, with how far they are apart, when that is within
    /// the distance allowed; of equally near places the first.
    fn nearest(&self, read: &[u8], among: Range<usize>) -> Option<(usize, usize)> {
        Self::places(read, among)
            .filter_map(|at| Some((self.apart_at(read, at)?, at)))
            .filter(|&(apart, _)| apart <= self.max_distance)
            .min()
    }

    /// The seven bases of `read` from `at`, when they are a heptamer.
    fn at(&self, read: &[u8], at: usize) -> Option<Heptamer> {
        let apart = self.apart_at(read, at)?;
        if apart > self.max_distance {
            return None;
        }
        read.get(at..at.checked_add(HEPTAMER_LENGTH)?)?
            .try_into()
            .ok()
    }
}

/// By which rule the end of a sequence was decided. The earlier the
/// surer: of two sequences that share bases of a read, the one decided by
/// the earlier rule is what the read shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Rule {
    /// A heptamer stands where the database has the end of the allele.
    DatabaseEnd,
    /// A listed heptamer stands elsewhere near that end.
    ListedHeptamer,
    /// No heptamer is recognised; the read holds an allele unchanged.
    Unchanged,
    /// Seven bases near a listed heptamer stand elsewhere near that end.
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
    /// Which of the sequences looked for that was ([`Shortened::found_by`]).
    pub pattern: usize,
    /// The seven bases after the sequence, when they are a heptamer.
    pub heptamer: Option<Heptamer>,
    rule: Rule,
}

impl Found {
    fn bases(&self) -> usize {
        self.span.1.saturating_sub(self.span.0)
    }

    /// Whether the two share no base of the read.
    fn apart_from(&self, other: &Found) -> bool {
        self.span.1 <= other.span.0 || other.span.1 <= self.span.0
    }
}

/// What a read shows.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct InRead {
    /// The sequences, in the order they lie in the read.
    pub found: Vec<Found>,
    /// Places with an allele whose end the read does not tell.
    pub without_end: usize,
    /// Sequences left out because one of their bases was not read (an N).
    pub unread: usize,
}

/// The alleles as they are looked for: without the bases that
/// `--ignore-start` and `--ignore-end` leave out ([`LookedFor`]).
pub struct Shortened {
    looked_for: LookedFor,
    ignore_end: usize,
}

/// Whether `allele` ends with the bases `ends`, base for base.
fn ends_with(allele: &[u8], ends: &[u8]) -> bool {
    allele
        .len()
        .checked_sub(ends.len())
        .and_then(|from| allele.get(from..))
        .is_some_and(|last| last.iter().zip(ends).all(|(&a, &b)| agree(a, b)))
}

impl Shortened {
    /// The alleles of `db`, read from `source`, without `ignore_start`
    /// bases at their start and `ignore_end` at their end.
    pub fn of(
        db: &[Allele],
        ignore_start: usize,
        ignore_end: usize,
        source: &Path,
    ) -> Result<Self> {
        let mut parts: Vec<&[u8]> = Vec::with_capacity(db.len());
        for allele in db {
            let bases = allele.sequence.as_bytes();
            let part = bases
                .len()
                .checked_sub(ignore_end)
                .and_then(|end| bases.get(ignore_start..end))
                .filter(|part| !part.is_empty());
            let Some(part) = part else {
                return Err(Error::invalid(format!(
                    "{}: the allele {} has {} bases, and --ignore-start {ignore_start} with \
                     --ignore-end {ignore_end} leave none of them to look for. Lower the two \
                     options, or take the allele out of the database",
                    source.display(),
                    allele.name,
                    bases.len()
                )));
            };
            parts.push(part);
        }
        let looked_for = LookedFor::of(parts)?;
        if looked_for.is_empty() {
            return Err(Error::invalid(format!(
                "{}: every allele holds a letter other than A, C, G and T in the part that is \
                 looked for, so none of them can lie in a read. Give a database with the \
                 sequences written out",
                source.display()
            )));
        }
        Ok(Shortened {
            looked_for,
            ignore_end,
        })
    }

    /// What is said about the alleles before the reads are gone through.
    pub fn messages(&self, db: &[Allele]) -> Vec<String> {
        not_looked_for(
            db,
            &self.looked_for,
            "the part of them that is looked for holds",
        )
        .into_iter()
        .collect()
    }

    /// The alleles whose shortened form is the sequence `pattern` that
    /// was looked for.
    pub fn found_by(&self, pattern: usize) -> &[usize] {
        self.looked_for.alleles_of(pattern)
    }

    /// The sequences `read` shows.
    pub fn in_read(&self, db: &[Allele], heptamers: &Heptamers, read: &[u8]) -> InRead {
        let mut in_read = InRead::default();
        let mut candidates: Vec<Found> = Vec::new();
        for place in self.looked_for.patterns().places(read).iter() {
            match self.end_at(db, heptamers, read, place) {
                Some(found) => candidates.push(found),
                None => in_read.without_end += 1,
            }
        }
        // Two sequences that share bases of the read are two accounts of
        // one gene: the surer stays, and of two equally sure the longer.
        candidates.sort_by_key(|found| (found.rule, Reverse(found.bases()), found.span));
        let mut kept: Vec<Found> = Vec::new();
        for candidate in candidates {
            if kept.iter().all(|other| candidate.apart_from(other)) {
                kept.push(candidate);
            }
        }
        kept.sort_by_key(|found| found.span);
        // A read counts once for a sequence, and a sequence with a base
        // that was not read is not one.
        let mut seen: Vec<&[u8]> = Vec::new();
        kept.retain(|found| {
            let Some(sequence) = read.get(found.span.0..found.span.1) else {
                return false;
            };
            if !only_bases(sequence) {
                in_read.unread += 1;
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
        let found = |rule: Rule, occurrence: &Occurrence, last: usize| Found {
            span: (occurrence.start, last),
            searched: (occurrence.start, occurrence.end),
            pattern: occurrence.pattern,
            heptamer: heptamers.at(read, last),
            rule,
        };
        // Where the database has the end of the allele of an occurrence.
        let database_end = |occurrence: &Occurrence| occurrence.end.checked_add(self.ignore_end);
        // 1. A heptamer where the database has the end of an allele that
        //    lies here: the nearest to a listed one, and of equally near
        //    ones that of the longest allele (the one that holds the
        //    others), then of the one that begins first.
        let at_database_end = place
            .iter()
            .filter_map(|occurrence| {
                let last = database_end(occurrence)?;
                let apart = heptamers.apart_at(read, last)?;
                (apart <= heptamers.max_distance).then_some((apart, occurrence, last))
            })
            .min_by_key(|&(apart, occurrence, _)| {
                (apart, Reverse(occurrence.len()), occurrence.start)
            });
        if let Some((apart, occurrence, last)) = at_database_end {
            // Seven bases that share some with these and are nearer to a
            // listed heptamer are the heptamer, and these are not.
            let first = (last + 1).saturating_sub(HEPTAMER_LENGTH);
            let overlapping = first.max(occurrence.end)..last + HEPTAMER_LENGTH;
            let nearer = heptamers
                .nearest(read, overlapping)
                .filter(|&(other, _)| other < apart);
            return Some(match nearer {
                None => found(Rule::DatabaseEnd, occurrence, last),
                Some((0, at)) => found(Rule::ListedHeptamer, occurrence, at),
                Some((_, at)) => found(Rule::NearHeptamer, occurrence, at),
            });
        }
        // 2. The first listed heptamer after the longest of them, no
        //    further out than the reach.
        let longest = place.first()?;
        let within_reach = longest.end..database_end(longest)?.checked_add(REACH + 1)?;
        if let Some(last) = heptamers.first_listed(read, within_reach.clone()) {
            return Some(found(Rule::ListedHeptamer, longest, last));
        }
        // 3. An allele of the database, unchanged: the longest.
        let unchanged = place
            .iter()
            .filter_map(|occurrence| {
                let last = database_end(occurrence)?;
                let ends = read.get(occurrence.end..last)?;
                self.found_by(occurrence.pattern)
                    .iter()
                    .filter_map(|&allele| db.get(allele))
                    .any(|allele| ends_with(allele.sequence.as_bytes(), ends))
                    .then_some((occurrence, last))
            })
            .max_by_key(|(occurrence, _)| (occurrence.len(), Reverse(occurrence.start)));
        if let Some((occurrence, last)) = unchanged {
            return Some(found(Rule::Unchanged, occurrence, last));
        }
        // 4. The seven bases nearest to a listed heptamer.
        heptamers
            .nearest(read, within_reach)
            .map(|(_, last)| found(Rule::NearHeptamer, longest, last))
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

    /// The first listed heptamer of `read` from `from` on.
    fn first_listed(max_distance: usize, read: &[u8], from: usize) -> Option<usize> {
        heptamers(max_distance).first_listed(read, from..usize::MAX)
    }

    /// The seven bases of `read` from `from` on that are nearest to a
    /// listed heptamer.
    fn nearest(max_distance: usize, read: &[u8], from: usize) -> Option<usize> {
        let found = heptamers(max_distance).nearest(read, from..usize::MAX);
        found.map(|(_, at)| at)
    }

    #[test]
    fn a_listed_heptamer_is_found_before_seven_bases_that_are_only_near_one() {
        // The bases from the second on are one difference from a
        // heptamer, those from the tenth on are a heptamer.
        let read = b"TCACTGTGGCACAGTGAAAA";
        assert_eq!(first_listed(1, read, 0), Some(9));
        assert_eq!(nearest(1, read, 0), Some(9));
        // Without the listed one, the near one is all there is.
        let read = b"TCACTGTGGAAAAAAAA";
        assert_eq!(first_listed(1, read, 0), None);
        assert_eq!(nearest(1, read, 0), Some(1));
        assert_eq!(nearest(0, read, 0), None);
    }

    #[test]
    fn of_seven_bases_near_a_heptamer_the_nearest_are_taken_and_then_the_first() {
        // From the second base on two differences from CACAGTG (CTCAGTC),
        // from the eleventh on one (CACAGTC), from the twenty-first on
        // one again (CACAGAG).
        let read = b"TCTCAGTCTTCACAGTCTTTCACAGAGTT";
        assert_eq!(nearest(2, read, 0), Some(10));
        assert_eq!(nearest(1, read, 0), Some(10));
        assert_eq!(nearest(2, read, 11), Some(20));
        // Held to one difference, the first seven bases are no heptamer.
        assert_eq!(heptamers(1).at(read, 1), None);
        assert_eq!(heptamers(2).at(read, 1), Some(*b"CTCAGTC"));
    }

    #[test]
    fn the_last_seven_bases_of_a_read_are_looked_at() {
        assert_eq!(first_listed(0, b"AACACAGTG", 0), Some(2));
        assert_eq!(nearest(1, b"CACAGT", 0), None);
        assert_eq!(first_listed(0, b"AACACAGTGA", 3), None);
        // Listed in lower case, found in the upper case of the reads.
        assert_eq!(first_listed(0, b"AACACAATG", 0), Some(2));
        // A place beyond the read holds nothing.
        assert_eq!(heptamers(1).apart_at(b"AACACAGTG", 3), None);
        assert_eq!(heptamers(1).apart_at(b"AACACAGTG", usize::MAX), None);
    }

    #[test]
    fn a_base_that_was_not_read_agrees_with_no_base_of_a_heptamer() {
        // Six of seven bases are those of a listed heptamer; the seventh
        // was not read, and is not known to be the one that is listed.
        let read = b"AACACNGTGAA";
        assert_eq!(first_listed(0, read, 0), None);
        assert_eq!(heptamers(1).apart_at(read, 2), Some(1));
        assert_eq!(heptamers(1).at(read, 2), Some(*b"CACNGTG"));
        assert_eq!(heptamers(0).at(read, 2), None);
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
        let searched = Shortened::of(db, ignore.0, ignore.1, Path::new("db.fasta")).unwrap();
        searched
            .in_read(db, &heptamers(max_distance), read.as_bytes())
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
        let searched = Shortened::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        let unknown = searched.in_read(&db, &heptamers(1), b"TTGGATCCGATTACAGGCACGTTTTTTTTTT");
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
    fn of_two_places_that_share_bases_the_nearer_to_a_listed_heptamer_is_the_heptamer() {
        let db = db();
        // CACACAG, two differences from either listed heptamer, stands
        // where the database has the end, and two bases on CACAGTG.
        let read = format!("TT{FIRST}CACACAGTGTTT");
        let longer = format!("{FIRST}CA");
        assert_eq!(shown(&db, (0, 4), 2, &read), one(&longer, "CACAGTG"));
        // Seven bases near a heptamer give way to nearer ones, too.
        let read = format!("TT{FIRST}CACACAGTCTTT");
        assert_eq!(shown(&db, (0, 4), 2, &read), one(&longer, "CACAGTC"));
        // The two places share no base, and the one where the database has
        // the end is the heptamer.
        let read = format!("TT{FIRST}CACTGTGCACAGTGTTT");
        assert_eq!(shown(&db, (0, 4), 1, &read), one(FIRST, "CACTGTG"));
    }

    #[test]
    fn a_heptamer_beyond_the_reach_is_not_that_of_the_allele() {
        let db = db();
        let behind = |bases: usize| format!("TT{FIRST}{}CACAGTGTTT", "T".repeat(bases));
        let longer = format!("{FIRST}{}", "T".repeat(REACH));
        assert_eq!(
            shown(&db, (0, 4), 1, &behind(REACH)),
            one(&longer, "CACAGTG")
        );
        assert_eq!(shown(&db, (0, 4), 1, &behind(REACH + 1)), one(FIRST, ""));
        // With another end than the database has, the read does not say
        // where the allele ends.
        let read = behind(REACH + 1).replace(FIRST, "GGATCCGATTACAGGCACGT");
        assert_eq!(shown(&db, (0, 4), 1, &read), vec![]);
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
    fn of_two_ends_the_one_with_the_heptamer_nearer_to_a_listed_one_gives_the_sequence() {
        // The second allele is the first without its first three bases
        // and its last two. After the read's copy of the first allele
        // stand CAGTGTG, two differences from CACAGTG; where the second
        // allele ends stand AACAGTG, one difference from it.
        let db = vec![
            Allele::new("IGHV1-1*01", FIRST),
            Allele::new("IGHV1-1*03", &FIRST[3..18]),
        ];
        let read = format!("TT{FIRST}CAGTGTGTTT");
        let shorter = one(&FIRST[3..18], "AACAGTG");
        assert_eq!(shown(&db, (0, 4), 1, &read), shorter);
        // To allow more differences does not make the farther heptamer
        // the surer one.
        assert_eq!(shown(&db, (0, 4), 2, &read), shorter);
        // Where the two ends are equally near (GGCAGTG and CAGTGTG are
        // two differences from it each), the allele that holds the other
        // gives the sequence.
        let read = format!("TT{}GGCAGTGTGTTT", &FIRST[..18]);
        assert_eq!(
            shown(&db, (0, 4), 2, &read),
            one(&format!("{}GG", &FIRST[..18]), "CAGTGTG")
        );
    }

    #[test]
    fn a_sequence_with_a_letter_that_is_no_base_is_left_out() {
        let db = db();
        let searched = Shortened::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        let in_read = searched.in_read(&db, &heptamers(1), b"TTGGATCCGATTACAGGCTNAACACAGTGTT");
        assert!(in_read.found.is_empty());
        assert_eq!(in_read.unread, 1);
        // An allele with such a letter in the part that is looked for is
        // not looked for; one with it in the last bases is.
        let db = vec![
            Allele::new("IGHV1-1*01", FIRST),
            Allele::new("IGHV2-1*01", "ACGTNACGTACGTACGTAAA"),
            Allele::new("IGHV3-1*01", "TTGACCATGACCATGACCNA"),
        ];
        let searched = Shortened::of(&db, 0, 4, Path::new("db.fasta")).unwrap();
        assert_eq!(
            searched.messages(&db),
            [
                "1 of 3 alleles are not looked for, because the part of them that is looked for \
              holds letters other than A, C, G and T and cannot lie unchanged in a read: \
              IGHV2-1*01"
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
        let refused = Shortened::of(&db(), 12, 8, Path::new("db.fasta"))
            .err()
            .unwrap()
            .to_string();
        assert!(refused.contains(
            "db.fasta: the allele IGHV1-1*01 has 20 bases, and --ignore-start 12 with \
             --ignore-end 8 leave none of them to look for"
        ));
    }
}
