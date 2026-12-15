//! Entries of the database that are pieces of longer entries of their gene.
//!
//! A database may hold a gene whole and, under a name of its own, a part
//! of it: a partial record, one allele cut at two places, two databases
//! put together. The part does not say where the gene ends. The longer
//! entry shows that the gene goes on, so what follows the part in a read
//! is the gene and not a flank.
//!
//! An entry is a **piece** of a longer entry of its gene (the same text
//! before the `*`) when it lies in a part of the longer entry
//!
//! * letter for letter, or
//! * with differences, cut where the two agree. On a side on which the
//!   part does not reach the end of the longer entry, the outermost
//!   bases of the entry ([`TELLING_BASES`] of them) are those of the
//!   part, letter for letter. Over its whole length the entry differs
//!   from the part in at most as many places as the run accepts between
//!   a sequence and its allele (`--max-distance`), in fewer than chance
//!   explains at its length, and in fewer than from the longer entry as
//!   a whole.
//!
//! The second holds for a partial record of an allele that differs from
//! the whole alleles of its gene. It asks for the cut to lie where the
//! two agree because a shorter allele need not be a piece: alleles of
//! one gene do end a few bases apart, and then their last bases differ.
//! Such an entry is an allele with another end, and is left as it is.
//!
//! A piece learns no flanks and lends none ([`super`]). Where flanks are
//! lent it is searched between the flanks of the longer entry it lies
//! in, which a read fits only where the gene ends where the piece ends;
//! a read that goes on as the gene fits the longer entry better, and is
//! compared with it over the whole gene. Without flanks a piece would lie
//! unchanged in every read of its gene, and is not searched. What a read
//! holds is named by its bases, as every sequence is.

use std::cmp::Reverse;
use std::collections::HashMap;
use std::path::Path;

use rayon::prelude::*;

use super::messages::first_names;
use super::TELLING_BASES;
use crate::align::chance::is_evidence;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::io::tsv::{write_work_table, WriteOptions};
use crate::logging::with_thousands;
use crate::seq::{gene_of, Allele};

/// Where an entry lies in a longer entry of its gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Piece {
    /// Number of the longer entry.
    pub inside: usize,
    /// Places in which the piece differs from the part of the longer
    /// entry it lies on.
    pub differences: usize,
    /// Bases the longer entry has before that part.
    pub before: usize,
    /// Bases the longer entry has after it.
    pub after: usize,
}

/// For every entry: where it lies in a longer entry of its gene, if it
/// is a piece of one. `accepted` is the number of differences the run
/// accepts between a sequence and its allele.
///
/// Of several longer entries the one from which the piece differs least
/// is named, of those the longest, of those the first.
pub fn pieces(entries: &[Allele], accepted: usize) -> Vec<Option<Piece>> {
    let mut of_gene: HashMap<&str, Vec<usize>> = HashMap::new();
    for (number, entry) in entries.iter().enumerate() {
        of_gene
            .entry(gene_of(&entry.name))
            .or_default()
            .push(number);
    }
    entries
        .par_iter()
        .map(|entry| {
            let bases = entry.sequence.as_bytes();
            let length_of = |other: usize| entries[other].sequence.len();
            of_gene
                .get(gene_of(&entry.name))
                .into_iter()
                .flatten()
                .copied()
                .filter(|&other| length_of(other) > bases.len())
                .filter_map(|other| {
                    let longer = entries[other].sequence.as_bytes();
                    let place = place_in(bases, longer, accepted)?;
                    Some(Piece {
                        inside: other,
                        differences: place.differences,
                        before: place.start,
                        after: longer.len() - place.end,
                    })
                })
                .min_by_key(|piece| {
                    (
                        piece.differences,
                        Reverse(length_of(piece.inside)),
                        piece.inside,
                    )
                })
        })
        .collect()
}

/// A part of a longer sequence, and how far a shorter one is from it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Place {
    differences: usize,
    start: usize,
    end: usize,
}

/// Where `piece` lies in `longer`, if it is a piece of it (see the
/// module). `longer` has more bases than `piece`. Of several parts of
/// `longer` the one from which the piece differs least, of those the
/// longest, of those the first.
fn place_in(piece: &[u8], longer: &[u8], accepted: usize) -> Option<Place> {
    let lacking = longer.len() - piece.len();
    // Whether `bases` are those of `longer` from `start` on; the caller
    // sees to it that `longer` has that many.
    let agree_at = |start: usize, bases: &[u8]| {
        bases
            .iter()
            .zip(&longer[start..])
            .all(|(&a, &b)| same_base(a, b) != Some(false))
    };
    if let Some(start) = (0..=lacking).find(|&start| agree_at(start, piece)) {
        return Some(Place {
            differences: 0,
            start,
            end: start + piece.len(),
        });
    }
    if piece.len() < TELLING_BASES {
        return None;
    }
    // A part begins at the first base of the longer entry, or where the
    // first bases of the piece lie in it; it ends at its last base, or
    // where the last bases of the piece lie in it.
    let (first, last) = (
        &piece[..TELLING_BASES],
        &piece[piece.len() - TELLING_BASES..],
    );
    let furthest = longer.len() - TELLING_BASES;
    let starts = std::iter::once(0).chain((1..=furthest).filter(|&start| agree_at(start, first)));
    let ends: Vec<usize> = (0..furthest)
        .filter(|&start| agree_at(start, last))
        .map(|start| start + TELLING_BASES)
        .chain(std::iter::once(longer.len()))
        .collect();
    let order = |place: &Place| {
        (
            place.differences,
            Reverse(place.end - place.start),
            place.start,
        )
    };
    let mut nearest: Option<Place> = None;
    for start in starts {
        for &end in &ends {
            // The whole of the longer entry is no part of it.
            if end <= start || (start == 0 && end == longer.len()) {
                continue;
            }
            let most = nearest.map_or(accepted, |held| held.differences);
            let Some(differences) = differences_within(piece, &longer[start..end], most) else {
                continue;
            };
            let place = Place {
                differences,
                start,
                end,
            };
            if nearest.is_none_or(|held| order(&place) < order(&held)) {
                nearest = Some(place);
            }
        }
    }
    nearest.filter(|place| {
        is_evidence(piece.len(), place.differences)
            // Nearer to the part than to the whole.
            && differences_within(piece, longer, place.differences).is_none()
    })
}

/// The fewest differences between two sequences, a changed, a missing
/// and an added base each being one; `None` if they are more than
/// `most`. A base that was not read differs from nothing.
fn differences_within(a: &[u8], b: &[u8], most: usize) -> Option<usize> {
    if a.len().abs_diff(b.len()) > most {
        return None;
    }
    // `row[j]`: the differences between the bases of `a` seen so far and
    // the first `j` of `b`. Only the cells whose two numbers of bases are
    // within `most` of each other can lie on a way that costs no more;
    // every other cell counts as `beyond`.
    let beyond = most + 1;
    let mut row: Vec<usize> = (0..=b.len()).map(|j| j.min(beyond)).collect();
    let mut next = vec![beyond; b.len() + 1];
    for (seen, &base) in a.iter().enumerate() {
        let from = (seen + 1).saturating_sub(most);
        let to = (seen + 1 + most).min(b.len());
        if from > 0 {
            next[from - 1] = beyond;
        }
        for j in from..=to {
            let fewest = if j == 0 {
                seen + 1
            } else {
                let differs = usize::from(same_base(base, b[j - 1]) == Some(false));
                (row[j - 1] + differs).min(row[j] + 1).min(next[j - 1] + 1)
            };
            next[j] = fewest.min(beyond);
        }
        if to < b.len() {
            next[to + 1] = beyond;
        }
        std::mem::swap(&mut row, &mut next);
    }
    row.last()
        .copied()
        .filter(|&differences| differences <= most)
}

/// How many pieces are named in the message; the table has them all.
const NAMED: usize = 8;

/// How a run searches the pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Flanking {
    /// Between the flanks of the longer entry each lies in.
    OfLongerEntry,
    /// Not at all: the run searches the alleles without flanks, or
    /// lends none (`--no-borrowed-flanks`).
    NotSearched,
}

/// What there is to say about the pieces of a database: which entries,
/// in which longer entries, and how many bases they lack on which side.
/// `None` if the database has no piece. `database` names the files the
/// entries were read from, `table` is where all pieces are listed
/// ([`write_pieces`]).
pub fn describe(
    entries: &[Allele],
    pieces: &[Option<Piece>],
    database: &str,
    table: &Path,
    flanking: Flanking,
) -> Option<String> {
    let found: Vec<String> = entries
        .iter()
        .zip(pieces)
        .filter_map(|(entry, piece)| {
            let piece = piece.as_ref()?;
            let differs = match piece.differences {
                0 => String::new(),
                1 => ", with 1 difference,".to_string(),
                several => format!(", with {several} differences,"),
            };
            let bases = |number: usize| if number == 1 { "base" } else { "bases" };
            let lacks = match (piece.before, piece.after) {
                (before, 0) => format!("{before} {} before its first base", bases(before)),
                (0, after) => format!("{after} {} after its last base", bases(after)),
                (before, after) => format!(
                    "{before} {} before its first base and {after} after its last",
                    bases(before)
                ),
            };
            Some(format!(
                "{} lies in {}{differs} and lacks {lacks}",
                entry.name, entries[piece.inside].name
            ))
        })
        .collect();
    if found.is_empty() {
        return None;
    }
    let what = match found.len() {
        1 => format!("1 entry of {database} is a piece of a longer entry of its gene"),
        several => format!(
            "{} entries of {database} are pieces of longer entries of their gene",
            with_thousands(several)
        ),
    };
    let listed = if found.len() > NAMED {
        format!(" (all are listed in {})", table.display())
    } else {
        String::new()
    };
    let searched = match flanking {
        Flanking::OfLongerEntry => "A piece therefore learns no flanks from the reads and is searched between the flanks of the entry it lies in",
        Flanking::NotSearched => "A piece is therefore not searched by itself",
    };
    Some(format!(
        "{what}: {}{listed}. The longer entry shows that the gene goes on where a piece ends, so what follows a piece in a read is the gene, not a flank. {searched}: a read that holds a piece and goes on as the gene is compared with the longer entries over the whole gene, and named by the sequence it holds. Nothing has to be done about this; an entry that is a partial record of an allele can be taken out of the database",
        first_names(&found, NAMED, "; ")
    ))
}

/// Write the table of the pieces: one row per piece, with the longer
/// entry it lies in, the differences from it and the bases it lacks.
pub fn write_pieces(path: &Path, entries: &[Allele], pieces: &[Option<Piece>]) -> Result<()> {
    let found: Vec<(&Allele, &Piece)> = entries
        .iter()
        .zip(pieces)
        .filter_map(|(entry, piece)| Some((entry, piece.as_ref()?)))
        .collect();
    let number = |of: fn(&Piece) -> usize| {
        Column::from_ints(found.iter().map(|(_, piece)| of(piece) as i64))
    };
    let table = Frame::from_columns([
        (
            "entry",
            Column::from_strings(found.iter().map(|(entry, _)| entry.name.as_str())),
        ),
        (
            "inside",
            Column::from_strings(
                found
                    .iter()
                    .map(|(_, piece)| entries[piece.inside].name.as_str()),
            ),
        ),
        ("differences", number(|piece| piece.differences)),
        ("bases_lacking_before", number(|piece| piece.before)),
        ("bases_lacking_after", number(|piece| piece.after)),
    ])?;
    write_work_table(path, &table, WriteOptions::tsv())
}

/// Whether two letters of two sequences are the same base. `None` where
/// one of them is an N: a base that was not read says nothing, neither
/// that the two agree nor that they differ. Upper and lower case are one
/// letter, and any other letter agrees only with itself.
fn same_base(a: u8, b: u8) -> Option<bool> {
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    (a != b'N' && b != b'N').then_some(a == b)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A gene of sixty bases.
    const WHOLE: &str = "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATGCATTGCAGGCCATACGGATCTT";

    fn entries(listed: &[(&str, &str)]) -> Vec<Allele> {
        listed
            .iter()
            .map(|(name, bases)| Allele::new(*name, *bases))
            .collect()
    }

    /// (inside, differences, before, after) of every entry.
    fn found(
        listed: &[(&str, &str)],
        accepted: usize,
    ) -> Vec<Option<(usize, usize, usize, usize)>> {
        pieces(&entries(listed), accepted)
            .into_iter()
            .map(|piece| piece.map(|p| (p.inside, p.differences, p.before, p.after)))
            .collect()
    }

    #[test]
    fn an_entry_that_lies_in_a_longer_entry_of_its_gene_is_a_piece_of_it() {
        // Without its first ten bases, without its last ten, without both.
        for (part, before, after) in [
            (&WHOLE[10..], 10, 0),
            (&WHOLE[..50], 0, 10),
            (&WHOLE[10..50], 10, 10),
            // One base is enough.
            (&WHOLE[..59], 0, 1),
        ] {
            assert_eq!(
                found(&[("A*01", WHOLE), ("A*02", part)], 0),
                [None, Some((0, 0, before, after))],
                "{part}"
            );
        }
        // Whatever the order of the database.
        assert_eq!(
            found(&[("A*02", &WHOLE[10..]), ("A*01", WHOLE)], 0),
            [Some((1, 0, 10, 0)), None]
        );
    }

    #[test]
    fn only_a_longer_entry_of_the_same_gene_shows_that_the_gene_goes_on() {
        // Another gene.
        assert_eq!(
            found(&[("A*01", WHOLE), ("B*01", &WHOLE[10..])], 20),
            [None, None]
        );
        // The same length: two alleles.
        let other = WHOLE.replacen("CCGTT", "CCCTT", 1);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &other)], 20),
            [None, None]
        );
        // A gene of which every entry ends at the same place.
        assert_eq!(
            found(&[("A*01", &WHOLE[..50]), ("A*02", &other[..50])], 20),
            [None, None]
        );
    }

    #[test]
    fn an_entry_that_differs_is_a_piece_if_it_is_cut_where_the_two_agree() {
        // Without the first ten bases, and one base inside is another.
        let part = WHOLE[10..].replacen("GCTAGG", "GCTTGG", 1);
        let listed = [("A*01", WHOLE), ("A*02", part.as_str())];
        // It lies in the longer entry with one difference, as long as
        // the run accepts one.
        assert_eq!(found(&listed, 20), [None, Some((0, 1, 10, 0))]);
        assert_eq!(found(&listed, 1), [None, Some((0, 1, 10, 0))]);
        assert_eq!(found(&listed, 0), [None, None]);
        // Cut on both sides.
        let part = WHOLE[10..50].replacen("GCTAGG", "GCTTGG", 1);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &part)], 3),
            [None, Some((0, 1, 10, 10))]
        );
        // A base inside that is missing, and one that is added.
        let missing = format!("{}{}", &WHOLE[10..30], &WHOLE[31..]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &missing)], 3),
            [None, Some((0, 1, 10, 0))]
        );
        let added = format!("{}A{}", &WHOLE[..30], &WHOLE[30..50]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &added)], 3),
            [None, Some((0, 1, 0, 10))]
        );
    }

    #[test]
    fn a_shorter_allele_with_another_end_is_no_piece() {
        // Two bases shorter, and the last bases are others: alleles of
        // one gene that end at different places. (The first seven bases
        // of the gene stand in it a second time, seven bases on: the
        // entry is no piece of the part that begins there, because it
        // is nearer to the gene as a whole.)
        let shorter = format!("{}CA", &WHOLE[..56]);
        assert_eq!(&WHOLE[..7], &WHOLE[7..14]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &shorter)], 14),
            [None, None]
        );
        // Ten bases shorter, and one of the seven bases at the cut is
        // another: the cut does not lie where the two agree.
        for changed in 0..7 {
            let mut part = WHOLE.as_bytes()[10..].to_vec();
            part[changed] = if part[changed] == b'A' { b'C' } else { b'A' };
            let part = String::from_utf8(part).unwrap();
            assert_eq!(
                found(&[("A*01", WHOLE), ("A*02", &part)], 14),
                [None, None],
                "{changed}"
            );
        }
        // The eighth base from the cut may differ.
        let mut part = WHOLE.as_bytes()[10..].to_vec();
        part[7] = if part[7] == b'A' { b'C' } else { b'A' };
        let part = String::from_utf8(part).unwrap();
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &part)], 14),
            [None, Some((0, 1, 10, 0))]
        );
        // A base missing inside is no missing end: nothing is cut off.
        let inside = format!("{}{}", &WHOLE[..30], &WHOLE[31..]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &inside)], 14),
            [None, None]
        );
        // An end that differs on the side that is not cut does not matter.
        let other_start = format!("TT{}", &WHOLE[2..50]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &other_start)], 14),
            [None, Some((0, 2, 0, 10))]
        );
    }

    #[test]
    fn differences_that_chance_explains_make_no_piece() {
        // Twenty bases of the gene, cut on both sides.
        let part = &WHOLE[10..30];
        assert_eq!(part, "TACACCGTTAGCTAGGCTAA");
        // One difference in twenty bases is more than chance gives, two
        // are not: any twenty bases lie somewhere with two differences.
        let one = part.replacen("TTAGCT", "TTCGCT", 1);
        let two = part.replacen("TTAGCT", "TTCGAT", 1);
        assert!(is_evidence(20, 1) && !is_evidence(20, 2));
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &one)], 14),
            [None, Some((0, 1, 10, 30))]
        );
        assert_eq!(found(&[("A*01", WHOLE), ("A*02", &two)], 14), [None, None]);
    }

    #[test]
    fn the_differences_of_two_sequences_are_counted_up_to_a_limit() {
        let count =
            |a: &str, b: &str, most: usize| differences_within(a.as_bytes(), b.as_bytes(), most);
        assert_eq!(count("GATTACA", "GATTACA", 0), Some(0));
        // One changed, one missing, one added base.
        assert_eq!(count("GATTACA", "GACTACA", 1), Some(1));
        assert_eq!(count("GATTACA", "GATACA", 1), Some(1));
        assert_eq!(count("GATTACA", "GATTTACA", 1), Some(1));
        assert_eq!(count("GATTACA", "GACTACA", 0), None);
        // All three, and one fewer than there are.
        assert_eq!(count("GATTACAGATTACA", "GACTACGATTTACA", 3), Some(3));
        assert_eq!(count("GATTACAGATTACA", "GACTACGATTTACA", 2), None);
        // Nothing in common.
        assert_eq!(count("AAAA", "CCCC", 9), Some(4));
        assert_eq!(count("AAAA", "", 9), Some(4));
        assert_eq!(count("", "CCC", 9), Some(3));
        assert_eq!(count("", "CCC", 2), None);
        // A base that was not read differs from nothing.
        assert_eq!(count("GATNACA", "GATTACA", 0), Some(0));
        assert_eq!(count("GATTACA", "GANTACA", 0), Some(0));
    }

    #[test]
    fn a_base_that_was_not_read_says_nothing() {
        let part = format!("{}N{}", &WHOLE[10..30], &WHOLE[31..]);
        assert_eq!(
            found(&[("A*01", WHOLE), ("A*02", &part)], 0),
            [None, Some((0, 0, 10, 0))]
        );
        let whole = format!("{}N{}", &WHOLE[..20], &WHOLE[21..]);
        assert_eq!(
            found(&[("A*01", &whole), ("A*02", &WHOLE[10..])], 0),
            [None, Some((0, 0, 10, 0))]
        );
    }

    #[test]
    fn of_several_longer_entries_the_nearest_and_then_the_longest_is_named() {
        let part = &WHOLE[10..40];
        // A*03 holds the piece with one difference, A*01 and A*04
        // unchanged; A*04 is the longer of the two.
        let differing = WHOLE[..55].replacen("GCTAGG", "GCTTGG", 1);
        let listed = [
            ("A*01", &WHOLE[..50]),
            ("A*02", part),
            ("A*03", differing.as_str()),
            ("A*04", WHOLE),
        ];
        assert_eq!(
            found(&listed[1..3], 5),
            [Some((1, 1, 10, 15)), None],
            "of A*03 alone"
        );
        let found = found(&listed, 5);
        assert_eq!(found[1], Some((3, 0, 10, 20)));
        // The entry it lies in may be a piece itself.
        assert_eq!(found[0], Some((3, 0, 0, 10)));
        assert_eq!(found[2], Some((3, 1, 0, 5)));
        assert_eq!(found[3], None);
    }

    #[test]
    fn the_pieces_are_named_with_where_they_lie() {
        let whole = [("A*01", WHOLE), ("B*01", "ACGTACGTACGTAAAACCCC")];
        let no_pieces = entries(&whole);
        let (database, table) = ("db.fasta", Path::new("work/db.pieces.tsv"));
        assert_eq!(
            describe(
                &no_pieces,
                &pieces(&no_pieces, 3),
                database,
                table,
                Flanking::OfLongerEntry
            ),
            None
        );
        let goes_on = "The longer entry shows that the gene goes on where a piece ends, so what follows a piece in a read is the gene, not a flank.";
        let compared = "a read that holds a piece and goes on as the gene is compared with the longer entries over the whole gene, and named by the sequence it holds. Nothing has to be done about this; an entry that is a partial record of an allele can be taken out of the database";
        let then = format!("{goes_on} A piece therefore learns no flanks from the reads and is searched between the flanks of the entry it lies in: {compared}");

        let one = entries(&[("A*01", WHOLE), ("A*02", &WHOLE[..59])]);
        assert_eq!(
            describe(&one, &pieces(&one, 3), database, table, Flanking::OfLongerEntry).unwrap(),
            format!("1 entry of db.fasta is a piece of a longer entry of its gene: A*02 lies in A*01 and lacks 1 base after its last base. {then}")
        );
        assert_eq!(
            describe(&one, &pieces(&one, 3), database, table, Flanking::NotSearched).unwrap(),
            format!("1 entry of db.fasta is a piece of a longer entry of its gene: A*02 lies in A*01 and lacks 1 base after its last base. {goes_on} A piece is therefore not searched by itself: {compared}")
        );

        let differing = WHOLE[5..50].replacen("CCGTT", "CCCTT", 1);
        let several = entries(&[
            ("A*01", WHOLE),
            ("A*02", &WHOLE[10..]),
            ("A*03", differing.as_str()),
        ]);
        let found = pieces(&several, 3);
        assert_eq!(
            describe(&several, &found, database, table, Flanking::OfLongerEntry).unwrap(),
            format!("2 entries of db.fasta are pieces of longer entries of their gene: A*02 lies in A*01 and lacks 10 bases before its first base; A*03 lies in A*01, with 1 difference, and lacks 5 bases before its first base and 10 after its last. {then}")
        );

        // The table has every piece, the message the first eight.
        let mut many = vec![("A*01".to_string(), WHOLE.to_string())];
        for cut in 1..=10 {
            many.push((format!("A*{:02}", cut + 1), WHOLE[cut..].to_string()));
        }
        let many: Vec<Allele> = many
            .into_iter()
            .map(|(name, bases)| Allele::new(name, bases))
            .collect();
        let found = pieces(&many, 3);
        let said = describe(&many, &found, database, table, Flanking::OfLongerEntry).unwrap();
        assert!(
            said.starts_with("10 entries of db.fasta are pieces of longer entries of their gene: A*02 lies in A*01 and lacks 1 base before its first base; "),
            "{said}"
        );
        assert!(
            said.contains("; A*09 lies in A*01 and lacks 8 bases before its first base and 2 more (all are listed in work/db.pieces.tsv). The longer entry"),
            "{said}"
        );
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("db.pieces.tsv");
        write_pieces(&path, &many, &found).unwrap();
        let written = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = written.lines().collect();
        assert_eq!(
            lines[0],
            "entry\tinside\tdifferences\tbases_lacking_before\tbases_lacking_after"
        );
        assert_eq!(lines.len(), 11);
        assert_eq!(lines[10], "A*11\tA*01\t0\t10\t0");
    }
}
