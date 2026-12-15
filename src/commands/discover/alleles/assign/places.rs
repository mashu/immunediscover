//! Every place of a read that holds a sequence of the search database,
//! as the built-in aligner finds them.

use std::collections::HashMap;

use rayon::prelude::*;

use super::matches::{Best, Match};
use super::AssignSettings;
use crate::align::chance::chance_limit;
use crate::align::search::{Database, Hit, Hits, Scratch as SearchScratch, Settings};
use crate::commands::search::nearest::{bit_score, e_value};
use crate::error::Result;
use crate::frame::{Column, Frame};

/// A match of a stretch of a read: the read (its number in the portion),
/// where the stretch begins in the read as it is written, and the match
/// of the stretch.
pub(super) struct Placed {
    read: usize,
    offset: usize,
    hit: Hit,
}

impl Placed {
    /// The bases of the read the match covers, as the read is written.
    fn range(&self) -> (usize, usize) {
        let (start, end) = self.hit.read_range();
        (self.offset + start, self.offset + end)
    }
}

/// Every place of the reads of a portion that holds a sequence of the
/// search database. `hits` are the best matches of the whole reads (of
/// all reads; the portion starts at read number `first`).
///
/// A read can hold more than one gene, at different places: one molecule
/// that reaches from one gene to the next. Each place counts, as in
/// `search exact`. Beside the best match of a read, the stretches of the
/// read before and after it are searched in their turn, and so on, until
/// a stretch holds no match or is too short to hold one that chance
/// could not give. Equal stretches are searched once.
pub(super) fn every_place(
    texts: &[&str],
    first: usize,
    hits: &Hits,
    database: &Database,
    settings: &Settings,
) -> Vec<Placed> {
    let mut placed: Vec<Placed> = Vec::new();
    // (read, offset, stretch) still to be searched.
    let mut rest: Vec<(usize, usize, &str)> = Vec::new();
    // Note a match, and the stretches beside it that are to be searched.
    fn beside<'a>(
        (read, offset, stretch): (usize, usize, &'a str),
        hit: &Hit,
        rest: &mut Vec<(usize, usize, &'a str)>,
        placed: &mut Vec<Placed>,
    ) {
        let (start, end) = hit.read_range();
        for (at, part) in [(offset, &stretch[..start]), (offset + end, &stretch[end..])] {
            if chance_limit(part.len()).is_some() {
                rest.push((read, at, part));
            }
        }
        placed.push(Placed {
            read,
            offset,
            hit: hit.clone(),
        });
    }
    for (read, text) in texts.iter().enumerate() {
        if let Some(hit) = hits.get(first + read) {
            beside((read, 0, text), hit, &mut rest, &mut placed);
        }
    }
    while !rest.is_empty() {
        let mut distinct: Vec<&str> = rest.iter().map(|&(_, _, stretch)| stretch).collect();
        distinct.sort_unstable();
        distinct.dedup();
        let found: HashMap<&str, Hit> = distinct
            .par_iter()
            .map_init(SearchScratch::default, |scratch, &stretch| {
                database
                    .best_hit(stretch, settings, scratch)
                    .map(|hit| (stretch, hit))
            })
            .flatten()
            .collect();
        let mut next = Vec::new();
        for (read, offset, stretch) in std::mem::take(&mut rest) {
            if let Some(hit) = found.get(stretch) {
                beside((read, offset, stretch), hit, &mut next, &mut placed);
            }
        }
        rest = next;
    }
    // In the order of the reads, and in a read from its first base.
    placed.sort_by_key(|place| (place.read, place.range()));
    placed
}

/// The matches of the places of a portion of the reads, and with
/// `--write-unfiltered` the table of them ([`builtin_match_table`]).
pub(super) fn builtin_best(
    reads: &Frame,
    placed: &[Placed],
    database: &Database,
    settings: &AssignSettings,
) -> Result<Best> {
    let names = reads.written("name")?;
    let matches = placed
        .iter()
        .map(|place| {
            let subject = database.subject(place.hit.subject);
            let path = &place.hit.path;
            Match {
                read: names[place.read].clone(),
                searched: subject.name.clone(),
                minus_strand: place.hit.minus_strand,
                read_bases: place.range(),
                searched_bases: (path.subject_start, path.subject_end),
                searched_length: subject.sequence.len(),
                columns: path.columns(),
                identical: path.matches(),
            }
        })
        .collect();
    let table = match settings.write_unfiltered {
        true => Some(builtin_match_table(reads, placed, database)?),
        false => None,
    };
    Ok(Best { matches, table })
}

/// The matches of a portion of the reads, as a table with the columns of
/// a BLAST search ([`COLUMNS`]), for the tables of `--write-unfiltered`;
/// positions in the read are those of the read as it is written,
/// whatever stretch of it was matched.
///
/// The whole database sequence (allele plus recorded surroundings) is
/// aligned inside the read, so `qseq` reaches from its first to its last
/// base unless the read ends before.
pub(super) fn builtin_match_table(
    reads: &Frame,
    placed: &[Placed],
    database: &Database,
) -> Result<Frame> {
    let names = reads.written("name")?;
    let sequences = reads.written("genomic_sequence")?;
    let database_length: usize = database.subjects().iter().map(|s| s.sequence.len()).sum();
    let subject = |hit: &Hit| database.subject(hit.subject);
    let ints = |value: &dyn Fn(&Placed) -> usize| {
        Column::from_ints(placed.iter().map(|place| value(place) as i64))
    };
    let floats = |value: &dyn Fn(&Placed) -> f64| Column::from_floats(placed.iter().map(value));
    let read_coverage = |place: &Placed| {
        let (start, end) = place.range();
        (100.0 * (end - start) as f64 / sequences[place.read].len().max(1) as f64).round()
    };
    // The stretch of the read the match was found in.
    let stretch = |place: &Placed| {
        let from = place.offset;
        &sequences[place.read][from..from + place.hit.read_length]
    };
    Frame::from_columns([
        (
            "qseqid",
            Column::from_strings(placed.iter().map(|place| names[place.read].as_str())),
        ),
        (
            "sseqid",
            Column::from_strings(placed.iter().map(|place| subject(&place.hit).name.as_str())),
        ),
        ("pident", floats(&|place| 100.0 * place.hit.identity())),
        ("nident", ints(&|place| place.hit.path.matches())),
        ("length", ints(&|place| place.hit.path.columns())),
        ("mismatch", ints(&|place| place.hit.path.mismatches())),
        ("gapopen", ints(&|place| place.hit.path.gap_openings())),
        ("qcovs", floats(&read_coverage)),
        ("qcovhsp", floats(&read_coverage)),
        ("qstart", ints(&|place| place.range().0 + 1)),
        ("qend", ints(&|place| place.range().1)),
        // On the other strand BLAST counts the subject positions downwards.
        (
            "sstart",
            ints(&|place| {
                if place.hit.minus_strand {
                    place.hit.path.subject_end
                } else {
                    place.hit.path.subject_start + 1
                }
            }),
        ),
        (
            "send",
            ints(&|place| {
                if place.hit.minus_strand {
                    place.hit.path.subject_start + 1
                } else {
                    place.hit.path.subject_end
                }
            }),
        ),
        ("qlen", ints(&|place| sequences[place.read].len())),
        ("slen", ints(&|place| subject(&place.hit).sequence.len())),
        (
            "evalue",
            floats(&|place| e_value(place.hit.path.score, place.hit.read_length, database_length)),
        ),
        ("bitscore", floats(&|place| bit_score(place.hit.path.score))),
        (
            "sstrand",
            Column::from_strings(placed.iter().map(|place| {
                if place.hit.minus_strand {
                    "minus"
                } else {
                    "plus"
                }
            })),
        ),
        (
            "qseq",
            Column::from_strings(
                placed
                    .iter()
                    .map(|place| place.hit.gapped_read(stretch(place))),
            ),
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::dna::reverse_complement;

    #[test]
    fn every_place_of_a_read_that_holds_a_sequence_counts() {
        let mut generator = 0x9e37_79b9_7f4a_7c15_u64;
        let mut random = |length: usize| -> String {
            (0..length)
                .map(|_| {
                    generator ^= generator << 13;
                    generator ^= generator >> 7;
                    generator ^= generator << 17;
                    b"ACGT"[(generator % 4) as usize] as char
                })
                .collect()
        };
        let (a, b, spacer) = (random(120), random(120), random(60));
        let database = Database::new([("A*01.f1", a.as_str()), ("B*01.f1", b.as_str())]).unwrap();
        let settings = Settings::default();
        // A read with A at base 10 and B, on the other strand, after a
        // spacer: 10 + 120 + 60 + 120 + 15 bases.
        let read = format!(
            "{}{a}{spacer}{}{}",
            random(10),
            reverse_complement(&b).unwrap(),
            random(15)
        );
        let lone = format!("{}{b}{}", random(30), random(30));
        let texts = [read.as_str(), lone.as_str()];
        let hits = database.search(&texts, &settings);
        let placed = every_place(&texts, 0, &hits, &database, &settings);
        let found: Vec<(usize, (usize, usize), &str, bool)> = placed
            .iter()
            .map(|place| {
                let name = database.subject(place.hit.subject).name.as_str();
                (place.read, place.range(), name, place.hit.minus_strand)
            })
            .collect();
        assert_eq!(
            found,
            [
                (0, (10, 130), "A*01.f1", false),
                (0, (190, 310), "B*01.f1", true),
                (1, (30, 150), "B*01.f1", false),
            ]
        );
        // As a table, the places stand where they are in the read.
        let reads = Frame::from_columns([
            ("name", Column::from_strings(["r1", "r2"])),
            ("genomic_sequence", Column::from_strings(texts)),
        ])
        .unwrap();
        let table = builtin_match_table(&reads, &placed, &database).unwrap();
        assert_eq!(table.written("qseqid").unwrap(), ["r1", "r1", "r2"]);
        assert_eq!(table.written("qstart").unwrap(), ["11", "191", "31"]);
        assert_eq!(table.written("qend").unwrap(), ["130", "310", "150"]);
        assert_eq!(table.written("qlen").unwrap(), ["325", "325", "180"]);
        assert_eq!(table.written("qseq").unwrap()[0], a);
    }
}
