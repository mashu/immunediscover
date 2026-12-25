//! The places of the candidates in the genomes that were searched.

use super::chromosome::in_order;
use crate::align::genome::{Nearness, Place, Places};
use crate::io::fasta::identifier_of;

/// A stretch of a genome that was searched.
#[derive(Debug, Clone)]
pub(super) struct Record {
    /// Full header line, or the name of the record of a 2bit file.
    pub(super) header: String,
    pub(super) genome: String,
    /// Which of the genomes that were given the record is of, from 0.
    pub(super) genome_number: usize,
    pub(super) chromosome: Option<String>,
    /// Where in the record the stretch starts, from 0.
    pub(super) offset: usize,
}

/// What puts the records in the order in which equally near places are
/// preferred.
pub(super) type RecordOrder = (usize, (u8, u64, String), String, usize);

impl Record {
    fn name(&self) -> &str {
        identifier_of(&self.header)
    }

    /// Where the record stands among the others when two places are
    /// equally near: the genome that was given first, then the chromosome
    /// with the lower number, then the record whose name comes first
    /// (`chr14` before `chr14_KI270846v1_alt`, `NC_` before `NT_`). The
    /// order in which a genome file holds its records plays no part.
    pub(super) fn order(&self) -> RecordOrder {
        (
            self.genome_number,
            in_order(self.chromosome.as_deref()),
            self.name().to_string(),
            self.offset,
        )
    }
}

/// A place of a candidate in a genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Location {
    pub(super) genome: String,
    /// The chromosome of the record, if it belongs to one (`14`, `X`).
    pub(super) chromosome: Option<String>,
    /// The name of the record (`chr14`, `chr14_KI270846v1_alt`).
    pub(super) record: String,
    /// First and last base of the place in the record, counted from 1.
    pub(super) start: usize,
    pub(super) end: usize,
    pub(super) minus_strand: bool,
    pub(super) nearness: Nearness,
    pub(super) cigar: String,
    /// The bases of the genome at the place, written like the candidate.
    pub(super) sequence: String,
}

impl Location {
    fn of(place: &Place, records: &[Record]) -> Self {
        let record = &records[place.record];
        let start = record.offset + place.start + 1;
        Location {
            genome: record.genome.clone(),
            chromosome: record.chromosome.clone(),
            record: record.name().to_string(),
            start,
            end: start + place.reference.len().max(1) - 1,
            minus_strand: place.minus_strand,
            nearness: place.nearness,
            cigar: place.cigar.clone(),
            sequence: place.reference.clone(),
        }
    }

    /// The record and the first base, as a genome browser writes them.
    pub(super) fn position(&self) -> String {
        format!("{}:{}", self.record, self.start)
    }

    pub(super) fn strand(&self) -> char {
        if self.minus_strand {
            '-'
        } else {
            '+'
        }
    }
}

/// What the search found for one candidate.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct Located {
    /// Its nearest place in the genome.
    pub(super) nearest: Option<Location>,
    /// Its nearest place on any other chromosome.
    pub(super) other: Option<Location>,
    /// With a wanted chromosome: no place off it is nearer than the one
    /// on it. Without one: a place was found.
    pub(super) kept: bool,
}

impl Located {
    /// `places` are the nearest of every class of records, `wanted` the
    /// class of the chromosome that is asked for.
    pub(super) fn of(places: &Places, records: &[Record], wanted: Option<usize>) -> Self {
        // The nearest first; among equally near ones the wanted
        // chromosome, then the fewest pairs with an N, then the order of
        // the records, which is told by their names.
        let mut found: Vec<(usize, &Place)> = places
            .iter()
            .enumerate()
            .filter_map(|(class, place)| place.as_ref().map(|place| (class, place)))
            .collect();
        found.sort_by_cached_key(|(class, place)| {
            (
                place.nearness.share(),
                Some(*class) != wanted,
                place.nearness.unread,
                records[place.record].order(),
                place.start,
                place.minus_strand,
            )
        });
        let nearest = found.first().map(|(_, place)| Location::of(place, records));
        let other = found.get(1).map(|(_, place)| Location::of(place, records));
        let kept = match (wanted, found.first()) {
            (_, None) => false,
            (None, Some(_)) => true,
            (Some(wanted), Some((class, _))) => *class == wanted,
        };
        Located {
            nearest,
            other,
            kept,
        }
    }

    /// Whether the candidate lies as near on another chromosome.
    pub(super) fn is_ambiguous(&self) -> bool {
        match (&self.nearest, &self.other) {
            (Some(nearest), Some(other)) => nearest.nearness.share() == other.nearness.share(),
            _ => false,
        }
    }
}
