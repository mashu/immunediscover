//! The nearest subject of every read of a list.
//!
//! Equal reads are compared once, and the work is spread over all
//! processor cores. Neither changes a result: the match of a read depends
//! on its sequence alone.

use std::collections::HashMap;

use md5::{Digest, Md5};
use rayon::prelude::*;

use super::{Database, Hit, Scratch, Settings};
use crate::logging::Progress;

/// The reads of a list, equal ones taken together.
struct Distinct<'a> {
    /// The distinct sequences, in the order they first come.
    sequences: Vec<&'a str>,
    /// How many reads hold each of them.
    copies: Vec<usize>,
    /// For every read, the number of its sequence.
    of_read: Vec<usize>,
}

impl<'a> Distinct<'a> {
    fn of(reads: &[&'a str]) -> Self {
        let mut number_of: HashMap<&str, usize> = HashMap::new();
        let mut sequences: Vec<&str> = Vec::new();
        let mut copies: Vec<usize> = Vec::new();
        let of_read: Vec<usize> = reads
            .iter()
            .map(|&read| {
                let number = *number_of.entry(read).or_insert_with(|| {
                    sequences.push(read);
                    copies.push(0);
                    sequences.len() - 1
                });
                copies[number] += 1;
                number
            })
            .collect();
        Distinct {
            sequences,
            copies,
            of_read,
        }
    }
}

impl Database {
    /// The best match of every read. Equal reads are aligned once; the
    /// work is spread over all processor cores, and the result does not
    /// depend on their number. Progress is shown on stderr.
    pub fn search(&self, reads: &[&str], settings: &Settings) -> Hits {
        let progress = Progress::new("Aligning", "Aligned", "reads", reads.len());
        let distinct = Distinct::of(reads);
        let hits: Vec<Option<Hit>> = distinct
            .sequences
            .par_iter()
            .zip(&distinct.copies)
            .map_init(Scratch::default, |scratch, (read, &copies)| {
                let hit = self.best_hit(read, settings, scratch);
                progress.add(copies);
                hit
            })
            .collect();
        progress.finish();
        Hits {
            hits,
            of_read: distinct.of_read,
        }
    }

    /// As [`Database::search`], for reads that come in portions: the
    /// matches of one portion. Every read is counted in `progress`, which
    /// the caller started for all reads and finishes after the last
    /// portion. Within a portion equal reads are aligned once; `known`
    /// carries matches from one portion to the next.
    pub fn search_portion(
        &self,
        reads: &[&str],
        settings: &Settings,
        progress: &Progress,
        known: &mut Remembered,
    ) -> Hits {
        let distinct = Distinct::of(reads);
        let found: Vec<(u128, Option<Hit>)> = distinct
            .sequences
            .par_iter()
            .zip(&distinct.copies)
            .map_init(Scratch::default, |scratch, (read, &copies)| {
                let key = Remembered::key(read);
                let hit = match known.sequences.get(&key) {
                    Some(Some(hit)) => (**hit).clone(),
                    _ => self.best_hit(read, settings, scratch),
                };
                progress.add(copies);
                (key, hit)
            })
            .collect();
        let mut hits = Vec::with_capacity(found.len());
        for ((key, hit), &copies) in found.into_iter().zip(&distinct.copies) {
            known.remember(key, &hit, copies > 1);
            hits.push(hit);
        }
        Hits {
            hits,
            of_read: distinct.of_read,
        }
    }
}

/// What [`Database::search_portion`] carries from one portion of the
/// reads to the next: which read sequences were seen, and the matches of
/// those that are likely to come again.
///
/// A sequence is known by its MD5 sum, so that the reads themselves need
/// not be kept. The first sequences are remembered with their matches as
/// they come; once there are [`Remembered::AT_FIRST_SIGHT`] of them, a
/// match is kept only for a sequence that is seen a second time, and no
/// more than [`Remembered::MOST`] matches are kept. On a plate most
/// distinct sequences are reads with an error, seen once and never again;
/// the sequences that many reads share come early and often. A match that
/// is not kept is found again, the same.
#[derive(Debug, Default)]
pub struct Remembered {
    /// Every sequence seen so far, with its match if that is kept.
    sequences: HashMap<u128, Option<Box<Option<Hit>>>>,
    kept: usize,
}

impl Remembered {
    /// So many matches are kept without asking whether their sequence
    /// comes again.
    const AT_FIRST_SIGHT: usize = 100_000;
    /// The most matches kept.
    const MOST: usize = 500_000;

    fn key(read: &str) -> u128 {
        u128::from_be_bytes(Md5::digest(read.as_bytes()).into())
    }

    /// Note that the sequence with this key was seen, `repeated` if more
    /// than once in its portion, and keep its match if it is worth it.
    fn remember(&mut self, key: u128, hit: &Option<Hit>, repeated: bool) {
        let room =
            |kept: usize, again: bool| kept < Self::AT_FIRST_SIGHT || (again && kept < Self::MOST);
        match self.sequences.entry(key) {
            std::collections::hash_map::Entry::Vacant(place) => {
                let keep = room(self.kept, repeated);
                place.insert(keep.then(|| Box::new(hit.clone())));
                self.kept += usize::from(keep);
            }
            std::collections::hash_map::Entry::Occupied(mut place) => {
                if place.get().is_none() && room(self.kept, true) {
                    place.insert(Some(Box::new(hit.clone())));
                    self.kept += 1;
                }
            }
        }
    }

    /// Number of distinct read sequences seen so far.
    pub fn distinct(&self) -> usize {
        self.sequences.len()
    }

    /// Number of matches that are kept.
    #[cfg(test)]
    pub(super) fn kept(&self) -> usize {
        self.kept
    }
}

/// The matches of a list of reads.
#[derive(Debug)]
pub struct Hits {
    /// One entry per distinct read sequence.
    hits: Vec<Option<Hit>>,
    of_read: Vec<usize>,
}

impl Hits {
    /// The match of read number `read`.
    pub fn get(&self, read: usize) -> Option<&Hit> {
        self.hits.get(*self.of_read.get(read)?)?.as_ref()
    }

    /// Number of reads.
    pub fn len(&self) -> usize {
        self.of_read.len()
    }

    pub fn is_empty(&self) -> bool {
        self.of_read.is_empty()
    }

    /// Number of distinct read sequences.
    pub fn distinct(&self) -> usize {
        self.hits.len()
    }

    /// Number of reads with a match.
    pub fn matched(&self) -> usize {
        self.of_read
            .iter()
            .filter(|&&number| self.hits[number].is_some())
            .count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_match_is_kept_when_its_read_comes_again() {
        let hit = None;
        let mut known = Remembered {
            kept: Remembered::AT_FIRST_SIGHT,
            ..Remembered::default()
        };
        // No room at first sight: seen, not kept.
        known.remember(1, &hit, false);
        assert_eq!(
            (known.distinct(), known.kept()),
            (1, Remembered::AT_FIRST_SIGHT)
        );
        assert!(known.sequences[&1].is_none());
        // Seen again: kept.
        known.remember(1, &hit, false);
        assert!(known.sequences[&1].is_some());
        // More than once in its portion: kept at once.
        known.remember(2, &hit, true);
        assert!(known.sequences[&2].is_some());
        assert_eq!(known.kept(), Remembered::AT_FIRST_SIGHT + 2);
        // Nothing beyond the most that are kept.
        known.kept = Remembered::MOST;
        known.remember(3, &hit, true);
        known.remember(3, &hit, true);
        assert!(known.sequences[&3].is_none());
    }
}
