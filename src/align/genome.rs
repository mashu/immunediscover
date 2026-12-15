//! Finding where sequences lie in a genome.
//!
//! The question is the reverse of [`super::search`]: there, millions of
//! short reads are compared with a small database; here, a few sequences
//! (candidate alleles) are looked for in a genome of billions of bases.
//! The sequences are indexed, in both orientations, and the genome is read
//! through once. Where a stretch of the genome shares words with a
//! sequence on neighbouring diagonals, the least number of differences
//! between the two is counted ([`super::edits`]). The records of a genome
//! are put into classes by the caller (every chromosome on its own, say);
//! for every sequence the nearest place in every class is kept, and
//! aligned at the end ([`aligned`]).
//!
//! Nothing of the genome is kept but the stretches of those places, so
//! the genome can come from a stream and need not fit in memory as a
//! whole: one record (chromosome) at a time is enough.
//!
//! What is found for certain. A place is looked at when it shares enough
//! words of [`WORD`] bases with the sequence, and then the number of its
//! differences is exact: the layouts that are counted start anywhere a
//! layout with so many differences can start ([`start_window`]). A
//! sequence of `n` bases, 30 to 99, keeps a word whole at any place with
//! up to `n / 10 - 1` differences; one of 100 bases or more keeps the
//! three words asked of it with up to `n / 10 - 3`. Places with more
//! differences are found unless the differences are spread so evenly
//! that fewer words are left.
//!
//! Letters are compared by the one rule of the program
//! ([`crate::distance::same_base`]): where the sequence or the genome has
//! an N, the base says nothing, and is neither a difference nor an
//! agreement.

mod aligned;

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError, RwLock};

use rayon::prelude::*;

use self::aligned::{aligned, Aligned};
use super::edits::{differences, share_of, Reach};
use super::reverse_complement_into;
use super::seeds::{start_window, words, WordIndex, WORD};
use crate::error::{Error, Result};
use crate::seq::search::PatternSet;

/// The genome is searched in pieces of at least this many bases. Pieces
/// overlap by the longest place a sequence can have, so every place lies
/// whole in one of them: the size only decides how the work is shared
/// out.
const PIECE: usize = 4096;
/// Sequences shorter than this hold too few words to be looked for by
/// them; they are looked for where the genome holds every one of their
/// bases.
const SHORT: usize = 3 * WORD;
/// Shared words that make a place worth counting, for sequences shorter
/// than `LONG` and for the others. Only words that do not overlap are
/// counted. A short sequence has few words to lose, and a place with five
/// differences in sixty bases may share a single one with it; so one is
/// enough. A long sequence shares a word with a genome of billions of
/// bases in thousands of places by chance, and a stretch of a dozen equal
/// bases holds three words and is still chance: three words side by side
/// are asked of it.
const MIN_WORDS: usize = 1;
const MIN_WORDS_LONG: usize = 3;
const LONG: usize = 100;
/// Stands for an N in a short sequence, which is looked for letter by
/// letter: it is no letter, and the genome is never given with it, so
/// that a short sequence is found only where the genome holds every one
/// of its bases.
const OTHER: u8 = b'#';
/// With this many places noted, those that are no longer the nearest of
/// their kind are forgotten.
const TIDY: usize = 4096;

/// Where a sequence lies in a genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Place {
    /// Number of the genome record, as given to [`GenomeSearch::search`].
    pub record: usize,
    /// First base of the place in the record, counted from 0.
    pub start: usize,
    /// The reverse complement of the sequence lies on the record.
    pub minus_strand: bool,
    /// Fewest mismatches, inserted and deleted bases between the sequence
    /// and the genome at this place.
    pub differences: usize,
    /// Pairs of the alignment with an N in the sequence or in the genome:
    /// neither equal nor different.
    pub unread: usize,
    /// The alignment along the record: `=` equal, `X` different, `M` a
    /// pair with an N, `I` base only in the sequence, `D` base only in the
    /// genome. It shows as many differences as `differences` says.
    pub cigar: String,
    /// The bases of the genome at this place, written like the sequence.
    pub reference: String,
}

/// The nearest place of one sequence in every class of records, in the
/// order of the classes; `None` where no place of the class is near
/// enough.
pub type Places = Vec<Option<Place>>;

/// A stretch of a record that is near enough to one of the sequences:
/// the record, and the first base and the base after the last, from 0.
pub type Stretch = (usize, usize, usize);

/// A place that was found, with what an alignment of it needs.
#[derive(Debug)]
struct Found {
    sequence: usize,
    minus_strand: bool,
    class: usize,
    differences: usize,
    record: usize,
    /// Start of `stretch` in the record.
    start: usize,
    /// Diagonals of `stretch` on which the sequence may start.
    band: (isize, isize),
    stretch: Vec<u8>,
}

/// The places noted so far.
#[derive(Debug)]
struct Noted {
    places: Vec<Found>,
    /// Number of places at which the list is tidied next.
    tidy_at: usize,
}

/// The fewest differences so far of every sequence, in one class.
type Fewest = Arc<Vec<AtomicUsize>>;

/// The record that is being searched.
struct Searched<'a> {
    record: usize,
    class: usize,
    fewest: &'a [AtomicUsize],
}

/// Buffers of one thread.
#[derive(Default)]
struct Scratch {
    /// Shared words of one piece: (family, diagonal, position in the
    /// piece).
    hits: Vec<(u32, isize, usize)>,
    reach: Reach,
    /// A piece that had to be rewritten before it was searched.
    rewritten: Vec<u8>,
}

/// A set of sequences prepared for looking them up in genomes.
pub struct GenomeSearch {
    /// Sequence `i` as written is subject `2 * i`, its reverse complement
    /// subject `2 * i + 1`; upper case.
    subjects: Vec<Vec<u8>>,
    /// The words of the subjects of [`SHORT`] bases or more.
    index: WordIndex,
    /// Subjects too short to be found by words, looked for unchanged.
    short: Option<(PatternSet, Vec<usize>)>,
    longest: usize,
    /// Most differences a place of a sequence may have to count.
    accepted: Vec<usize>,
    /// Fewest differences so far, per class of records and sequence.
    /// Classes are added as records of them come.
    fewest: RwLock<Vec<Fewest>>,
    found: Mutex<Noted>,
    /// Every stretch near enough to a sequence, when asked for
    /// ([`GenomeSearch::keeping_every_place`]).
    every: Option<Mutex<Vec<Stretch>>>,
}

/// A sequence as it is looked for: upper case.
fn as_searched(sequence: &str) -> Vec<u8> {
    sequence.trim().to_ascii_uppercase().into_bytes()
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    let mut turned = Vec::with_capacity(sequence.len());
    reverse_complement_into(sequence, &mut turned);
    turned
}

/// A short sequence as it is looked for letter by letter: an N in it
/// becomes a sign that nothing in a genome equals.
fn letter_by_letter(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .map(|&letter| if letter == b'N' { OTHER } else { letter })
        .collect()
}

impl GenomeSearch {
    /// Prepare `sequences` for a genome whose records fall into classes;
    /// `classes` is how many there are at least, more are added as they
    /// come. A place counts for a sequence when the two differ in at most
    /// `1 - min_identity` of the bases of the sequence
    /// ([`share_of`]). Where the sequence or the genome has an N, the two
    /// do not differ ([`crate::distance::same_base`]).
    pub fn new(sequences: &[&str], min_identity: f64, classes: usize) -> Result<Self> {
        if sequences.is_empty() {
            return Err(Error::invalid("there are no sequences to look for"));
        }
        let mut subjects: Vec<Vec<u8>> = Vec::with_capacity(2 * sequences.len());
        let mut accepted: Vec<usize> = Vec::with_capacity(sequences.len());
        for (number, sequence) in sequences.iter().enumerate() {
            let forward = as_searched(sequence);
            if forward.is_empty() {
                return Err(Error::invalid(format!(
                    "sequence number {} to look for is empty",
                    number + 1
                )));
            }
            let reverse = reverse_complement(&forward);
            accepted.push(share_of(1.0 - min_identity, forward.len()));
            subjects.push(forward);
            subjects.push(reverse);
        }
        let by_words: Vec<Option<&[u8]>> = subjects
            .iter()
            .map(|subject| (subject.len() >= SHORT).then_some(subject.as_slice()))
            .collect();
        let index = WordIndex::new(&by_words)?;
        let short_subjects: Vec<usize> = (0..subjects.len())
            .filter(|&s| subjects[s].len() < SHORT)
            .collect();
        let short = if short_subjects.is_empty() {
            None
        } else {
            let patterns: Vec<Vec<u8>> = short_subjects
                .iter()
                .map(|&s| letter_by_letter(&subjects[s]))
                .collect();
            Some((PatternSet::new(patterns)?, short_subjects))
        };
        let longest = subjects.iter().map(Vec::len).max().unwrap_or(0);
        let search = GenomeSearch {
            subjects,
            index,
            short,
            longest,
            accepted,
            fewest: RwLock::new(Vec::new()),
            found: Mutex::new(Noted {
                places: Vec::new(),
                tidy_at: TIDY,
            }),
            every: None,
        };
        search.fewest_of(classes.max(1) - 1);
        Ok(search)
    }

    /// Also keep every stretch of the genome that is near enough to one
    /// of the sequences, not only the nearest of each
    /// ([`GenomeSearch::every_place`]).
    pub fn keeping_every_place(mut self) -> Self {
        self.every = Some(Mutex::new(Vec::new()));
        self
    }

    /// The stretches kept so far, in no order; they are taken out.
    pub fn every_place(&self) -> Vec<Stretch> {
        self.every.as_ref().map_or_else(Vec::new, |every| {
            std::mem::take(&mut *every.lock().unwrap_or_else(PoisonError::into_inner))
        })
    }

    /// The fewest differences of class `class`; the class is made if no
    /// record of it came before.
    fn fewest_of(&self, class: usize) -> Fewest {
        {
            let classes = self.fewest.read().unwrap_or_else(PoisonError::into_inner);
            if let Some(fewest) = classes.get(class) {
                return Arc::clone(fewest);
            }
        }
        let mut classes = self.fewest.write().unwrap_or_else(PoisonError::into_inner);
        while classes.len() <= class {
            let fewest = self.accepted.iter().map(|&most| AtomicUsize::new(most));
            classes.push(Arc::new(fewest.collect()));
        }
        Arc::clone(&classes[class])
    }

    /// Bases two neighbouring pieces share, so that every place lies whole
    /// in one of them: the longest sequence with as many bases of the
    /// genome more as it may have differences.
    fn overlap(&self) -> usize {
        self.longest + self.accepted.iter().copied().max().unwrap_or(0) + 1
    }

    /// Look for the sequences in one record of a genome. `bases` are
    /// upper-case letters; `class` is the class the record belongs to.
    /// Records can be searched in any order, with any number of threads:
    /// the result is the same.
    pub fn search(&self, record: usize, class: usize, bases: &[u8]) {
        let fewest = self.fewest_of(class);
        let searched = Searched {
            record,
            class,
            fewest: &fewest,
        };
        let step = PIECE.max(4 * self.overlap());
        let starts: Vec<usize> = (0..bases.len()).step_by(step).collect();
        starts
            .par_iter()
            .for_each_init(Scratch::default, |scratch, &start| {
                let end = (start + step + self.overlap()).min(bases.len());
                let piece = &bases[start..end];
                if piece.contains(&OTHER) {
                    // Not a genome as it should be; the sign that stands
                    // for the other letters of a sequence must not equal
                    // anything in it.
                    let mut rewritten = std::mem::take(&mut scratch.rewritten);
                    rewritten.clear();
                    let unknown = |&base: &u8| if base == OTHER { b'N' } else { base };
                    rewritten.extend(piece.iter().map(unknown));
                    self.search_piece(&searched, start, &rewritten, scratch);
                    scratch.rewritten = rewritten;
                } else {
                    self.search_piece(&searched, start, piece, scratch);
                }
            });
    }

    /// Note a place of subject `subject` with `count` differences, if no
    /// nearer one of its kind is known.
    fn note(
        &self,
        subject: usize,
        searched: &Searched,
        count: usize,
        start: usize,
        band: (isize, isize),
        stretch: &[u8],
    ) {
        let sequence = subject / 2;
        if let Some(every) = &self.every {
            every.lock().unwrap_or_else(PoisonError::into_inner).push((
                searched.record,
                start,
                start + stretch.len(),
            ));
        }
        // Equally near places are all kept: which of them is reported is
        // decided at the end, and not by which was found first.
        if searched.fewest[sequence].fetch_min(count, Ordering::Relaxed) < count {
            return;
        }
        let found = Found {
            sequence,
            minus_strand: subject % 2 == 1,
            class: searched.class,
            differences: count,
            record: searched.record,
            start,
            band,
            stretch: stretch.to_vec(),
        };
        let mut noted = self.found.lock().unwrap_or_else(PoisonError::into_inner);
        noted.places.push(found);
        if noted.places.len() >= noted.tidy_at {
            let classes = self.fewest.read().unwrap_or_else(PoisonError::into_inner);
            noted.places.retain(|found| {
                found.differences <= classes[found.class][found.sequence].load(Ordering::Relaxed)
            });
            noted.tidy_at = (2 * noted.places.len()).max(TIDY);
        }
    }

    fn search_piece(
        &self,
        searched: &Searched,
        offset: usize,
        piece: &[u8],
        scratch: &mut Scratch,
    ) {
        // Short sequences: only where they lie unchanged.
        if let Some((patterns, subjects)) = &self.short {
            patterns.each_occurrence(piece, |pattern, start, end| {
                let stretch = &piece[start..end];
                self.note(
                    subjects[pattern],
                    searched,
                    0,
                    offset + start,
                    (0, 0),
                    stretch,
                );
            });
        }

        // Words the piece shares with the families of sequences.
        scratch.hits.clear();
        for (position, word) in words(piece) {
            for place in self.index.places(word) {
                let diagonal = position as isize - place.position as isize;
                scratch.hits.push((place.family, diagonal, position));
            }
        }
        scratch.hits.sort_unstable();

        // Runs of words of one family on diagonals that one place can
        // hold: every base without a partner moves the words after it by
        // one diagonal, so the words of a place with no more differences
        // than are accepted lie at most that many diagonals apart.
        let hits = std::mem::take(&mut scratch.hits);
        let mut first = 0;
        while first < hits.len() {
            let (family, lowest, _) = hits[first];
            let members = &self.index.families()[family as usize];
            // The sequences of a family are equally long, and so may
            // differ from a place by equally many bases.
            let accepted = self.accepted[members.members[0] / 2];
            let apart = isize::try_from(accepted).unwrap_or(isize::MAX);
            let mut highest = lowest;
            let mut next = first + 1;
            while next < hits.len()
                && hits[next].0 == family
                && hits[next].1.saturating_sub(highest) <= apart
            {
                highest = hits[next].1;
                next += 1;
            }
            let needed = if members.length >= LONG {
                MIN_WORDS_LONG
            } else {
                MIN_WORDS
            };
            if separate_words(&hits[first..next]) >= needed {
                for &subject in &members.members {
                    self.count(subject, searched, offset, piece, (lowest, highest), scratch);
                }
            }
            first = next;
        }
        scratch.hits = hits;
    }

    /// Count the differences between subject `subject` and the piece, for
    /// the layouts that may hold a word on one of the diagonals `voted`,
    /// and note the place if it is near enough.
    fn count(
        &self,
        subject: usize,
        searched: &Searched,
        offset: usize,
        piece: &[u8],
        voted: (isize, isize),
        scratch: &mut Scratch,
    ) {
        let Some(sequence) = self.subjects.get(subject) else {
            return;
        };
        // With every place kept, a place counts whatever is known already.
        let limit = if self.every.is_some() {
            self.accepted[subject / 2]
        } else {
            searched.fewest[subject / 2].load(Ordering::Relaxed)
        };
        // A layout with no more differences than that starts no further
        // than that from each of its words.
        let band = start_window(voted.0, voted.1, limit);
        let reach = &mut scratch.reach;
        let Some(count) = differences(sequence, piece, band.0, band.1, limit, reach) else {
            return;
        };
        let count = count.differences;
        // What an alignment will need: the piece from the lowest start to
        // the furthest end the sequence can have.
        let from = band.0.max(0) as usize;
        let to = (band.1.max(0) as usize + sequence.len() + count + 1).min(piece.len());
        let shifted = (band.0 - from as isize, band.1 - from as isize);
        self.note(
            subject,
            searched,
            count,
            offset + from,
            shifted,
            &piece[from..to],
        );
    }

    /// Align the nearest places and return them, one entry per sequence
    /// in the order they were given. Of equally near places of a class,
    /// the one with the fewest pairs with an N is returned, then the one
    /// on the record with the lowest number, and on one record the first.
    pub fn finish(self) -> Vec<Places> {
        self.finish_by(|record| record)
    }

    /// As [`GenomeSearch::finish`], but of equally near places of a class
    /// the one on the record that `order` puts first is returned.
    pub fn finish_by<K: Ord>(self, order: impl Fn(usize) -> K) -> Vec<Places> {
        let GenomeSearch {
            subjects,
            accepted,
            fewest,
            found,
            ..
        } = self;
        let fewest = fewest.into_inner().unwrap_or_else(PoisonError::into_inner);
        let found = found.into_inner().unwrap_or_else(PoisonError::into_inner);
        let mut nearest: Vec<Vec<Option<(K, Place)>>> = (0..accepted.len())
            .map(|_| (0..fewest.len()).map(|_| None).collect())
            .collect();
        for found in found.places {
            let least = fewest[found.class][found.sequence].load(Ordering::Relaxed);
            if found.differences > least {
                continue;
            }
            let Some(place) = place_of(&subjects, &found) else {
                continue;
            };
            let key = order(place.record);
            let slot = &mut nearest[found.sequence][found.class];
            let comes_first = slot.as_ref().is_none_or(|(held_key, held)| {
                let order = |place: &Place| (place.differences, place.unread);
                (order(&place), &key, place.start, place.minus_strand)
                    .cmp(&(order(held), held_key, held.start, held.minus_strand))
                    .then_with(|| place.reference.len().cmp(&held.reference.len()))
                    .then_with(|| place.cigar.cmp(&held.cigar))
                    .is_lt()
            });
            if comes_first {
                *slot = Some((key, place));
            }
        }
        nearest
            .into_iter()
            .map(|of_classes| {
                of_classes
                    .into_iter()
                    .map(|slot| slot.map(|(_, place)| place))
                    .collect()
            })
            .collect()
    }
}

/// Align one place that was found.
fn place_of(subjects: &[Vec<u8>], found: &Found) -> Option<Place> {
    let subject = 2 * found.sequence + usize::from(found.minus_strand);
    let sequence = subjects.get(subject)?;
    // Found letter by letter: no N in it, and every pair equal.
    let alignment = if found.stretch == *sequence && !sequence.contains(&b'N') {
        Aligned {
            differences: 0,
            unread: 0,
            start: 0,
            end: sequence.len(),
            cigar: format!("{}=", sequence.len()),
        }
    } else {
        aligned(sequence, &found.stretch, found.band, found.differences)?
    };
    debug_assert_eq!(alignment.differences, found.differences);
    let on_genome = &found.stretch[alignment.start..alignment.end];
    let reference = if found.minus_strand {
        reverse_complement(on_genome)
    } else {
        on_genome.to_vec()
    };
    Some(Place {
        record: found.record,
        start: found.start + alignment.start,
        minus_strand: found.minus_strand,
        differences: alignment.differences,
        unread: alignment.unread,
        cigar: alignment.cigar,
        reference: String::from_utf8_lossy(&reference).into_owned(),
    })
}

/// Number of words among `hits` (of one family, sorted) that do not
/// overlap: words that follow each other base by base on one diagonal
/// are one stretch of equal bases, and a stretch counts for as many words
/// as fit in it side by side.
fn separate_words(hits: &[(u32, isize, usize)]) -> usize {
    let mut words = 0;
    let mut first = 0;
    while first < hits.len() {
        let mut last = first;
        while last + 1 < hits.len()
            && hits[last + 1].1 == hits[first].1
            && hits[last + 1].2 == hits[last].2 + 1
        {
            last += 1;
        }
        // `last - first + 1` words starting one base apart cover that many
        // bases plus the rest of the last word.
        words += (last - first + WORD) / WORD;
        first = last + 1;
    }
    words
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Dice(u64);

    impl Dice {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, limit: usize) -> usize {
            (self.next() % limit as u64) as usize
        }

        fn sequence(&mut self, length: usize) -> Vec<u8> {
            (0..length).map(|_| b"ACGT"[self.below(4)]).collect()
        }

        fn substituted(&mut self, sequence: &[u8], positions: &[usize]) -> Vec<u8> {
            let mut changed = sequence.to_vec();
            for &at in positions {
                changed[at] = match changed[at] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            changed
        }
    }

    fn text(bases: &[u8]) -> &str {
        std::str::from_utf8(bases).unwrap()
    }

    /// A record of random bases with `inserts` written at their positions.
    fn record(dice: &mut Dice, length: usize, inserts: &[(usize, &[u8])]) -> Vec<u8> {
        let mut bases = dice.sequence(length);
        for (at, insert) in inserts {
            bases[*at..*at + insert.len()].copy_from_slice(insert);
        }
        bases
    }

    #[test]
    fn overlapping_words_count_once() {
        // Three words one base apart on a diagonal: twelve equal bases.
        assert_eq!(separate_words(&[(0, 5, 10), (0, 5, 11), (0, 5, 12)]), 1);
        // Eleven such words: twenty equal bases, two words side by side.
        let run: Vec<(u32, isize, usize)> = (0..11).map(|i| (0, 5, 40 + i)).collect();
        assert_eq!(separate_words(&run), 2);
        // Two stretches on one diagonal, and one on the next.
        assert_eq!(
            separate_words(&[(0, 5, 10), (0, 5, 11), (0, 5, 60), (0, 6, 100)]),
            3
        );
        assert_eq!(separate_words(&[]), 0);
    }

    #[test]
    fn a_sequence_is_found_on_either_strand_with_its_position() {
        let mut dice = Dice(0xC0FF_EE00_1234_5678);
        let gene = dice.sequence(300);
        let turned = reverse_complement(&gene);
        let search = GenomeSearch::new(&[text(&gene)], 0.8, 2).unwrap();
        // Far inside the record, and across the border of two pieces.
        let border = PIECE.max(4 * search.overlap()) - 100;
        let genome = record(&mut dice, 3 * border, &[(1000, &gene), (border, &turned)]);
        search.search(0, 0, &genome[..border / 2]);
        search.search(1, 1, &genome);
        let places = search.finish();
        let on = places[0][0].as_ref().unwrap();
        assert_eq!((on.record, on.start, on.minus_strand), (0, 1000, false));
        assert_eq!((on.differences, on.cigar.as_str()), (0, "300="));
        assert_eq!(on.reference.as_bytes(), gene);
        // Elsewhere the first of two equally near places is kept.
        let off = places[0][1].as_ref().unwrap();
        assert_eq!((off.record, off.start, off.minus_strand), (1, 1000, false));

        // Only the turned copy: found on the other strand, and the genome
        // there is written like the sequence.
        let search = GenomeSearch::new(&[text(&gene)], 0.8, 2).unwrap();
        search.search(0, 0, &genome[border - 500..]);
        let places = search.finish();
        let on = places[0][0].as_ref().unwrap();
        assert_eq!((on.start, on.minus_strand, on.differences), (500, true, 0));
        assert_eq!(on.reference.as_bytes(), gene);
        assert!(places[0][1].is_none());
    }

    #[test]
    fn the_nearest_place_is_kept_for_the_chromosome_and_for_elsewhere() {
        let mut dice = Dice(0xBEEF_0000_FACE_1111);
        let allele = dice.sequence(296);
        // The genome holds the gene with two other bases, a copy further
        // away on the same chromosome, and a distant relative elsewhere.
        let in_genome = dice.substituted(&allele, &[40, 200]);
        let copy = dice.substituted(&allele, &[10, 50, 90, 130, 170, 210, 250]);
        let mut relative = allele.clone();
        for at in (5..290).step_by(12) {
            relative = dice.substituted(&relative, &[at]);
        }
        let chromosome = record(&mut dice, 30_000, &[(4_000, &copy), (20_000, &in_genome)]);
        let other = record(&mut dice, 20_000, &[(7_000, &relative)]);
        let search = GenomeSearch::new(&[text(&allele)], 0.8, 2).unwrap();
        search.search(0, 1, &other);
        search.search(1, 0, &chromosome);
        let places = search.finish();
        let on = places[0][0].as_ref().unwrap();
        assert_eq!((on.record, on.start, on.differences), (1, 20_000, 2));
        assert_eq!(on.cigar, "40=1X159=1X95=");
        assert_eq!(on.reference.as_bytes(), in_genome);
        let off = places[0][1].as_ref().unwrap();
        assert_eq!((off.record, off.start, off.differences), (0, 7_000, 24));
    }

    #[test]
    fn gaps_are_counted_and_written_along_the_genome() {
        let mut dice = Dice(0x1357_9BDF_2468_ACE0);
        let allele = dice.sequence(200);
        // The genome lacks three bases of the allele and holds two more.
        let mut in_genome = allele.clone();
        in_genome.splice(150..150, *b"AC");
        in_genome.drain(60..63);
        let genome = record(&mut dice, 9_000, &[(5_000, &in_genome)]);
        let search = GenomeSearch::new(&[text(&allele)], 0.8, 2).unwrap();
        search.search(0, 0, &genome);
        let places = search.finish();
        let on = places[0][0].as_ref().unwrap();
        assert_eq!((on.start, on.differences), (5_000, 5));
        assert_eq!(on.reference.as_bytes(), in_genome);
        // Three bases only in the sequence, two only in the genome.
        let count = |letter: char| {
            let mut total = 0;
            let mut run = 0;
            for c in on.cigar.chars() {
                match c.to_digit(10) {
                    Some(digit) => run = run * 10 + digit as usize,
                    None => {
                        if c == letter {
                            total += run;
                        }
                        run = 0;
                    }
                }
            }
            total
        };
        assert_eq!((count('I'), count('D'), count('X')), (3, 2, 0));
    }

    #[test]
    fn a_place_too_far_from_the_sequence_does_not_count() {
        let mut dice = Dice(0xAAAA_5555_AAAA_5555);
        let allele = dice.sequence(200);
        // Three changed bases in every sixteen: 36 differences in 200
        // bases, beyond one in ten and within one in five.
        let changed: Vec<usize> = (0..200).filter(|at| (5..8).contains(&(at % 16))).collect();
        let distant = dice.substituted(&allele, &changed);
        let genome = record(&mut dice, 9_000, &[(2_000, &distant)]);
        let strict = GenomeSearch::new(&[text(&allele)], 0.9, 2).unwrap();
        strict.search(0, 0, &genome);
        assert!(strict.finish()[0][0].is_none());
        let lenient = GenomeSearch::new(&[text(&allele)], 0.8, 2).unwrap();
        lenient.search(0, 0, &genome);
        let places = lenient.finish();
        let found = places[0][0].as_ref().unwrap();
        assert_eq!(found.start, 2_000);
        assert!(
            (30..=39).contains(&found.differences),
            "{}",
            found.differences
        );
    }

    #[test]
    fn short_sequences_are_found_where_they_lie_unchanged() {
        let mut dice = Dice(0x0F1E_2D3C_4B5A_6978);
        let d_gene = b"GGTATAACTGGAACGAC";
        let turned = reverse_complement(d_gene);
        let changed = dice.substituted(d_gene, &[8]);
        let genome = record(&mut dice, 12_000, &[(3_000, &changed), (8_000, &turned)]);
        let search = GenomeSearch::new(&[text(d_gene)], 0.8, 2).unwrap();
        search.search(0, 0, &genome);
        let places = search.finish();
        let on = places[0][0].as_ref().unwrap();
        // The changed copy is not looked for; the turned one is found.
        assert_eq!(
            (on.start, on.minus_strand, on.differences),
            (8_000, true, 0)
        );
        assert_eq!(
            (on.cigar.as_str(), on.reference.as_bytes()),
            ("17=", &d_gene[..])
        );
    }

    #[test]
    fn several_sequences_keep_their_order_and_their_own_places() {
        let mut dice = Dice(0x7777_8888_9999_AAAA);
        let first = dice.sequence(120);
        let second = dice.substituted(&first, &[60]);
        let third = dice.sequence(150);
        let genome = record(&mut dice, 20_000, &[(2_000, &second), (9_000, &first)]);
        let sequences = [text(&first), text(&second), text(&third)];
        let search = GenomeSearch::new(&sequences, 0.8, 2).unwrap();
        search.search(0, 0, &genome);
        let places = search.finish();
        let start = |i: usize| {
            let place = places[i][0].as_ref();
            place.map(|p| (p.start, p.differences))
        };
        assert_eq!(start(0), Some((9_000, 0)));
        assert_eq!(start(1), Some((2_000, 0)));
        assert_eq!(start(2), None);
    }

    #[test]
    fn every_place_near_enough_is_kept_when_asked_for() {
        let mut dice = Dice(41);
        let allele = dice.sequence(300);
        let far = dice.substituted(&allele, &[10, 60, 110, 160, 210, 260]);
        let mut genome = dice.sequence(60_000);
        genome[5_000..5_300].copy_from_slice(&allele);
        genome[40_000..40_300].copy_from_slice(&far);
        let search = GenomeSearch::new(&[text(&allele)], 0.8, 1)
            .unwrap()
            .keeping_every_place();
        search.search(7, 0, &genome);
        let mut stretches = search.every_place();
        stretches.sort_unstable();
        // Both places are kept, each within the stretch that holds it.
        assert!(stretches.iter().all(|&(record, _, _)| record == 7));
        for place in [5_000usize, 40_000] {
            assert!(
                stretches
                    .iter()
                    .any(|&(_, start, end)| start <= place && place + 300 <= end),
                "{place}: {stretches:?}"
            );
        }
        // Taken out: a second asking gives nothing.
        assert!(search.every_place().is_empty());
        // The nearest place is still the exact one.
        assert_eq!(search.finish()[0][0].as_ref().unwrap().start, 5_000);
    }

    /// The fewest differences with which `sequence` lies anywhere in
    /// `genome`, on either strand, by the plain dynamic programme.
    fn fewest_anywhere(sequence: &[u8], genome: &[u8]) -> usize {
        let one_strand = |sequence: &[u8]| {
            let mut column: Vec<usize> = (0..=sequence.len()).collect();
            let mut fewest = sequence.len();
            for &base in genome {
                let mut diagonal = column[0];
                column[0] = 0;
                for i in 1..=sequence.len() {
                    let above = column[i];
                    let pair = diagonal + usize::from(sequence[i - 1] != base);
                    column[i] = pair.min(above + 1).min(column[i - 1] + 1);
                    diagonal = above;
                }
                fewest = fewest.min(column[sequence.len()]);
            }
            fewest
        };
        one_strand(sequence).min(one_strand(&reverse_complement(sequence)))
    }

    /// The numbers of `=`, `X`, `I` and `D` of a CIGAR.
    fn letters(cigar: &str) -> [usize; 4] {
        let mut found = [0; 4];
        let mut run = 0;
        for c in cigar.chars() {
            match c.to_digit(10) {
                Some(digit) => run = run * 10 + digit as usize,
                None => {
                    found["=XID".find(c).unwrap()] += run;
                    run = 0;
                }
            }
        }
        found
    }

    fn nearest(sequence: &[u8], genome: &[u8], min_identity: f64) -> Option<Place> {
        let search = GenomeSearch::new(&[text(sequence)], min_identity, 1).unwrap();
        search.search(0, 0, genome);
        search.finish().remove(0).remove(0)
    }

    #[test]
    fn a_place_with_exactly_the_share_allowed_counts() {
        let mut dice = Dice(0x0123_4567_89AB_CDEF);
        // A sequence with `changed` bases substituted in a genome, such
        // that no alignment has fewer differences than these.
        let mut planted = |length: usize, changed: Vec<usize>| loop {
            let allele = dice.sequence(length);
            let in_genome = dice.substituted(&allele, &changed);
            let genome = record(&mut dice, 3_000, &[(1_000, &in_genome)]);
            if fewest_anywhere(&allele, &genome) == changed.len() {
                break (allele, genome);
            }
        };
        // Twenty of a hundred bases differ, one in five: every third from
        // the 37th on.
        let (allele, genome) = planted(100, (0..20).map(|k| 36 + 3 * k).collect());
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!((found.start, found.differences), (1_000, 20));
        assert_eq!(letters(&found.cigar), [80, 20, 0, 0]);
        // A little stricter, and the place does not count any more.
        assert!(nearest(&allele, &genome, 0.81).is_none());
        assert_eq!(nearest(&allele, &genome, 0.79).unwrap().differences, 20);

        // Thirty of three hundred bases, one in ten.
        let (allele, genome) = planted(300, (0..30).map(|k| 103 + 6 * k).collect());
        assert_eq!(nearest(&allele, &genome, 0.9).unwrap().differences, 30);
        assert!(nearest(&allele, &genome, 0.901).is_none());
    }

    #[test]
    fn more_differences_than_128_are_counted_when_the_share_allows_them() {
        let mut dice = Dice(0x00DD_BA11_5EED_0007);
        let allele = dice.sequence(900);
        // After the first hundred bases every fifth differs: 160 in 900,
        // of 180 that one in five allows.
        let changed: Vec<usize> = (100..900).step_by(5).collect();
        let in_genome = dice.substituted(&allele, &changed);
        let genome = record(&mut dice, 9_000, &[(4_000, &in_genome)]);
        let truth = fewest_anywhere(&allele, &genome);
        assert!(truth > 128 && truth <= 160, "{truth}");
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!((found.start, found.differences), (4_000, truth));
    }

    #[test]
    fn a_short_sequence_is_found_by_a_single_shared_word() {
        let mut dice = Dice(0x5EED_0000_0000_0015);
        // Sixty bases, every tenth of the first fifty changed: the last
        // ten are the only word the place shares with the sequence.
        let j_gene = dice.sequence(60);
        let near = dice.substituted(&j_gene, &[9, 19, 29, 39, 49]);
        // A place with more differences that shares two words.
        let far = dice.substituted(&j_gene, &[0, 1, 2, 3, 4, 5, 6, 7, 8]);
        let genome = record(&mut dice, 9_000, &[(2_000, &far), (6_000, &near)]);
        assert_eq!(fewest_anywhere(&j_gene, &genome), 5);
        let found = nearest(&j_gene, &genome, 0.8).unwrap();
        assert_eq!((found.start, found.differences), (6_000, 5));
        assert_eq!(found.cigar, "9=1X9=1X9=1X9=1X9=1X10=");
    }

    #[test]
    fn a_repeat_behind_the_sequence_does_not_hide_its_place() {
        let mut dice = Dice(0xCACA_CACA_0000_0001);
        // The sequence ends in twenty CA, and the genome goes on with 150
        // more: its words lie on hundreds of diagonals.
        let mut allele = dice.sequence(200);
        allele.extend(b"CA".repeat(20));
        let mut genome = dice.sequence(3_000);
        genome.extend(&allele);
        genome.extend(b"CA".repeat(150));
        genome.extend(dice.sequence(3_000));
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!((found.start, found.differences), (3_000, 0));
        assert_eq!(found.cigar, "240=");
        assert_eq!(found.reference.as_bytes(), allele);
        // A sequence that is nothing but the repeat: its first place.
        let repeat = b"CA".repeat(30);
        let first = genome.windows(60).position(|bases| bases == repeat);
        let found = nearest(&repeat, &genome, 0.8).unwrap();
        assert_eq!((Some(found.start), found.differences), (first, 0));
        assert_eq!(found.cigar, "60=");
    }

    #[test]
    fn a_long_gap_does_not_part_the_words_of_a_place() {
        let mut dice = Dice(0x6A90_6A90_6A90_6A90);
        let allele = dice.sequence(300);
        // The genome lacks twenty bases of the allele: the words behind
        // the gap lie twenty diagonals from those before it.
        let mut in_genome = allele.clone();
        in_genome.drain(25..45);
        let genome = record(&mut dice, 9_000, &[(5_000, &in_genome)]);
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!((found.start, found.differences), (5_000, 20));
        let [equal, different, only_sequence, only_genome] = letters(&found.cigar);
        assert_eq!(
            (equal, different, only_sequence, only_genome),
            (280, 0, 20, 0)
        );
        assert_eq!(found.reference.as_bytes(), in_genome);
    }

    #[test]
    fn the_alignment_shows_as_many_differences_as_are_counted() {
        let mut dice = Dice(0x1234_5678_9ABC_DEF1);
        let mut within_reach = 0;
        for round in 0..60 {
            let length = [60, 120, 200, 296, 320][dice.below(5)];
            let allele = dice.sequence(length);
            let mut in_genome = allele.clone();
            // Few enough differences for the words that are needed.
            let changes = dice.below(length / 10 - 2);
            for _ in 0..changes {
                let at = dice.below(in_genome.len());
                match dice.below(6) {
                    0 => in_genome.insert(at, b"ACGT"[dice.below(4)]),
                    1 => {
                        in_genome.remove(at);
                    }
                    _ => in_genome[at] = b"ACGT"[dice.below(4)],
                }
            }
            let turned = dice.below(2) == 0;
            if turned {
                in_genome = reverse_complement(&in_genome);
            }
            let size = 2_000 + dice.below(2_000);
            let at = dice.below(size - in_genome.len());
            let genome = record(&mut dice, size, &[(at, &in_genome)]);
            let truth = fewest_anywhere(&allele, &genome);
            let found = nearest(&allele, &genome, 0.8);
            assert!(truth <= changes, "round {round}");
            within_reach += 1;
            let found = found.unwrap_or_else(|| panic!("round {round}: nothing found"));
            assert_eq!(found.differences, truth, "round {round}");
            let [equal, different, only_sequence, only_genome] = letters(&found.cigar);
            assert_eq!(
                different + only_sequence + only_genome,
                truth,
                "round {round}"
            );
            assert_eq!(equal + different + only_sequence, length, "round {round}");
            assert_eq!(
                equal + different + only_genome,
                found.reference.len(),
                "round {round}"
            );
            let on_genome = &genome[found.start..found.start + found.reference.len()];
            let written = if found.minus_strand {
                reverse_complement(on_genome)
            } else {
                on_genome.to_vec()
            };
            assert_eq!(found.reference.as_bytes(), written, "round {round}");
        }
        assert_eq!(within_reach, 60);
    }

    #[test]
    fn a_stretch_missing_near_either_end_is_counted_as_it_is() {
        // The genome lacks 13 to 15 bases of the sequence, 11 to 20 bases
        // from one of its ends: what the plain table counts, at most 15
        // of 300, which 0.95 allows.
        let mut dice = Dice(0x000A_1100_0000_0003);
        let allele = dice.sequence(300);
        for side in ["start", "end"] {
            for kept in 11..=20 {
                for missing in [13, 14, 15] {
                    let at = if side == "start" {
                        kept
                    } else {
                        300 - kept - missing
                    };
                    let mut short = allele.clone();
                    short.drain(at..at + missing);
                    let genome = record(&mut dice, 3_000, &[(1_000, &short)]);
                    let truth = fewest_anywhere(&allele, &genome);
                    assert!(truth <= 15);
                    let found = nearest(&allele, &genome, 0.95)
                        .unwrap_or_else(|| panic!("{missing} missing {kept} from the {side}"));
                    // Of layouts with as many differences the one with
                    // the fewest bases without a partner is written: it
                    // may start before the stretch.
                    assert!(found.start.abs_diff(1_000) <= 30);
                    assert_eq!(
                        found.differences, truth,
                        "{missing} missing {kept} from the {side}: {}",
                        found.cigar
                    );
                }
            }
        }
    }

    #[test]
    fn a_base_that_was_not_read_says_nothing() {
        let mut dice = Dice(0x0000_4E4E_4E4E_0001);
        let mut allele = dice.sequence(120);
        allele[50] = b'N';
        // The genome holds the same letters, the N too: the pair says
        // nothing, and the place has no difference.
        let genome = record(&mut dice, 5_000, &[(2_000, &allele)]);
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!(
            (found.start, found.differences, found.unread),
            (2_000, 0, 1)
        );
        assert_eq!(found.cigar, "50=1M69=");
        // The genome has a base there, and an N where the allele has a
        // base, on the other strand.
        let mut turned = reverse_complement(&allele);
        turned[69] = b'C';
        turned[20] = b'N';
        let genome = record(&mut dice, 5_000, &[(2_000, &turned)]);
        let found = nearest(&allele, &genome, 0.8).unwrap();
        assert_eq!(
            (found.minus_strand, found.differences, found.unread),
            (true, 0, 2)
        );
        // The alignment is written along the genome.
        assert_eq!(found.cigar, "20=1M48=1M50=");
        // Any other letter is a letter like the others: the same only as
        // itself.
        let mut odd = allele.clone();
        odd[50] = b'R';
        let genome = record(&mut dice, 5_000, &[(2_000, &odd)]);
        assert_eq!(nearest(&odd, &genome, 0.8).unwrap().cigar, "120=");
        let mut other = odd.clone();
        other[50] = b'A';
        let genome = record(&mut dice, 5_000, &[(2_000, &other)]);
        assert_eq!(nearest(&odd, &genome, 0.8).unwrap().cigar, "50=1X69=");
        // A short sequence is found where the genome holds every one of
        // its bases, and nowhere else.
        let short = b"GGTATAACTGGAACGAC";
        let mut genome = record(&mut dice, 5_000, &[(2_000, short)]);
        assert_eq!(nearest(short, &genome, 0.8).unwrap().start, 2_000);
        genome[2_008] = b'N';
        assert!(nearest(short, &genome, 0.8).is_none());
        let with_n = b"GGTATAACNGGAACGAC";
        let genome = record(&mut dice, 5_000, &[(2_000, with_n)]);
        assert!(nearest(with_n, &genome, 0.8).is_none());
        // A genome with the sign that stands for an N of a short sequence.
        let mut odd = genome.clone();
        odd[2_008] = OTHER;
        assert!(nearest(with_n, &odd, 0.8).is_none());
    }

    #[test]
    fn classes_are_added_as_their_records_come() {
        let mut dice = Dice(0x00C1_A55E_5000_0001);
        let allele = dice.sequence(150);
        let genome = record(&mut dice, 4_000, &[(1_500, &allele)]);
        let search = GenomeSearch::new(&[text(&allele)], 0.8, 1).unwrap();
        search.search(0, 4, &genome);
        search.search(1, 2, &genome[1_000..]);
        let places = search.finish();
        let found: Vec<Option<(usize, usize)>> = places[0]
            .iter()
            .map(|place| place.as_ref().map(|place| (place.record, place.start)))
            .collect();
        assert_eq!(found, [None, None, Some((1, 500)), None, Some((0, 1_500))]);
    }

    #[test]
    fn of_equally_near_places_the_first_record_is_taken_whatever_was_searched_first() {
        let mut dice = Dice(0x7155_7155_0000_0003);
        let allele = dice.sequence(200);
        let other = dice.substituted(&allele, &[100]);
        let first = record(&mut dice, 5_000, &[(3_000, &allele), (1_000, &other)]);
        let second = record(&mut dice, 5_000, &[(500, &allele), (4_000, &allele)]);
        for turned in [false, true] {
            let search = GenomeSearch::new(&[text(&allele)], 0.8, 1).unwrap();
            if turned {
                search.search(1, 0, &second);
                search.search(0, 0, &first);
            } else {
                search.search(0, 0, &first);
                search.search(1, 0, &second);
            }
            let places = search.finish();
            let found = places[0][0].as_ref().unwrap();
            assert_eq!(
                (found.record, found.start, found.differences),
                (0, 3_000, 0)
            );
        }
        // The caller may order the records otherwise.
        let search = GenomeSearch::new(&[text(&allele)], 0.8, 1).unwrap();
        search.search(0, 0, &first);
        search.search(1, 0, &second);
        let places = search.finish_by(std::cmp::Reverse);
        let found = places[0][0].as_ref().unwrap();
        assert_eq!((found.record, found.start), (1, 500));
    }
}
