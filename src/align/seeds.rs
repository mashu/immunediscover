//! Finding the sequences worth laying on a text, by the words they share.
//!
//! Laying every sequence of a database on every read, or one sequence on
//! every place of a genome, would take far too long. A sequence that
//! resembles a text shares short words with it, and a shared word also
//! tells where the sequence lies: a word at position `j` of the text and
//! position `i` of the sequence lies on diagonal `j - i`, and a layout
//! that holds it starts near that diagonal ([`start_window`]).
//!
//! This is the one place where a search gives up exactness for speed, and
//! the rule is the same for every sequence, whatever else is searched
//! with it: a sequence is laid on a text only where the two share words
//! ([`super::search`] and [`super::genome`] say how many they ask for).
//! How many words a layout cannot fail to share is known
//! ([`least_shared`]), so a sequence with few differences is always
//! found.
//!
//! Sequences that are nearly the same (the alleles of a gene) are indexed
//! together as a [`Family`]: a word that several of them hold at the same
//! position is noted once. That only saves work. Which of its sequences
//! holds a shared word is looked up in the sequences themselves
//! ([`holds`]), so what is found for a sequence does not depend on the
//! family it was put in.

use std::collections::HashMap;

use crate::error::{Error, Result};

/// Length of the words that are looked up.
pub const WORD: usize = 10;
const WORDS: usize = 1 << (2 * WORD);
const WORD_MASK: u32 = (WORDS - 1) as u32;

#[inline]
fn base_code(base: u8) -> Option<u32> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The words of `sequence` (upper case) as `(start, code)`; words holding
/// anything but A, C, G and T are left out.
pub fn words(sequence: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let mut code = 0u32;
    let mut valid = 0usize;
    sequence.iter().enumerate().filter_map(move |(end, &base)| {
        match base_code(base) {
            Some(c) => {
                code = ((code << 2) | c) & WORD_MASK;
                valid += 1;
            }
            None => valid = 0,
        }
        (valid >= WORD).then(|| (end + 1 - WORD, code))
    })
}

/// Whether `sequence` holds at `at` the word that `text` holds at
/// `text_at`.
#[inline]
pub fn holds(sequence: &[u8], at: usize, text: &[u8], text_at: usize) -> bool {
    match (
        sequence.get(at..at + WORD),
        text.get(text_at..text_at + WORD),
    ) {
        (Some(word), Some(other)) => word == other,
        _ => false,
    }
}

/// The diagonals on which a layout can start that has at most `accepted`
/// differences and holds a word shared on one of the diagonals
/// `lowest..=highest`.
///
/// Every base without a partner moves what follows it by one diagonal,
/// and nothing else moves it. A layout with `d` differences therefore
/// stays within `d` diagonals of where it starts: it holds a word on
/// diagonal `w` only if it starts on one of `w - d ..= w + d`.
pub fn start_window(lowest: isize, highest: isize, accepted: usize) -> (isize, isize) {
    let accepted = isize::try_from(accepted).unwrap_or(isize::MAX);
    (
        lowest.saturating_sub(accepted),
        highest.saturating_add(accepted),
    )
}

/// The fewest words a sequence of `length` bases shares with a text on
/// which it is laid with `beyond` of its bases outside the text and
/// `spoilt` places that are not a pair of equal bases: its differences,
/// and the letters of either that are none of the four bases.
///
/// The bases inside the text that are not spoilt, `length - beyond -
/// spoilt` or more, stand in at most `spoilt + 1` unbroken stretches, and
/// a stretch of `r` equal bases holds `r - 9` words: at least `length -
/// beyond - spoilt - 9 * (spoilt + 1)` in all.
pub fn least_shared(length: usize, beyond: usize, spoilt: usize) -> usize {
    length
        .saturating_sub(beyond)
        .saturating_sub(WORD - 1)
        .saturating_sub(spoilt.saturating_mul(WORD))
}

/// One place where a word occurs in the indexed sequences.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Place {
    /// Number of the family.
    pub(super) family: u32,
    /// Start of the word in the sequences of the family.
    pub(super) position: u32,
}

/// Sequences of one length that differ from the first of them in few
/// positions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Family {
    /// Numbers of the sequences, in the order they were given.
    pub members: Vec<usize>,
    /// Length of each of them.
    pub length: usize,
    /// Most positions in which a member differs from the first member.
    pub radius: usize,
}

/// Positions in which two sequences of one length hold different
/// letters; `None` if more than `most`.
fn unequal_letters(a: &[u8], b: &[u8], most: usize) -> Option<usize> {
    let mut count = 0;
    for (x, y) in a.iter().zip(b) {
        if x != y {
            count += 1;
            if count > most {
                return None;
            }
        }
    }
    Some(count)
}

/// Put the sequences into families: each joins the first family of its
/// length whose first member it differs from in at most `radius`
/// positions, or starts one.
fn families_of(sequences: &[Option<&[u8]>], radius: usize) -> Vec<Family> {
    let mut families: Vec<Family> = Vec::new();
    let mut of_length: HashMap<usize, Vec<usize>> = HashMap::new();
    for (number, sequence) in sequences.iter().enumerate() {
        let Some(sequence) = sequence else { continue };
        let same_length = of_length.entry(sequence.len()).or_default();
        let home = same_length.iter().find_map(|&family| {
            let first = sequences[families[family].members[0]]?;
            unequal_letters(first, sequence, radius).map(|distance| (family, distance))
        });
        match home {
            Some((family, distance)) => {
                let family = &mut families[family];
                family.members.push(number);
                family.radius = family.radius.max(distance);
            }
            None => {
                same_length.push(families.len());
                families.push(Family {
                    members: vec![number],
                    length: sequence.len(),
                    radius: 0,
                });
            }
        }
    }
    families
}

/// Every word of a set of sequences with the places where it occurs.
#[derive(Debug)]
pub struct WordIndex {
    /// `places[starts[w]..starts[w + 1]]` are the places of word `w`.
    starts: Vec<u32>,
    places: Vec<Place>,
    families: Vec<Family>,
}

impl WordIndex {
    /// Sequences that differ in at most this many positions are indexed
    /// together. The number only decides how much work a search is: with
    /// any other, the same is found.
    pub const RADIUS: usize = 8;

    /// Index `sequences` (upper case); an entry that is `None` is left
    /// out and keeps its number.
    pub fn new(sequences: &[Option<&[u8]>]) -> Result<Self> {
        Self::with_radius(sequences, Self::RADIUS)
    }

    /// As [`WordIndex::new`], with families of another radius.
    pub fn with_radius(sequences: &[Option<&[u8]>], radius: usize) -> Result<Self> {
        let too_much = || {
            Error::invalid(format!(
                "the sequences to look for are too many or too long to be indexed: together they may hold {} stretches of {WORD} bases",
                u32::MAX
            ))
        };
        let families = families_of(sequences, radius);
        if u32::try_from(families.len()).is_err() {
            return Err(too_much());
        }
        // Per family: the distinct (word, position) pairs of its members.
        let mut distinct: Vec<Vec<(u32, u32)>> = Vec::with_capacity(families.len());
        let mut total = 0usize;
        for family in &families {
            if u32::try_from(family.length).is_err() {
                return Err(too_much());
            }
            let mut found: Vec<(u32, u32)> = family
                .members
                .iter()
                .filter_map(|&member| sequences[member])
                .flat_map(|sequence| {
                    words(sequence).map(|(position, word)| (word, position as u32))
                })
                .collect();
            found.sort_unstable();
            found.dedup();
            total = total.saturating_add(found.len());
            distinct.push(found);
        }
        if u32::try_from(total).is_err() {
            return Err(too_much());
        }
        let mut starts = vec![0u32; WORDS + 1];
        for &(word, _) in distinct.iter().flatten() {
            starts[word as usize + 1] += 1;
        }
        for word in 0..WORDS {
            starts[word + 1] += starts[word];
        }
        let mut next = starts.clone();
        let mut places = vec![
            Place {
                family: 0,
                position: 0
            };
            total
        ];
        for (family, found) in distinct.iter().enumerate() {
            for &(word, position) in found {
                let slot = &mut next[word as usize];
                places[*slot as usize] = Place {
                    family: family as u32,
                    position,
                };
                *slot += 1;
            }
        }
        Ok(WordIndex {
            starts,
            places,
            families,
        })
    }

    #[inline]
    pub(super) fn places(&self, word: u32) -> &[Place] {
        let word = word as usize;
        &self.places[self.starts[word] as usize..self.starts[word + 1] as usize]
    }

    /// The families the sequences were put in.
    pub fn families(&self) -> &[Family] {
        &self.families
    }

    /// Whether no word was indexed.
    pub fn is_empty(&self) -> bool {
        self.places.is_empty()
    }
}

/// The words a text shares with one sequence: how many, and the lowest
/// and the highest diagonal they lie on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Shared {
    pub words: usize,
    pub lowest: isize,
    pub highest: isize,
}

/// One word a text shares with a family.
#[derive(Debug, Clone, Copy)]
struct Hit {
    /// Start of the word in the text, and in the sequences of the family.
    text: usize,
    position: u32,
    /// The hit of the same family and text noted before this one, counted
    /// from 1; 0 if there is none.
    before: u32,
}

/// What one text shares with one family.
#[derive(Debug, Clone, Copy)]
struct Tally {
    words: u32,
    /// The hit noted last, counted from 1.
    last: u32,
    lowest: isize,
    highest: isize,
}

const NOTHING: Tally = Tally {
    words: 0,
    last: 0,
    lowest: isize::MAX,
    highest: isize::MIN,
};

/// The words that texts share with the families of an index, counted for
/// a few texts at a time (the two orientations of a read). Reused from
/// read to read.
#[derive(Debug, Default)]
pub struct Votes {
    /// Per family and text: slot `texts * family + text`.
    tallies: Vec<Tally>,
    hits: Vec<Hit>,
    /// Slots that hold something.
    voted: Vec<usize>,
    texts: usize,
}

impl Votes {
    /// Forget what was counted and make room for `texts` texts.
    pub fn start(&mut self, index: &WordIndex, texts: usize) {
        for &slot in &self.voted {
            self.tallies[slot] = NOTHING;
        }
        self.voted.clear();
        self.hits.clear();
        self.texts = texts;
        let slots = index.families.len() * texts;
        if self.tallies.len() < slots {
            self.tallies.resize(slots, NOTHING);
        }
    }

    /// Look up every word of `text`, which is text number `number`.
    pub fn collect(&mut self, index: &WordIndex, text: &[u8], number: usize) {
        if index.is_empty() || number >= self.texts {
            return;
        }
        for (at, word) in words(text) {
            for place in index.places(word) {
                // More shared words than can be counted are not noted;
                // none of the texts this is made for comes near.
                let Ok(noted) = u32::try_from(self.hits.len() + 1) else {
                    return;
                };
                let slot = place.family as usize * self.texts + number;
                let tally = &mut self.tallies[slot];
                if tally.words == 0 {
                    self.voted.push(slot);
                }
                let diagonal = at as isize - place.position as isize;
                self.hits.push(Hit {
                    text: at,
                    position: place.position,
                    before: tally.last,
                });
                tally.words += 1;
                tally.last = noted;
                tally.lowest = tally.lowest.min(diagonal);
                tally.highest = tally.highest.max(diagonal);
            }
        }
    }

    /// The families that share a word with a text, as `(family, text)`,
    /// in no order.
    pub fn voted(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.voted
            .iter()
            .map(|&slot| (slot / self.texts, slot % self.texts))
    }

    /// What text `number` shares with the sequences of `family` taken
    /// together: no single one of them shares more, or on other
    /// diagonals.
    pub fn of_family(&self, family: usize, number: usize) -> Option<Shared> {
        let tally = self.tallies.get(family * self.texts + number)?;
        (tally.words > 0).then_some(Shared {
            words: tally.words as usize,
            lowest: tally.lowest,
            highest: tally.highest,
        })
    }

    /// What `text`, which is text number `number`, shares with
    /// `sequence`, a member of `family`.
    pub fn of_member(
        &self,
        family: usize,
        number: usize,
        sequence: &[u8],
        text: &[u8],
    ) -> Option<Shared> {
        let tally = self.tallies.get(family * self.texts + number)?;
        let mut shared = Shared {
            words: 0,
            lowest: isize::MAX,
            highest: isize::MIN,
        };
        let mut next = tally.last;
        while next != 0 {
            let hit = self.hits[next as usize - 1];
            if holds(sequence, hit.position as usize, text, hit.text) {
                let diagonal = hit.text as isize - hit.position as isize;
                shared.words += 1;
                shared.lowest = shared.lowest.min(diagonal);
                shared.highest = shared.highest.max(diagonal);
            }
            next = hit.before;
        }
        (shared.words > 0).then_some(shared)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(sequences: &[&[u8]]) -> WordIndex {
        let all: Vec<Option<&[u8]>> = sequences.iter().map(|s| Some(*s)).collect();
        WordIndex::new(&all).unwrap()
    }

    /// The words `text` shares with `sequence`, looked for one by one.
    fn shared_plainly(sequence: &[u8], text: &[u8]) -> Option<Shared> {
        let is_word = |word: &[u8]| word.iter().all(|base| b"ACGT".contains(base));
        let mut found: Vec<isize> = Vec::new();
        for i in 0..sequence.len().saturating_sub(WORD - 1) {
            for j in 0..text.len().saturating_sub(WORD - 1) {
                let word = &sequence[i..i + WORD];
                if is_word(word) && word == &text[j..j + WORD] {
                    found.push(j as isize - i as isize);
                }
            }
        }
        Some(Shared {
            words: found.len(),
            lowest: *found.iter().min()?,
            highest: *found.iter().max()?,
        })
    }

    #[test]
    fn words_skip_ambiguous_bases() {
        let found: Vec<usize> = words(b"ACGTACGTACGNACGTACGTACG")
            .map(|(start, _)| start)
            .collect();
        // Two words before the N, two after it.
        assert_eq!(found, vec![0, 1, 12, 13]);
        let (_, first) = words(b"AAAAAAAAAC").next().unwrap();
        assert_eq!(first, 1);
    }

    #[test]
    fn the_sequence_inside_the_text_shares_its_words_on_one_diagonal() {
        let gene: &[u8] = b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGCTTAA";
        let other: &[u8] = b"TTGACCGTAAGGCTAGCTAGGATCCGATCGGATTCGAGCTAGGCTAAC";
        let index = index(&[other, gene]);
        let mut read = b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG".to_vec();
        read.extend_from_slice(gene);
        read.extend_from_slice(b"CCCCCCCCCCCC");
        let mut votes = Votes::default();
        votes.start(&index, 1);
        votes.collect(&index, &read, 0);
        let voted: Vec<(usize, usize)> = votes.voted().collect();
        assert_eq!(voted, [(1, 0)]);
        let shared = votes.of_family(1, 0).unwrap();
        assert_eq!(shared.words, gene.len() - WORD + 1);
        assert_eq!((shared.lowest, shared.highest), (31, 31));
        assert_eq!(votes.of_member(1, 0, gene, &read), Some(shared));
        assert_eq!(votes.of_family(0, 0), None);
        assert_eq!(votes.of_member(0, 0, other, &read), None);
    }

    #[test]
    fn a_shifted_part_of_the_text_lies_on_another_diagonal() {
        let gene: &[u8] = b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGCTTAATTGACCGTAAGGCTAGCTAGGATCCGATCGGATTCGAGCTAGGC";
        let index = index(&[gene]);
        // The read holds 30 bases that the gene lacks, in its middle.
        let mut read = gene[..46].to_vec();
        read.extend_from_slice(b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT");
        read.extend_from_slice(&gene[46..]);
        let mut votes = Votes::default();
        votes.start(&index, 1);
        votes.collect(&index, &read, 0);
        let shared = votes.of_family(0, 0).unwrap();
        assert_eq!((shared.lowest, shared.highest), (0, 30));
        // A layout with up to five differences that holds one of these
        // words starts within five diagonals of them.
        assert_eq!(start_window(shared.lowest, shared.highest, 5), (-5, 35));
    }

    #[test]
    fn counters_are_clean_for_the_next_text() {
        let gene: &[u8] = b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGCTTAA";
        let index = index(&[gene]);
        let mut votes = Votes::default();
        let mut shared = Vec::new();
        for _ in 0..2 {
            votes.start(&index, 2);
            votes.collect(&index, gene, 1);
            shared.push((votes.of_family(0, 0), votes.of_family(0, 1)));
        }
        assert_eq!(shared[0], shared[1]);
        assert_eq!(shared[0].0, None);
        assert_eq!(shared[0].1.unwrap().words, gene.len() - WORD + 1);
        votes.start(&index, 2);
        votes.collect(&index, b"TTTTTTTTTTTTTTTTTTTTTTTT", 0);
        assert_eq!(votes.voted().count(), 0);
    }

    #[test]
    fn what_a_sequence_shares_does_not_depend_on_its_family() {
        // Alleles of two genes, and reads made of them: whatever the
        // radius of the families, every sequence shares with every read
        // the words that are found by looking for them one by one.
        let mut state = 0x5EED_FA11_0000_0001u64;
        let mut below = move |limit: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % limit as u64) as usize
        };
        let mut sequence =
            |length: usize| -> Vec<u8> { (0..length).map(|_| b"ACGT"[below(4)]).collect() };
        let genes = [sequence(120), sequence(120)];
        let mut alleles: Vec<Vec<u8>> = Vec::new();
        for (gene, changes) in [(0, 0), (1, 0), (0, 1), (0, 3), (1, 2), (0, 9), (1, 12)] {
            let mut allele = genes[gene].clone();
            for change in 0..changes {
                let at = (7 + 11 * change + 3 * alleles.len()) % allele.len();
                allele[at] = if allele[at] == b'A' { b'C' } else { b'A' };
            }
            alleles.push(allele);
        }
        // One allele holds a letter that is no base.
        alleles[3][60] = b'N';
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for allele in &alleles {
            let mut read = sequence(25);
            read.extend_from_slice(&allele[10..100]);
            read.extend(sequence(15));
            reads.push(read);
        }
        reads.push(sequence(200));
        let all: Vec<Option<&[u8]>> = alleles.iter().map(|a| Some(a.as_slice())).collect();
        let mut sizes = Vec::new();
        for radius in [0, 1, 4, 8, 20, 200] {
            let index = WordIndex::with_radius(&all, radius).unwrap();
            sizes.push(index.families().len());
            let mut votes = Votes::default();
            for read in &reads {
                votes.start(&index, 1);
                votes.collect(&index, read, 0);
                for (family, members) in index.families().iter().enumerate() {
                    let together = votes.of_family(family, 0);
                    for &member in &members.members {
                        let found = votes.of_member(family, 0, &alleles[member], read);
                        assert_eq!(found, shared_plainly(&alleles[member], read));
                        // The family shares what any member shares.
                        if let (Some(found), Some(together)) = (found, together) {
                            assert!(found.words <= together.words);
                            assert!(together.lowest <= found.lowest);
                            assert!(found.highest <= together.highest);
                        } else {
                            assert_eq!(found, None);
                        }
                    }
                }
            }
        }
        // Every allele on its own, ..., the alleles of a gene together,
        // all of them together.
        assert_eq!(sizes, [7, 6, 4, 4, 2, 1]);
    }

    #[test]
    fn families_hold_sequences_of_one_length_near_the_first() {
        let first: &[u8] = b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCG";
        let mut near = first.to_vec();
        near[5] = b'A';
        near[20] = b'A';
        let mut far = first.to_vec();
        for at in [1, 4, 9, 13, 22] {
            far[at] = b'A';
        }
        let shorter = &first[..30];
        let all = [
            Some(first),
            None,
            Some(&near[..]),
            Some(&far[..]),
            Some(shorter),
        ];
        let index = WordIndex::with_radius(&all, 3).unwrap();
        let families = index.families();
        assert_eq!(families.len(), 3);
        assert_eq!(
            (
                families[0].members.as_slice(),
                families[0].length,
                families[0].radius
            ),
            (&[0, 2][..], 38, 2)
        );
        assert_eq!(families[1].members, [3]);
        assert_eq!(
            (families[2].members.as_slice(), families[2].length),
            (&[4][..], 30)
        );
    }

    #[test]
    fn a_layout_shares_at_least_the_words_its_differences_leave() {
        // 300 bases, unchanged: every word.
        assert_eq!(least_shared(300, 0, 0), 291);
        // One difference spoils ten words at most.
        assert_eq!(least_shared(300, 0, 1), 281);
        assert_eq!(least_shared(300, 0, 28), 11);
        assert_eq!(least_shared(300, 0, 29), 1);
        assert_eq!(least_shared(300, 0, 30), 0);
        // Bases outside the text share nothing.
        assert_eq!(least_shared(300, 100, 0), 191);
        assert_eq!(least_shared(64, 0, 5), 5);
        assert_eq!(least_shared(64, 0, 6), 0);
        assert_eq!(least_shared(5, 0, 0), 0);
        // Substitutions at every tenth base from the tenth on leave
        // exactly the words promised.
        let gene: Vec<u8> =
            b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGCTTAATTGACCGTAAGGCTAG".to_vec();
        assert_eq!(gene.len(), 64);
        let mut read = gene.clone();
        let mut differences = 0;
        for at in (9..64).step_by(10) {
            read[at] = if read[at] == b'A' { b'C' } else { b'A' };
            differences += 1;
        }
        let shared = shared_plainly(&gene, &read).map_or(0, |shared| shared.words);
        assert_eq!(differences, 6);
        assert!(shared >= least_shared(64, 0, 6));
        let mut read = gene.clone();
        for at in [9, 19, 29, 39, 49] {
            read[at] = if read[at] == b'A' { b'C' } else { b'A' };
        }
        let shared = shared_plainly(&gene, &read).unwrap().words;
        assert_eq!(shared, least_shared(64, 0, 5));
    }
}
