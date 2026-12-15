//! The sequences of a database, prepared for searching.

use super::{Hit, Subject, EVERY_DIAGONAL, LONGEST_SUBJECT, MIN_SHARED};
use crate::align::chance::SharedLimits;
use crate::align::gotoh::{Op, Path, Scoring};
use crate::align::seeds::{words, WordIndex};
use crate::error::{Error, Result};
use crate::logging::with_thousands;
use crate::seq::dna::reverse_complement_into;
use crate::seq::search::PatternSet;

/// The letters of a subject that are none of the four bases.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Letters {
    /// All of them.
    pub(super) no_base: usize,
    /// Those that stand for a base that was not read (N).
    pub(super) unread: usize,
}

impl Letters {
    pub(super) fn of(sequence: &[u8]) -> Self {
        let mut letters = Letters::default();
        for &letter in sequence {
            let letter = letter.to_ascii_uppercase();
            letters.no_base += usize::from(!matches!(letter, b'A' | b'C' | b'G' | b'T'));
            letters.unread += usize::from(letter == b'N');
        }
        letters
    }
}

/// The subjects that can lie in a read unchanged, letter by letter, and
/// their reverse complements.
#[derive(Debug)]
struct Unchanged {
    /// Pattern `2 * k` is subject `subjects[k]` as written, `2 * k + 1`
    /// its reverse complement.
    patterns: PatternSet,
    subjects: Vec<usize>,
    /// Of the subjects that can cost nothing in a read of the four bases
    /// without lying in it letter by letter (they hold an N, and no other
    /// letter that is no base), the one that is preferred to every other:
    /// its length and its number.
    other: Option<(usize, usize)>,
}

/// A set of sequences prepared for searching.
#[derive(Debug)]
pub struct Database {
    subjects: Vec<Subject>,
    pub(super) letters: Vec<Letters>,
    /// Words of the subjects that are found by them.
    pub(super) index: WordIndex,
    /// Per family of the index: the most letters that are no base in one
    /// of its members.
    pub(super) family_letters: Vec<usize>,
    /// Subjects laid on every read from every place.
    pub(super) short: Vec<usize>,
    unchanged: Option<Unchanged>,
    /// How many differences chance leaves room for, by length.
    pub(super) chance: SharedLimits,
}

impl Database {
    /// Prepare `(name, sequence)` pairs for searching.
    pub fn new<N, S>(sequences: impl IntoIterator<Item = (N, S)>) -> Result<Self>
    where
        N: Into<String>,
        S: AsRef<str>,
    {
        Self::with_radius(sequences, WordIndex::RADIUS)
    }

    /// As [`Database::new`], with the families of the index made of
    /// sequences that differ in up to `radius` positions. The number
    /// decides how much work a search is, never what it finds.
    pub fn with_radius<N, S>(
        sequences: impl IntoIterator<Item = (N, S)>,
        radius: usize,
    ) -> Result<Self>
    where
        N: Into<String>,
        S: AsRef<str>,
    {
        let subjects: Vec<Subject> = sequences
            .into_iter()
            .map(|(name, sequence)| Subject {
                name: name.into(),
                sequence: sequence.as_ref().trim().to_ascii_uppercase().into_bytes(),
            })
            .collect();
        if subjects.is_empty() {
            return Err(Error::invalid("there are no sequences to look for"));
        }
        if let Some(empty) = subjects.iter().find(|s| s.sequence.is_empty()) {
            return Err(Error::invalid(format!(
                "the sequence '{}' is empty",
                empty.name
            )));
        }
        if let Some(long) = subjects.iter().find(|s| s.sequence.len() > LONGEST_SUBJECT) {
            return Err(Error::invalid(format!(
                "the sequence '{}' has {} bases; the aligner looks for sequences of up to {} bases (genes with the bases around them)",
                long.name,
                with_thousands(long.sequence.len()),
                with_thousands(LONGEST_SUBJECT)
            )));
        }
        let longest = subjects.iter().map(|s| s.sequence.len()).max().unwrap_or(0);
        let chance = SharedLimits::up_to(longest);
        let letters: Vec<Letters> = subjects
            .iter()
            .map(|subject| Letters::of(&subject.sequence))
            .collect();
        // A subject that chance finds even unchanged is compared with
        // nothing.
        let searched = |number: usize| chance.of(subjects[number].sequence.len()).is_some();
        let short: Vec<usize> = (0..subjects.len())
            .filter(|&number| subjects[number].sequence.len() < EVERY_DIAGONAL && searched(number))
            .collect();
        let by_words: Vec<Option<&[u8]>> = subjects
            .iter()
            .map(|subject| {
                (subject.sequence.len() >= EVERY_DIAGONAL).then_some(subject.sequence.as_slice())
            })
            .collect();
        let index = WordIndex::with_radius(&by_words, radius)?;
        let family_letters: Vec<usize> = index
            .families()
            .iter()
            .map(|family| {
                let of_member = family.members.iter().map(|&member| letters[member].no_base);
                of_member.max().unwrap_or(0)
            })
            .collect();

        let plain: Vec<usize> = (0..subjects.len())
            .filter(|&number| letters[number].no_base == 0 && searched(number))
            .collect();
        let unread_only =
            |letters: &Letters| letters.unread > 0 && letters.no_base == letters.unread;
        let other = (0..subjects.len())
            .filter(|&number| unread_only(&letters[number]) && searched(number))
            .map(|number| (subjects[number].sequence.len(), number))
            .max_by_key(|&(length, number)| (length, std::cmp::Reverse(number)));
        let unchanged = if plain.is_empty() {
            None
        } else {
            let mut patterns: Vec<Vec<u8>> = Vec::with_capacity(2 * plain.len());
            for &number in &plain {
                let mut turned = Vec::new();
                reverse_complement_into(&subjects[number].sequence, &mut turned);
                patterns.push(subjects[number].sequence.clone());
                patterns.push(turned);
            }
            Some(Unchanged {
                patterns: PatternSet::new(patterns)?,
                subjects: plain,
                other,
            })
        };
        Ok(Database {
            subjects,
            letters,
            index,
            family_letters,
            short,
            unchanged,
            chance,
        })
    }

    /// Number of families of nearly equal subjects that are looked up
    /// together by their words ([`WordIndex`]).
    pub fn groups(&self) -> usize {
        self.index.families().len()
    }

    pub fn subjects(&self) -> &[Subject] {
        &self.subjects
    }

    pub fn subject(&self, number: usize) -> &Subject {
        &self.subjects[number]
    }

    /// The subjects that match nothing because they are so short that
    /// they lie in reads by chance even unchanged
    /// ([`crate::align::chance::chance_limit`]).
    pub fn never_matched(&self) -> Vec<&Subject> {
        self.subjects
            .iter()
            .filter(|subject| self.chance.of(subject.sequence.len()).is_none())
            .collect()
    }

    /// The subjects that match nothing because they are found by the
    /// words they share with a read and hold too few of them: fewer than
    /// [`MIN_SHARED`] stretches of ten bases without another letter.
    pub fn without_words(&self) -> Vec<&Subject> {
        self.subjects
            .iter()
            .filter(|subject| {
                subject.sequence.len() >= EVERY_DIAGONAL
                    && words(&subject.sequence).take(MIN_SHARED).count() < MIN_SHARED
            })
            .collect()
    }

    /// The subject that lies in the read without any difference, in either
    /// orientation, if it is the nearest subject for certain: the longest
    /// one, then the first of the database, then the read as written.
    /// Found by one pass over the read, without looking for candidates.
    ///
    /// `None` also where another subject may cost nothing: the read holds
    /// a letter that is none of the four bases (an N is no difference to
    /// any subject, another letter is the same as itself in a subject),
    /// or a subject with an N would be preferred.
    pub(super) fn unchanged_subject(&self, read: &[u8], scoring: &Scoring) -> Option<Hit> {
        let unchanged = self.unchanged.as_ref()?;
        if !read
            .iter()
            .all(|letter| matches!(letter, b'A' | b'C' | b'G' | b'T'))
        {
            return None;
        }
        // (length, subject, reverse-complemented) and where the match ends.
        let mut best: Option<((usize, usize, bool), usize)> = None;
        unchanged
            .patterns
            .each_occurrence(read, |pattern, start, end| {
                let found = (
                    end - start,
                    unchanged.subjects[pattern / 2],
                    pattern % 2 == 1,
                );
                let better = match &best {
                    None => true,
                    Some((held, _)) => {
                        (found.0, held.1, held.2) > (held.0, found.1, found.2)
                        // The same subject again: on the other strand the
                        // last occurrence is the first of the turned read.
                        || (found == *held && found.2)
                    }
                };
                if better {
                    best = Some((found, end));
                }
            });
        let ((length, subject, minus_strand), end) = best?;
        if let Some((other_length, other)) = unchanged.other {
            let preferred = other_length > length || (other_length == length && other < subject);
            if preferred {
                return None;
            }
        }
        // Position in the read as it matches the subject.
        let start = if minus_strand {
            read.len() - end
        } else {
            end - length
        };
        let ops = vec![Op::Match; length];
        Some(Hit {
            subject,
            minus_strand,
            read_length: read.len(),
            path: Path {
                score: scoring.score_of(&ops),
                subject_start: 0,
                subject_end: length,
                read_start: start,
                read_end: start + length,
                ops,
                at_band_edge: false,
            },
        })
    }
}
