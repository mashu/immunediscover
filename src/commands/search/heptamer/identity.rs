//! Which sequence a rebuilt end makes: an allele of the database, or a
//! sequence near one.
//!
//! What a sequence is called and how far it is from the database follows
//! from its bases alone, not from the allele whose shortened form led to
//! it. Alleles that differ only in their last bases are found by the same
//! shortened form; a read of one of them is that allele, whichever of
//! them is asked.
//!
//! With `--ignore-start` the first bases of the alleles are not looked
//! at, and a read may not hold them. Sequences are then compared without
//! them, and the sequence that is reported has them as its nearest allele
//! has them.

use std::collections::HashMap;

use crate::distance::levenshtein;
use crate::seq::Allele;

/// The allele of the database a sequence is, or is nearest to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Identity {
    /// The allele, by its place in the database.
    pub allele: usize,
    /// Differences between the sequence and the allele, in the part that
    /// is compared: 0 for a sequence that is the allele.
    pub distance: usize,
}

/// The database as sequences are compared with it.
pub struct Compared<'a> {
    db: &'a [Allele],
    /// How many bases at the start of every allele are not compared.
    ignored: usize,
    /// The compared part of an allele to the first allele that has it.
    first_with: HashMap<&'a [u8], usize>,
}

/// The part of an allele that is compared: without `ignored` bases at its
/// start.
fn compared_part(allele: &Allele, ignored: usize) -> &[u8] {
    allele.sequence.as_bytes().get(ignored..).unwrap_or(&[])
}

impl<'a> Compared<'a> {
    /// `ignored` bases at the start of every allele are left out.
    pub fn new(db: &'a [Allele], ignored: usize) -> Self {
        let mut first_with = HashMap::new();
        for (index, allele) in db.iter().enumerate() {
            first_with
                .entry(compared_part(allele, ignored))
                .or_insert(index);
        }
        Compared {
            db,
            ignored,
            first_with,
        }
    }

    fn part(&self, allele: usize) -> &'a [u8] {
        compared_part(&self.db[allele], self.ignored)
    }

    /// The identity of `bases`, the compared part of a sequence. `found_by`
    /// are alleles known to be near it (those whose shortened form the
    /// read holds); they only save work, the answer does not depend on
    /// them.
    ///
    /// A sequence that is in the database is the first allele with these
    /// bases. Any other is nearest to the allele with the fewest
    /// substituted, inserted and deleted bases beside it, and of several
    /// such alleles to the first in the database.
    pub fn identify(&self, bases: &str, found_by: &[u32]) -> Identity {
        let bases = bases.as_bytes();
        if let Some(&allele) = self.first_with.get(bases) {
            return Identity {
                allele,
                distance: 0,
            };
        }
        // No allele further away than the nearest of `found_by` needs a
        // look.
        let mut limit = found_by
            .iter()
            .map(|&allele| differences(self.part(allele as usize), bases))
            .min()
            .unwrap_or(usize::MAX);
        let mut nearest = None;
        for allele in 0..self.db.len() {
            if let Some(distance) = within(self.part(allele), bases, limit) {
                nearest = Some(Identity { allele, distance });
                if distance == 0 {
                    break;
                }
                // Only an allele that is nearer replaces an earlier one.
                limit = distance - 1;
            }
        }
        nearest.unwrap_or(Identity {
            allele: 0,
            distance: differences(self.part(0), bases),
        })
    }

    /// The sequence as it is reported: the bases that were not compared,
    /// as the allele of `identity` has them, and `bases`.
    pub fn whole(&self, bases: &str, identity: Identity) -> String {
        let allele = self.db[identity.allele].sequence.as_bytes();
        let start = &allele[..self.ignored.min(allele.len())];
        let mut sequence = String::with_capacity(start.len() + bases.len());
        sequence.push_str(&String::from_utf8_lossy(start));
        sequence.push_str(bases);
        sequence
    }
}

/// What two sequences share at their start and at their end does not
/// count among their differences.
fn without_shared_ends<'b>(a: &'b [u8], b: &'b [u8]) -> (&'b [u8], &'b [u8]) {
    let start = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    let (a, b) = (&a[start..], &b[start..]);
    let end = a
        .iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    (&a[..a.len() - end], &b[..b.len() - end])
}

/// Substituted, inserted and deleted bases between two sequences
/// ([`levenshtein`]), worked out on the part where they differ.
pub fn differences(a: &[u8], b: &[u8]) -> usize {
    let (a, b) = without_shared_ends(a, b);
    levenshtein(a, b)
}

/// The [`differences`] between two sequences if they are at most `limit`.
///
/// Only the alignments that can stay within the limit are followed, and
/// the work stops where none of them does: for two sequences that are far
/// apart, after a few bases.
pub fn within(a: &[u8], b: &[u8], limit: usize) -> Option<usize> {
    let (a, b) = without_shared_ends(a, b);
    let (a, b) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let (n, m) = (a.len(), b.len());
    if m - n > limit {
        return None;
    }
    if n == 0 {
        return Some(m);
    }
    let limit = limit.min(m);
    // More than any number of differences, and room to add to it.
    const FAR: usize = usize::MAX / 2;
    // `previous[j]`: differences between the first bases of `a` gone
    // through and the first `j` of `b`; within `limit` of the diagonal.
    let mut previous: Vec<usize> = (0..=m).map(|j| if j <= limit { j } else { FAR }).collect();
    let mut current = vec![FAR; m + 1];
    for i in 1..=n {
        let low = i.saturating_sub(limit).max(1);
        let high = (i + limit).min(m);
        current[low - 1] = if low == 1 && i <= limit { i } else { FAR };
        let mut least = current[low - 1];
        for j in low..=high {
            let value = (previous[j - 1] + usize::from(a[i - 1] != b[j - 1]))
                .min(previous[j] + 1)
                .min(current[j - 1] + 1);
            current[j] = value;
            least = least.min(value);
        }
        if high < m {
            current[high + 1] = FAR;
        }
        if least > limit {
            return None;
        }
        std::mem::swap(&mut previous, &mut current);
    }
    Some(previous[m]).filter(|&distance| distance <= limit)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A small generator, so that the tests draw the same sequences on
    /// every machine.
    struct Generator(u64);

    impl Generator {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) % n as u64) as usize
        }

        fn sequence(&mut self, length: usize) -> Vec<u8> {
            (0..length).map(|_| b"ACGT"[self.below(4)]).collect()
        }

        /// `sequence` with `changes` bases substituted, added or removed.
        fn changed(&mut self, sequence: &[u8], changes: usize) -> Vec<u8> {
            let mut changed = sequence.to_vec();
            for _ in 0..changes {
                let at = self.below(changed.len().max(1));
                match self.below(3) {
                    0 if !changed.is_empty() => changed[at] = b"ACGT"[self.below(4)],
                    1 => changed.insert(at, b"ACGT"[self.below(4)]),
                    _ if !changed.is_empty() => {
                        changed.remove(at);
                    }
                    _ => {}
                }
            }
            changed
        }
    }

    #[test]
    fn the_differences_within_a_limit_are_those_of_the_whole_comparison() {
        let mut generator = Generator(0x1234_5678_9ABC_DEF1);
        for round in 0..600 {
            let (first, second) = (generator.below(40), generator.below(40));
            let a = generator.sequence(first);
            let b = if round % 3 == 0 {
                generator.sequence(second)
            } else {
                let changes = generator.below(7);
                generator.changed(&a, changes)
            };
            let all = levenshtein(&a, &b);
            assert_eq!(differences(&a, &b), all, "{a:?} {b:?}");
            for limit in 0..=(all + 2) {
                let expected = (all <= limit).then_some(all);
                assert_eq!(within(&a, &b, limit), expected, "{a:?} {b:?} {limit}");
                assert_eq!(within(&b, &a, limit), expected, "{b:?} {a:?} {limit}");
            }
            assert_eq!(within(&a, &b, usize::MAX), Some(all));
        }
    }

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("G1*01", "AAACCCGGGTTTACGT"),
            // Another start, the same bases after it.
            Allele::new("G1*02", "TTTCCCGGGTTTACGT"),
            Allele::new("G2*01", "AAACCCGGGTTTAGGA"),
            Allele::new("G3*01", "GATTACAGATTACAGA"),
        ]
    }

    #[test]
    fn a_sequence_of_the_database_is_that_allele_whoever_found_it() {
        let db = db();
        let compared = Compared::new(&db, 0);
        for found_by in [&[][..], &[0], &[2], &[3, 1]] {
            assert_eq!(
                compared.identify("AAACCCGGGTTTAGGA", found_by),
                Identity {
                    allele: 2,
                    distance: 0
                }
            );
        }
    }

    #[test]
    fn another_sequence_is_nearest_to_the_allele_with_the_fewest_differences() {
        let db = db();
        let compared = Compared::new(&db, 0);
        // One base from G2*01, two from G1*01.
        for found_by in [&[][..], &[0], &[0, 2], &[3]] {
            assert_eq!(
                compared.identify("AAACCCGGGTTTAGGC", found_by),
                Identity {
                    allele: 2,
                    distance: 1
                },
                "{found_by:?}"
            );
        }
        // One base from G1*01 and from G2*01: the first of the database.
        for found_by in [&[][..], &[2], &[2, 0]] {
            assert_eq!(
                compared.identify("AAACCCGGGTTTACGA", found_by),
                Identity {
                    allele: 0,
                    distance: 1
                },
                "{found_by:?}"
            );
        }
    }

    #[test]
    fn bases_that_are_not_compared_come_from_the_nearest_allele() {
        let db = db();
        let compared = Compared::new(&db, 3);
        // G1*01 and G1*02 are the same without their first three bases:
        // the first of them is named.
        let identity = compared.identify("CCCGGGTTTACGT", &[1]);
        assert_eq!(
            identity,
            Identity {
                allele: 0,
                distance: 0
            }
        );
        assert_eq!(compared.whole("CCCGGGTTTACGT", identity), db[0].sequence);
        // A new end: the start of the nearest allele is put before it,
        // and the differences are those of the part that was read.
        let identity = compared.identify("CCCGGGTTTAGGC", &[]);
        assert_eq!(
            identity,
            Identity {
                allele: 2,
                distance: 1
            }
        );
        let whole = compared.whole("CCCGGGTTTAGGC", identity);
        assert_eq!(whole, "AAACCCGGGTTTAGGC");
        assert_eq!(levenshtein(whole.as_bytes(), db[2].sequence.as_bytes()), 1);
    }
}
