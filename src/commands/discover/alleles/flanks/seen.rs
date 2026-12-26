//! What the reads show around the alleles: the two passes over the
//! reads of [`super::learn::learn_flanks`].

use rayon::prelude::*;

use super::contexts::{Context, Contexts};
use super::locate::{Locator, Scratch};
use super::{tolerance_of, ExtensionSettings};
use crate::align::chance::ChanceLimits;
use crate::commands::discover::alleles::junction::{Start, MOST_BASES_OFF};
use crate::commands::discover::alleles::plate::{changed_while_running, EachRead, ReadBases};
use crate::error::Result;
use crate::seq::dna::reverse_complement;
use crate::seq::Allele;

const CHUNK: usize = 50_000;

/// What the first pass over the reads shows.
#[derive(Debug, Default)]
pub(super) struct Seen {
    /// Around every allele: the reads that hold it unchanged.
    pub(super) unchanged: Vec<Contexts>,
    /// Around the places one difference from every watched allele.
    pub(super) beside: Vec<Contexts>,
    /// The reads that hold an allele unchanged, as far as that says
    /// which allele they are reads of.
    pub(super) settled: Marks,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Unchanged,
    Beside,
}

/// An allele met in a read: its number, the bases around it and how it
/// was met.
type Sighting = (usize, Context, Kind);

/// Which reads of a table hold an allele unchanged: one bit for a read.
#[derive(Debug, Default)]
pub(super) struct Marks {
    bits: Vec<u64>,
    reads: usize,
}

impl Marks {
    fn push(&mut self, mark: bool) {
        let (word, bit) = (self.reads / 64, self.reads % 64);
        if word == self.bits.len() {
            self.bits.push(0);
        }
        self.bits[word] |= u64::from(mark) << bit;
        self.reads += 1;
    }

    /// The mark of a read; none for a read that was not pushed.
    fn of(&self, read: usize) -> bool {
        self.bits
            .get(read / 64)
            .is_some_and(|word| word >> (read % 64) & 1 == 1)
    }
}

/// A value of every allele, for every target ([`Targets`]).
fn of_targets<T: Copy>(of_allele: &[T]) -> Vec<T> {
    of_allele.iter().chain(of_allele).copied().collect()
}

/// What is looked for in the reads: every allele as it is written and
/// reverse-complemented, and how near a read must be to count.
pub(super) struct Targets {
    /// Targets `0..n` are the alleles, `n..2n` their reverse complements
    /// (an allele that cannot be complemented is only searched forward).
    sequences: Vec<String>,
    /// The number of alleles (`n`).
    alleles: usize,
    /// Of every allele: the differences chance allows at its length.
    pub(super) chance: Vec<Option<usize>>,
    /// Of every allele: the most differences at which a read counts for
    /// it ([`tolerance_of`]).
    pub(super) tolerance: Vec<usize>,
    /// Of every allele: whether it is watched (chance allows it no
    /// difference).
    pub(super) watched: Vec<bool>,
    /// Of every target: whether its allele is watched.
    both: Vec<bool>,
    /// The bases looked at before and after an allele.
    before: usize,
    after: usize,
}

impl Targets {
    pub(super) fn new(db: &[Allele], settings: &ExtensionSettings) -> Targets {
        let sequences: Vec<String> = db
            .iter()
            .map(|a| a.sequence.clone())
            .chain(
                db.iter()
                    .map(|a| reverse_complement(&a.sequence).unwrap_or_else(|| a.sequence.clone())),
            )
            .collect();
        let mut limits = ChanceLimits::default();
        let chance: Vec<Option<usize>> = db.iter().map(|a| limits.of(a.sequence.len())).collect();
        let tolerance: Vec<usize> = db
            .iter()
            .zip(&chance)
            .map(|(allele, chance)| {
                tolerance_of(allele.sequence.len(), settings.max_distance, *chance)
            })
            .collect();
        let watched: Vec<bool> = chance.iter().map(|c| c.is_none_or(|l| l == 0)).collect();
        Targets {
            sequences,
            alleles: db.len(),
            both: of_targets(&watched),
            chance,
            tolerance,
            watched,
            before: settings.forward,
            after: settings.reverse,
        }
    }

    pub(super) fn locator(&self) -> Result<Locator<'_>> {
        Locator::new(&self.sequences, &of_targets(&self.tolerance), &self.both)
    }

    /// The allele a target stands for, and what `read` shows around
    /// `start..end`, written like the allele.
    fn context(
        &self,
        read: &str,
        target: usize,
        start: usize,
        end: usize,
    ) -> Option<(usize, Context)> {
        let (n, before, after) = (self.alleles, self.before, self.after);
        let prefix = &read[start.saturating_sub(before)..start];
        let suffix = &read[end..(end + after).min(read.len())];
        if target < n {
            return Some((target, Context::around(prefix, suffix)));
        }
        let allele = target - n;
        if self.sequences[target] == self.sequences[allele] {
            return None; // already counted as written
        }
        // What follows the match in the read precedes the allele, and
        // the other way round.
        let (prefix, suffix) = (
            reverse_complement(&read[end..(end + before).min(read.len())])?,
            reverse_complement(&read[start.saturating_sub(after)..start])?,
        );
        Some((allele, Context::around(&prefix, &suffix)))
    }
}

/// What the reads that hold an allele unchanged show around it, and
/// around the places one difference from a watched allele; which reads
/// hold an allele unchanged.
pub(super) fn see_unchanged(
    targets: &Targets,
    locator: &Locator,
    pass: &mut impl FnMut(&mut EachRead) -> Result<()>,
) -> Result<Seen> {
    let mut seen = Seen {
        unchanged: vec![Contexts::default(); targets.alleles],
        beside: vec![Contexts::default(); targets.alleles],
        settled: Marks::default(),
    };
    pass(&mut |reads: &[ReadBases]| {
        for chunk in reads.chunks(CHUNK) {
            let per_read: Vec<(Vec<Sighting>, bool)> = chunk
                .par_iter()
                .map_init(Scratch::default, |scratch, read| {
                    sightings(targets, locator, read.bases, scratch)
                })
                .collect();
            for (read, (found, is_settled)) in chunk.iter().zip(per_read) {
                seen.settled.push(is_settled);
                for (allele, context, kind) in found {
                    let contexts = match kind {
                        Kind::Unchanged => &mut seen.unchanged[allele],
                        Kind::Beside => &mut seen.beside[allele],
                    };
                    contexts.add(context, read.donor, 1);
                }
            }
        }
        Ok(())
    })?;
    Ok(seen)
}

/// The alleles a read holds unchanged, and the places one difference
/// from a watched allele, with what the read shows around them; and
/// whether the read is settled: it holds an allele unchanged that is not
/// watched.
fn sightings(
    targets: &Targets,
    locator: &Locator,
    read: &str,
    scratch: &mut Scratch,
) -> (Vec<Sighting>, bool) {
    let unchanged = locator.unchanged(read);
    let mut found: Vec<Sighting> = Vec::new();
    for hit in &unchanged {
        if let Some((allele, context)) = targets.context(read, hit.target, hit.start, hit.end) {
            found.push((allele, context, Kind::Unchanged));
        }
    }
    for hit in locator.neighbours(read, &unchanged, scratch) {
        if let Some((allele, context)) = targets.context(read, hit.target, hit.start, hit.end) {
            found.push((allele, context, Kind::Beside));
        }
    }
    // A read that holds an allele unchanged is a read of
    // that allele and near no other; but a watched allele
    // lies in reads of anything, by chance.
    let settled = unchanged.iter().any(|hit| !targets.both[hit.target]);
    (found, settled)
}

/// What the second pass looks for.
pub(super) struct Near<'a> {
    /// The alleles whose near reads are wanted.
    pub(super) wanted: &'a [bool],
    /// The reads that are settled already.
    pub(super) settled: &'a Marks,
    /// Of every allele, before and after it: the bases with which the
    /// flanks of most other genes begin, outwards.
    pub(super) signals: &'a [[Option<Start>; 2]],
}

/// The bases with which the flanks of a target begin, as they stand in
/// a read: what ends where the target starts, and what starts where it
/// ends.
#[derive(Debug, Clone, Default)]
struct Signals {
    before: Option<String>,
    after: Option<String>,
}

impl Signals {
    /// Those of every target: the alleles, then their reverse
    /// complements.
    fn of_targets(of_alleles: &[[Option<Start>; 2]]) -> Vec<Signals> {
        let text = |bases: Vec<u8>| String::from_utf8_lossy(&bases).into_owned();
        let written = (of_alleles.iter()).map(|[before, after]| Signals {
            before: before.map(|start| text(start.iter().rev().copied().collect())),
            after: after.map(|start| text(start.to_vec())),
        });
        let written: Vec<Signals> = written.collect();
        let turned = |bases: &Option<String>| bases.as_deref().and_then(reverse_complement);
        let complements: Vec<Signals> = (written.iter())
            .map(|signals| Signals {
                before: turned(&signals.after),
                after: turned(&signals.before),
            })
            .collect();
        [written, complements].concat()
    }

    /// Where the gene starts and ends in `read` that was laid on it at
    /// `start..end` with differences. A difference near an end leaves
    /// open where the gene ends: a missing last base looks like a wrong
    /// one, and the flank like one that begins a base late. Where the
    /// flanks of the other genes begin at most [`MOST_BASES_OFF`] bases
    /// from there, that is the end; the nearest such place counts, of
    /// two the one that leaves the gene more bases.
    fn ends(&self, read: &str, start: usize, end: usize) -> (usize, usize) {
        let read = read.as_bytes();
        // First where the gene is longer, then where it is shorter.
        let off = (0..=MOST_BASES_OFF).flat_map(|bases| [(bases, 0), (0, bases)]);
        let begins = |at: usize, signal: &str| {
            read.get(..at)
                .is_some_and(|r| r.ends_with(signal.as_bytes()))
        };
        let ends = |at: usize, signal: &str| {
            read.get(at..)
                .is_some_and(|r| r.starts_with(signal.as_bytes()))
        };
        let first = self.before.as_deref().and_then(|signal| {
            (off.clone())
                .filter_map(|(more, fewer)| (start + fewer).checked_sub(more))
                .find(|&at| begins(at, signal))
        });
        let last = self.after.as_deref().and_then(|signal| {
            (off.clone())
                .filter_map(|(more, fewer)| (end + more).checked_sub(fewer))
                .find(|&at| ends(at, signal))
        });
        match (first.unwrap_or(start), last.unwrap_or(end)) {
            (first, last) if first < last => (first, last),
            _ => (start, end),
        }
    }
}

/// What the reads that hold no allele unchanged show around every wanted
/// allele they are nearest to, and the number of such reads.
pub(super) fn see_near(
    targets: &Targets,
    locator: &Locator,
    near: &Near,
    pass: &mut impl FnMut(&mut EachRead) -> Result<()>,
) -> Result<(Vec<Contexts>, usize)> {
    let mut around = vec![Contexts::default(); targets.alleles];
    let mut near_reads = 0usize;
    let wanted: Vec<bool> = of_targets(near.wanted);
    let signals = Signals::of_targets(near.signals);
    let settled = near.settled;
    let mut first = 0usize;
    pass(&mut |reads: &[ReadBases]| {
        if first + reads.len() > settled.reads {
            return Err(changed_while_running());
        }
        for chunk in reads.chunks(CHUNK) {
            let per_read: Vec<Vec<(usize, Context)>> = chunk
                .par_iter()
                .enumerate()
                .map_init(Scratch::default, |scratch, (at, read)| {
                    let read = read.bases;
                    if settled.of(first + at) {
                        return Vec::new();
                    }
                    locator
                        .nearest(read, &wanted, scratch)
                        .into_iter()
                        .filter_map(|hit| {
                            let (start, end) = signals[hit.target].ends(read, hit.start, hit.end);
                            targets.context(read, hit.target, start, end)
                        })
                        .collect()
                })
                .collect();
            first += chunk.len();
            for (read, found) in chunk.iter().zip(per_read) {
                near_reads += usize::from(!found.is_empty());
                for (allele, context) in found {
                    around[allele].add(context, read.donor, 1);
                }
            }
        }
        Ok(())
    })?;
    if first != settled.reads {
        return Err(changed_while_running());
    }
    Ok((around, near_reads))
}
