//! What the reads show of the ends of a gene.
//!
//! The reads that hold an entry of a gene unchanged show what follows it.
//! If a flank `F` follows an entry in some reads and `T` and then `F` in
//! others, of the same entry or of another entry of its gene, then the
//! junction is seen in two places, one base apart. One of the two is
//! where the gene ends; in the reads that show the other the sequence is
//! a base longer, or the flank a base shorter.
//!
//! The flanks that the reads of a gene show on one side are sorted into
//! *readings* that begin in the same place. Two readings are of one
//! junction if one of them is the other after some bases more
//! ([`shift_between`]). Of such readings one is taken for the end of the
//! gene:
//!
//! 1. Only a reading that a donor shows *in its own right* can be: at
//!    least [`MIN_READS`] of the reads of that donor that hold one entry,
//!    and at least [`VersionSettings::min_share`] of them. An error of
//!    reading does not shift the gene. Where every donor has too few
//!    reads for that, a reading that all of them together show in
//!    [`MIN_READS`] reads can be: fewer would give the gene no flank.
//! 2. Of those the one that begins like the flanks of most other genes
//!    of the plate ([`Starts`]): genes of one type end at the same
//!    signal, for example a heptamer.
//! 3. Of those the one most reads show.
//!
//! Reads in which bases stand before the reading that was taken are
//! reads of a longer sequence, and teach the entry nothing. In reads of
//! the other kind the flank seems to begin some bases too late: the entry
//! ends in the very bases the flank begins with. They are reads of a
//! shorter sequence, whose flank supplies the last bases of the entry
//! (`…AA` + `CACAGTG` holds the entry `…AAC`). The flank they show is
//! that of the gene, and it is taken from where it begins
//! ([`Contexts::adjust`]).
//!
//! The other genes only choose between ends that something shows: reads
//! of the gene, or a shorter entry of it in the database. Where every
//! read of a gene has a base more than its entries, or one less, the
//! gene is taken as the database has it. What the other genes did not
//! decide is a guess, and the run says so ([`TwoEnds`]).

use std::cmp::Reverse;
use std::collections::HashMap;

use rayon::prelude::*;

use super::{MOST_BASES_OFF, TELLING_BASES};
use crate::commands::discover::alleles::flanks::contexts::{Contexts, Side, Taken};
use crate::commands::discover::alleles::flanks::versions::{
    differences_of, VersionSettings, MIN_READS,
};
use crate::commands::discover::alleles::plate::Donor;
use crate::seq::{gene_of, Allele};

/// The most readings of one side of a gene. Chosen: a gene has a few;
/// what comes after them, by reads, is reads with several errors.
const MOST_READINGS: usize = 64;

/// The last bases of `entry` on `side`, as many as `bases`, as a flank
/// that began with them would have them: outwards.
fn last_bases(entry: &[u8], side: Side, bases: usize) -> Option<Vec<u8>> {
    match side {
        Side::After => Some(entry.get(entry.len().checked_sub(bases)?..)?.to_vec()),
        Side::Before => Some(entry.get(..bases)?.iter().rev().copied().collect()),
    }
}

/// The first bases of a flank, outwards, as many as tell where it
/// begins; none for a flank that has fewer.
fn start_of(flank: &[u8]) -> Option<Start> {
    flank.first_chunk().copied()
}

/// How two flanks of one side of a gene lie to one another.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Shift {
    /// The bases the one has before the other begins. Fewer than zero:
    /// the bases the other has before the one begins.
    bases: isize,
    /// The differences between the two, these bases among them.
    differences: usize,
}

/// How `flank` lies to `other`, both outwards; `None` if they are two
/// flanks that have nothing to do with one another.
///
/// Without a shift they are one flank if they differ in few bases
/// ([`differences_of`]). With a shift the same holds for what is left,
/// and the first [`TELLING_BASES`] of it are the same letter for letter.
/// Of several ways the one with the fewest differences counts, of those
/// the one with the greatest shift: what can be a base of the gene is
/// one. Where each could be the longer one with the same right, that
/// shift says nothing.
fn shift_between(flank: &[u8], other: &[u8], max_variation: f64) -> Option<Shift> {
    let mut nearest = differences_of(flank, other, max_variation).map(|differences| Shift {
        bases: 0,
        differences,
    });
    let furthest = (flank.len().max(other.len())).saturating_sub(TELLING_BASES);
    for bases in 1..=furthest {
        if nearest.is_some_and(|held| held.differences < bases) {
            break;
        }
        let beyond = |longer: &[u8], shorter: &[u8]| -> Option<usize> {
            let rest = longer.get(bases..)?;
            if start_of(rest)? != start_of(shorter)? {
                return None;
            }
            Some(bases + differences_of(rest, shorter, max_variation)?)
        };
        const NONE: usize = usize::MAX;
        let (longer, shorter) = (
            beyond(flank, other).unwrap_or(NONE),
            beyond(other, flank).unwrap_or(NONE),
        );
        let differences = longer.min(shorter);
        if longer != shorter && nearest.is_none_or(|held| differences <= held.differences) {
            let bases = bases as isize;
            nearest = Some(Shift {
                bases: if longer < shorter { bases } else { -bases },
                differences,
            });
        }
    }
    nearest
}

/// The first bases of a flank, outwards, as many as tell where it begins.
pub type Start = [u8; TELLING_BASES];

/// With which bases the flanks of the genes of a plate begin: of every
/// gene, on each side, those most of its reads show.
#[derive(Debug)]
pub struct Starts {
    of_genes: Vec<[Option<Start>; 2]>,
}

impl Starts {
    /// `genes` are the numbers of the entries of every gene; `contexts`
    /// is what the reads show around every entry.
    pub fn of(genes: &[(&str, Vec<usize>)], contexts: &[Contexts]) -> Starts {
        let most_reads = |members: &[usize], side: Side| {
            let mut reads: HashMap<Start, u64> = HashMap::new();
            for (context, n) in members.iter().flat_map(|&a| contexts[a].iter()) {
                if let Some(start) = start_of(context.on(side)) {
                    *reads.entry(start).or_default() += u64::from(n);
                }
            }
            most(reads).map(|(start, _)| start)
        };
        Starts {
            of_genes: (genes.iter())
                .map(|(_, members)| Side::BOTH.map(|side| most_reads(members, side)))
                .collect(),
        }
    }

    /// The bases with which the flanks of more than half of the genes
    /// other than `gene` begin on one side, if two at least do.
    pub fn signal_beside(&self, gene: usize, side: Side) -> Option<Start> {
        self.beside(gene, side).signal().map(|(start, _)| start)
    }

    /// The starts of all genes but `gene`, on one side.
    fn beside(&self, gene: usize, side: Side) -> OtherGenes {
        let mut genes: HashMap<Start, u64> = HashMap::new();
        for (other, starts) in self.of_genes.iter().enumerate() {
            if let Some(start) = starts[side as usize].filter(|_| other != gene) {
                *genes.entry(start).or_default() += 1;
            }
        }
        OtherGenes { genes }
    }
}

/// The start that has most; the first in the alphabet of several.
fn most(of_start: HashMap<Start, u64>) -> Option<(Start, u64)> {
    of_start
        .into_iter()
        .max_by_key(|&(start, count)| (count, Reverse(start)))
}

/// How the flanks of the other genes of the plate begin on one side of a
/// gene: how many of them with which bases.
#[derive(Debug)]
struct OtherGenes {
    genes: HashMap<Start, u64>,
}

impl OtherGenes {
    /// How many begin like `flank`.
    fn like(&self, flank: &[u8]) -> u64 {
        start_of(flank)
            .and_then(|start| self.genes.get(&start).copied())
            .unwrap_or(0)
    }

    /// The bases with which more than half of them begin, two at least,
    /// and how many do.
    fn signal(&self) -> Option<(Start, u64)> {
        let all: u64 = self.genes.values().sum();
        most(self.genes.clone()).filter(|&(_, genes)| genes >= 2 && genes * 2 > all)
    }
}

/// Flanks of one side of a gene that begin in the same place.
#[derive(Debug)]
struct Reading {
    /// The one of them that most reads show, outwards.
    flank: Vec<u8>,
    reads: u64,
    /// Whether a donor shows it in its own right.
    in_its_own_right: bool,
    /// The number of other genes whose flank begins like it.
    genes_like_it: u64,
    /// The reading that is taken for the end of the gene in its place,
    /// and the bases this one has before that one begins.
    end: usize,
    bases: isize,
}

/// One side of a gene.
#[derive(Debug)]
struct End {
    side: Side,
    others: OtherGenes,
    readings: Vec<Reading>,
    /// The reading of every flank the reads show.
    of_flank: HashMap<Box<[u8]>, usize>,
    /// The reading that a shorter entry of the database shows and no
    /// read, if there is one.
    by_entry: Option<usize>,
}

/// What a gene has to say about its ends.
#[derive(Clone, Copy)]
struct OfGene<'a> {
    /// The bases of its entries, with what the reads show around each.
    members: &'a [(&'a [u8], &'a Contexts)],
    /// The bases of its shorter entries, which are not searched for by
    /// themselves ([`super::pieces`]).
    shorter: &'a [&'a [u8]],
}

impl End {
    fn of(side: Side, gene: OfGene, others: OtherGenes, rules: &VersionSettings) -> End {
        let mut end = End {
            side,
            others,
            readings: Vec::new(),
            of_flank: HashMap::new(),
            by_entry: None,
        };
        let members: Vec<&Contexts> = gene.members.iter().map(|member| member.1).collect();
        end.sort_into_readings(&members, rules.max_variation);
        end.see_what_donors_show(&members, rules.min_share);
        end.see_what_a_shorter_entry_shows(gene);
        end.decide(rules.max_variation);
        end
    }

    /// The flank most reads show starts a reading. Every other joins the
    /// reading it is nearest to if it begins where that one does, or
    /// starts one of its own.
    fn sort_into_readings(&mut self, members: &[&Contexts], max_variation: f64) {
        let mut reads_of: HashMap<&[u8], u64> = HashMap::new();
        for (context, reads) in members.iter().flat_map(|contexts| contexts.iter()) {
            let flank = context.on(self.side);
            if start_of(flank).is_some() {
                *reads_of.entry(flank).or_default() += u64::from(reads);
            }
        }
        let mut flanks: Vec<(&[u8], u64)> = reads_of.into_iter().collect();
        flanks.sort_by_key(|&(flank, reads)| (Reverse(reads), flank));
        for (flank, reads) in flanks {
            let nearest = (self.readings.iter().enumerate())
                .filter_map(|(number, reading)| {
                    let shift = shift_between(flank, &reading.flank, max_variation)?;
                    Some((shift.differences, number, shift.bases))
                })
                .min();
            let home = match nearest {
                Some((_, number, 0)) => number,
                _ if self.readings.len() < MOST_READINGS => {
                    self.readings.push(Reading {
                        flank: flank.to_vec(),
                        reads: 0,
                        in_its_own_right: false,
                        genes_like_it: self.others.like(flank),
                        end: self.readings.len(),
                        bases: 0,
                    });
                    self.readings.len() - 1
                }
                _ => continue,
            };
            self.readings[home].reads += reads;
            self.of_flank.insert(flank.into(), home);
        }
    }

    /// Which readings a donor shows in its own right.
    fn see_what_donors_show(&mut self, members: &[&Contexts], min_share: f64) {
        for contexts in members {
            let mut all: HashMap<Donor, u64> = HashMap::new();
            let mut of_reading: HashMap<(usize, Donor), u64> = HashMap::new();
            for (context, donor, reads) in contexts.by_donor() {
                let reads = u64::from(reads);
                *all.entry(donor).or_default() += reads;
                if let Some(&number) = self.of_flank.get(context.on(self.side)) {
                    *of_reading.entry((number, donor)).or_default() += reads;
                }
            }
            for ((number, donor), reads) in of_reading {
                self.readings[number].in_its_own_right |=
                    reads >= u64::from(MIN_READS) && reads as f64 >= min_share * all[&donor] as f64;
            }
        }
    }

    /// Where the flanks of the other genes begin inside an entry of the
    /// gene that reads hold: the bases of the entry from there on, and
    /// the first flank of `reading` that shows it.
    fn inside_entry<'a>(
        &self,
        reading: &Reading,
        members: &[(&'a [u8], &Contexts)],
    ) -> Option<(&'a [u8], usize)> {
        let (signal, _) = self.others.signal()?;
        let held = |contexts: &Contexts| {
            contexts
                .iter()
                .any(|(context, _)| self.of_flank.contains_key(context.on(self.side)))
        };
        (members.iter())
            .filter(|(_, contexts)| held(contexts))
            .find_map(|&(entry, _)| {
                let inside = (1..=MOST_BASES_OFF).find(|&bases| {
                    last_bases(entry, self.side, bases)
                        .is_some_and(|last| signal.starts_with(&last))
                        && reading.flank.starts_with(&signal[bases..])
                })?;
                Some((entry, inside))
            })
    }

    /// A shorter entry of the gene shows an end that no read may show:
    /// where the flanks of the other genes begin inside a longer entry
    /// the reads hold, and an entry of the database ends right there,
    /// that is an end of the gene like one that reads show.
    fn see_what_a_shorter_entry_shows(&mut self, gene: OfGene) {
        let shown = (self.readings.iter())
            .any(|reading| reading.in_its_own_right && reading.genes_like_it > 0);
        if shown {
            return;
        }
        let found = (self.readings.iter())
            .filter(|reading| reading.in_its_own_right)
            .find_map(|reading| {
                let (entry, inside) = self.inside_entry(reading, gene.members)?;
                let ends_there = |shorter: &&[u8]| match self.side {
                    Side::After => entry[..entry.len() - inside].ends_with(shorter),
                    Side::Before => entry[inside..].starts_with(shorter),
                };
                gene.shorter.iter().any(ends_there).then(|| {
                    let mut flank = last_bases(entry, self.side, inside).unwrap_or_default();
                    flank.extend(&reading.flank);
                    flank.truncate(reading.flank.len());
                    flank
                })
            });
        if let Some(flank) = found {
            self.by_entry = Some(self.readings.len());
            self.readings.push(Reading {
                genes_like_it: self.others.like(&flank),
                flank,
                reads: 0,
                in_its_own_right: true,
                end: self.readings.len(),
                bases: 0,
            });
        }
    }

    /// Which reading is taken for the end of the gene, of all those that
    /// lie to one another by a shift.
    fn decide(&mut self, max_variation: f64) {
        let mut order: Vec<usize> = (0..self.readings.len()).collect();
        order.sort_by_key(|&number| {
            let reading = &self.readings[number];
            (
                Reverse(reading.in_its_own_right),
                Reverse(reading.reads >= u64::from(MIN_READS) || self.by_entry == Some(number)),
                Reverse(reading.genes_like_it),
                Reverse(reading.reads),
                number,
            )
        });
        let mut taken: Vec<usize> = Vec::new();
        for number in order {
            let flank = &self.readings[number].flank;
            let nearest = (taken.iter())
                .filter_map(|&end| {
                    let shift = shift_between(flank, &self.readings[end].flank, max_variation)?;
                    Some((shift.differences, end, shift.bases))
                })
                .min();
            match nearest {
                Some((_, end, bases)) => {
                    self.readings[number].end = end;
                    self.readings[number].bases = bases;
                }
                None => taken.push(number),
            }
        }
    }

    /// What becomes of a read that holds `entry` and shows this flank
    /// beside it: it goes on beyond the end of the gene, or its flank
    /// begins inside the entry, or neither.
    fn taken(&self, flank: &[u8], entry: &[u8]) -> Taken {
        if let Some(&number) = self.of_flank.get(flank) {
            let reading = &self.readings[number];
            return match reading.bases {
                1.. => Taken::Not,
                0 => Taken::AsItIs,
                // The entry has the bases the flank lacks: they are those
                // of the flank. An entry with other bases there ends
                // where it ends, before a flank that is shorter.
                inside => {
                    let begins = &self.readings[reading.end].flank;
                    let inside = inside.unsigned_abs();
                    match last_bases(entry, self.side, inside) {
                        Some(last) if begins.starts_with(&last) => Taken::FromInside(last),
                        _ => Taken::AsItIs,
                    }
                }
            };
        }
        // The read ends before it tells where the flank begins. It goes
        // on if it begins like reads that do and like no others.
        let begins_like = |goes_on: bool| {
            (self.readings.iter())
                .filter(|reading| (reading.bases > 0) == goes_on)
                .any(|reading| reading.flank.starts_with(flank))
        };
        match begins_like(true) && !begins_like(false) {
            true => Taken::Not,
            false => Taken::AsItIs,
        }
    }

    /// The readings that donors show in their own right beside the one
    /// that was taken for the end of the gene.
    fn seen_twice<'a>(&'a self, gene: &'a str) -> impl Iterator<Item = TwoEnds> + 'a {
        let by_entry = |reading: &Reading| self.by_entry == Some(reading.end);
        (self.readings.iter())
            .filter(|reading| reading.bases != 0 && reading.in_its_own_right)
            .map(move |reading| {
                let end = &self.readings[reading.end];
                // The reading with bases before the flank, and the other.
                let (with, without) = match reading.bases > 0 {
                    true => (reading, end),
                    false => (end, reading),
                };
                TwoEnds {
                    gene: gene.to_string(),
                    side: self.side,
                    flank: self.in_a_read(&without.flank[..TELLING_BASES]),
                    between: self.in_a_read(&with.flank[..reading.bases.unsigned_abs()]),
                    at_once: without.reads,
                    after_between: with.reads,
                    between_is_gene: reading.bases > 0,
                    begins: self.in_a_read(&end.flank[..TELLING_BASES]),
                    decided: match end.genes_like_it > reading.genes_like_it {
                        true if by_entry(reading) => Decided::ByEntry(end.genes_like_it),
                        true => Decided::ByGenes(end.genes_like_it),
                        false => Decided::ByReads,
                    },
                }
            })
    }

    /// The readings taken for an end of the gene of which other genes
    /// say that the gene goes on: their flanks begin in the same way,
    /// and that is found some bases further on. No read of the gene
    /// shows an entry without these bases.
    fn seen_in_other_genes<'a>(&'a self, gene: &'a str) -> impl Iterator<Item = TwoEnds> + 'a {
        let signal = self.others.signal();
        (self.readings.iter())
            .filter(|reading| {
                reading.bases == 0 && reading.in_its_own_right && reading.genes_like_it == 0
            })
            .filter_map(move |reading| {
                let (start, genes) = signal?;
                let bases = (reading.flank.windows(TELLING_BASES)).position(|at| at == start)?;
                Some(TwoEnds {
                    gene: gene.to_string(),
                    side: self.side,
                    flank: self.in_a_read(&start),
                    between: self.in_a_read(&reading.flank[..bases]),
                    at_once: 0,
                    after_between: reading.reads,
                    between_is_gene: false,
                    begins: self.in_a_read(&reading.flank[..TELLING_BASES]),
                    decided: Decided::AgainstGenes(genes),
                })
            })
    }

    /// The readings taken for an end of the gene of which other genes
    /// say that the gene ends earlier: their flanks begin with the last
    /// bases of an entry that reads hold. No read shows the gene without
    /// these bases, and no entry of the database does.
    fn seen_inside_an_entry(&self, gene: &str, of_gene: OfGene) -> Option<TwoEnds> {
        let (start, genes) = self.others.signal()?;
        (self.readings.iter())
            .filter(|reading| {
                reading.bases == 0 && reading.in_its_own_right && reading.genes_like_it == 0
            })
            .find_map(|reading| {
                let (_, inside) = self.inside_entry(reading, of_gene.members)?;
                Some(TwoEnds {
                    gene: gene.to_string(),
                    side: self.side,
                    flank: self.in_a_read(&start),
                    between: self.in_a_read(&start[..inside]),
                    at_once: reading.reads,
                    after_between: 0,
                    between_is_gene: true,
                    begins: self.in_a_read(&reading.flank[..TELLING_BASES]),
                    decided: Decided::AgainstGenes(genes),
                })
            })
    }

    /// Bases of a flank, given outwards, as they stand in a read.
    fn in_a_read(&self, outwards: &[u8]) -> String {
        let bases = outwards.iter().map(|&base| char::from(base));
        match self.side {
            Side::Before => bases.rev().collect(),
            Side::After => bases.collect(),
        }
    }
}

/// What decided where a gene ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Decided {
    /// The flanks of so many other genes begin in the same way.
    ByGenes(u64),
    /// The same, for an end that a shorter entry of the database shows
    /// and no read.
    ByEntry(u64),
    /// Nothing but the number of reads.
    ByReads,
    /// That no read of the gene shows the other end. So many other genes
    /// begin there: further on, or inside the entry
    /// ([`TwoEnds::between_is_gene`]).
    AgainstGenes(u64),
}

/// Two places in which one side of a gene ends by the reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TwoEnds {
    pub gene: String,
    pub side: Side,
    /// The first bases of the flank, and the bases between the two
    /// places, as they stand in a read.
    pub flank: String,
    pub between: String,
    /// Reads in which the flank follows an entry at once, and reads in
    /// which it follows after the bases between.
    pub at_once: u64,
    pub after_between: u64,
    /// Whether the bases between are taken for bases of the gene.
    pub between_is_gene: bool,
    /// The first bases of the flank as it is then taken to be, as they
    /// stand in a read.
    pub begins: String,
    pub decided: Decided,
}

/// The ends of the genes of a database, as the reads show them.
#[derive(Debug)]
pub struct Junctions<'a> {
    entries: &'a [Allele],
    genes: &'a [(&'a str, Vec<usize>)],
    /// Of every gene its two sides.
    ends: Vec<[End; 2]>,
    /// The genes that end in two places: by their own reads, or by their
    /// reads and those of the other genes.
    pub two_ends: Vec<TwoEnds>,
}

impl<'a> Junctions<'a> {
    /// `genes` are the names of the genes and the numbers of their
    /// `entries`; `shorter` are entries of the database that lie in
    /// longer ones of their gene; `contexts` is what the reads show
    /// around every entry.
    pub fn of(
        entries: &'a [Allele],
        shorter: &[Allele],
        genes: &'a [(&'a str, Vec<usize>)],
        contexts: &[Contexts],
        starts: &Starts,
        rules: &VersionSettings,
    ) -> Self {
        let of_genes: Vec<([End; 2], Vec<TwoEnds>)> = (genes.par_iter().enumerate())
            .map(|(number, (gene, members))| {
                let bases = |a: usize| entries[a].sequence.as_bytes();
                let members: Vec<(&[u8], &Contexts)> =
                    members.iter().map(|&a| (bases(a), &contexts[a])).collect();
                let shorter: Vec<&[u8]> = (shorter.iter())
                    .filter(|entry| gene_of(&entry.name) == *gene)
                    .map(|entry| entry.sequence.as_bytes())
                    .collect();
                let of_gene = OfGene {
                    members: &members,
                    shorter: &shorter,
                };
                let ends = Side::BOTH
                    .map(|side| End::of(side, of_gene, starts.beside(number, side), rules));
                let two_ends = (ends.iter())
                    .flat_map(|end| {
                        (end.seen_twice(gene))
                            .chain(end.seen_in_other_genes(gene))
                            .chain(end.seen_inside_an_entry(gene, of_gene))
                    })
                    .collect();
                (ends, two_ends)
            })
            .collect();
        let (ends, two_ends): (Vec<[End; 2]>, Vec<Vec<TwoEnds>>) = of_genes.into_iter().unzip();
        Junctions {
            entries,
            genes,
            ends,
            two_ends: two_ends.into_iter().flatten().collect(),
        }
    }

    /// Let every flank in `contexts` begin where its gene ends: reads
    /// that go on beyond the end of their gene, on either side, are taken
    /// out, and a flank that begins inside the entry is given the bases
    /// of the entry it begins with.
    pub fn settle(&self, contexts: &mut [Contexts]) {
        for ((_, members), ends) in self.genes.iter().zip(&self.ends) {
            for &a in members {
                let entry = self.entries[a].sequence.as_bytes();
                contexts[a].adjust(|side, flank| ends[side as usize].taken(flank, entry));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::gotoh::tests::Dice;
    use crate::commands::discover::alleles::flanks::contexts::Context;

    const RULES: VersionSettings = VersionSettings {
        max_variation: 0.15,
        min_share: 0.05,
    };

    /// A flank of twenty bases, outwards, that begins with a heptamer.
    const FLANK: &str = "CACAGTGAATCAGCTTACGG";
    /// Another one, of another gene, with the same heptamer.
    const OTHER: &str = "CACAGTGTCGGATTCACTAG";

    /// The bases `flank` has before `other` begins.
    fn shift(flank: &str, other: &str) -> Option<isize> {
        shift_between(flank.as_bytes(), other.as_bytes(), RULES.max_variation).map(|s| s.bases)
    }

    #[test]
    fn a_flank_that_follows_further_bases_begins_later_by_them() {
        for between in ["T", "TA", "CCG", "TTGAC", "CATTGACCAGT"] {
            let later = &format!("{between}{FLANK}")[..20];
            let bases = between.len() as isize;
            assert_eq!(shift(later, FLANK), Some(bases), "{between}");
            assert_eq!(shift(FLANK, later), Some(-bases), "{between}");
        }
        // The first base of the flank twice: what can be a base of the
        // gene is one.
        assert_eq!(shift(&format!("C{FLANK}")[..20], FLANK), Some(1));
        // One error in the flank changes nothing about it.
        assert_eq!(shift("TCACAGTGAATCACCTTACG", FLANK), Some(1));
    }

    #[test]
    fn a_change_inside_a_flank_moves_no_end() {
        assert_eq!(shift(FLANK, FLANK), Some(0));
        // Another first base, another base further on, a base more and a
        // base less behind the first.
        assert_eq!(shift("TACAGTGAATCAGCTTACGG", FLANK), Some(0));
        assert_eq!(shift("CACAGTGAATCACCTTACGG", FLANK), Some(0));
        assert_eq!(shift("CACTAGTGAATCAGCTTACG", FLANK), Some(0));
        assert_eq!(shift("CAAGTGAATCAGCTTACGGA", FLANK), Some(0));
        // Two genes that share no more than the heptamer.
        assert_eq!(shift(OTHER, FLANK), None);
        // Fewer than seven bases of a flank tell nothing.
        assert_eq!(shift("TTGACTTGACTTGACACAGT", FLANK), None);
    }

    #[test]
    fn two_flanks_lie_to_one_another_alike_whichever_is_named_first() {
        let mut dice = Dice(0x5eed_0012);
        let mut shifted = 0;
        for _ in 0..4000 {
            let mut flank: Vec<u8> = dice.sequence(20);
            if dice.below(2) == 0 {
                // Few letters: many ways to lay the two.
                flank
                    .iter_mut()
                    .for_each(|base| *base = b"AC"[usize::from(*base > b'C')]);
            }
            let mut other: Vec<u8> = {
                let more = dice.below(4);
                dice.sequence(more)
            };
            other.extend(&flank);
            for _ in 0..dice.below(3) {
                let at = dice.below(other.len());
                other[at] = dice.base();
            }
            other.truncate(20);
            let one = shift_between(&flank, &other, RULES.max_variation);
            let two = shift_between(&other, &flank, RULES.max_variation);
            let turned = two.map(|shift| Shift {
                bases: -shift.bases,
                ..shift
            });
            assert_eq!(one, turned, "{flank:?} {other:?}");
            shifted += usize::from(one.is_some_and(|shift| shift.bases != 0));
        }
        assert!(shifted > 1000, "{shifted}");
    }

    /// What the reads show after an entry: (flank, donor, reads).
    fn after(seen: &[(&str, Donor, u32)]) -> Contexts {
        let mut contexts = Contexts::default();
        for &(flank, donor, reads) in seen {
            contexts.add(Context::around("", flank), donor, reads);
        }
        contexts
    }

    /// An entry that ends in no base a flank begins with.
    const ENTRY: &str = "GATTACAGATTACACCGTTAGG";

    /// The reads that are left of every flank of the first entry, and
    /// the genes that end in two places.
    fn left(
        genes: &[(&str, Vec<usize>)],
        mut contexts: Vec<Contexts>,
    ) -> (Vec<(String, u32)>, Vec<TwoEnds>) {
        let starts = Starts::of(genes, &contexts);
        let entries = vec![Allele::new("", ENTRY); contexts.len()];
        let junctions = Junctions::of(&entries, &[], genes, &contexts, &starts, &RULES);
        junctions.settle(&mut contexts);
        let mut left: Vec<(String, u32)> = (contexts[0].iter())
            .map(|(context, reads)| {
                let flank = String::from_utf8(context.after.to_vec()).unwrap();
                (flank, reads)
            })
            .collect();
        left.sort();
        (left, junctions.two_ends)
    }

    #[test]
    fn reads_that_go_on_as_the_gene_are_left_out() {
        let genes = [("A", vec![0, 1]), ("B", vec![2])];
        let longer = &format!("T{FLANK}")[..20];
        // Most reads of the entry show the longer sequence; the flank of
        // the gene is the one that begins like that of another gene.
        let contexts = vec![
            after(&[(longer, 0, 60), (FLANK, 1, 40)]),
            Contexts::default(),
            after(&[(OTHER, 0, 80)]),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads, [(FLANK.to_string(), 40)]);
        let expected = TwoEnds {
            gene: "A".to_string(),
            side: Side::After,
            flank: "CACAGTG".to_string(),
            between: "T".to_string(),
            at_once: 40,
            after_between: 60,
            between_is_gene: true,
            begins: "CACAGTG".to_string(),
            decided: Decided::ByGenes(1),
        };
        assert_eq!(two_ends, [expected]);
        // Another entry of the gene shows where it ends.
        let contexts = vec![
            after(&[(longer, 0, 20)]),
            after(&[(FLANK, 1, 90)]),
            Contexts::default(),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads, []);
        assert_eq!(two_ends[0].decided, Decided::ByReads);
        assert!(two_ends[0].between_is_gene);
        // Where nothing tells, most reads decide, and that is known.
        let contexts = vec![
            after(&[(longer, 0, 60), (FLANK, 1, 40)]),
            Contexts::default(),
            Contexts::default(),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads, [(FLANK.to_string(), 40), (longer.to_string(), 60)]);
        assert_eq!(two_ends[0].decided, Decided::ByReads);
        assert!(!two_ends[0].between_is_gene);
    }

    /// What becomes of the flanks after an entry that ends in the base
    /// the flank of its gene begins with, and what is said of the gene.
    fn settled(
        shorter: &[&str],
        entry: &str,
        seen: &[(&str, Donor, u32)],
    ) -> (Vec<(String, u32)>, Vec<TwoEnds>) {
        let genes = [("A", vec![0]), ("B", vec![1]), ("C", vec![2])];
        let entries: Vec<Allele> = [("A*01", entry), ("B*01", ENTRY), ("C*01", ENTRY)]
            .map(|(name, bases)| Allele::new(name, bases))
            .to_vec();
        let shorter: Vec<Allele> = (shorter.iter())
            .map(|bases| Allele::new("A*02", *bases))
            .collect();
        let others = after(&[(OTHER, 0, 80)]);
        let mut contexts = vec![after(seen), others.clone(), others];
        let starts = Starts::of(&genes, &contexts);
        let junctions = Junctions::of(&entries, &shorter, &genes, &contexts, &starts, &RULES);
        junctions.settle(&mut contexts);
        let mut left: Vec<(String, u32)> = (contexts[0].iter())
            .map(|(context, reads)| {
                let flank = String::from_utf8(context.after.to_vec()).unwrap();
                (flank, reads)
            })
            .collect();
        left.sort();
        (left, junctions.two_ends)
    }

    /// An entry that ends in the first base of the flanks.
    const ENDS_IN_C: &str = "GATTACAGATTACACCGTTAGAAC";

    #[test]
    fn a_flank_that_begins_inside_an_entry_is_taken_from_there() {
        let flank = &FLANK[..19];
        let late = &FLANK[1..];
        // One donor carries the entry, another an allele without its
        // last base: its flank supplies that base.
        let (reads, two_ends) = settled(&[], ENDS_IN_C, &[(flank, 0, 40), (late, 1, 60)]);
        assert_eq!(reads, [(flank.to_string(), 100)]);
        assert_eq!(two_ends.len(), 1);
        assert_eq!(two_ends[0].decided, Decided::ByGenes(2));
        assert_eq!(
            (two_ends[0].flank.as_str(), two_ends[0].between.as_str()),
            ("ACAGTGA", "C")
        );
        assert!(!two_ends[0].between_is_gene);
        // An entry that ends in another base has a shorter flank.
        let (reads, _) = settled(&[], ENTRY, &[(flank, 0, 40), (late, 1, 60)]);
        assert_eq!(reads, [(late.to_string(), 60), (flank.to_string(), 40)]);
    }

    #[test]
    fn a_shorter_entry_shows_where_its_gene_ends() {
        let late = &FLANK[1..];
        let shorter = &ENDS_IN_C[..ENDS_IN_C.len() - 1];
        // Every donor carries the shorter entry, none the longer one.
        let (reads, two_ends) = settled(&[shorter], ENDS_IN_C, &[(late, 0, 60)]);
        assert_eq!(reads, [(format!("C{late}")[..19].to_string(), 60)]);
        assert_eq!(two_ends.len(), 1);
        assert_eq!(two_ends[0].decided, Decided::ByEntry(2));
        // Also when it lacks bases at its other end.
        let (reads, _) = settled(&[&shorter[4..]], ENDS_IN_C, &[(late, 0, 60)]);
        assert_eq!(reads, [(format!("C{late}")[..19].to_string(), 60)]);
        // Without it the gene is taken as the database has it, and that
        // is said. An entry that ends elsewhere shows nothing of this.
        for other in [&[][..], &[&ENDS_IN_C[..ENDS_IN_C.len() - 2]]] {
            let (reads, two_ends) = settled(other, ENDS_IN_C, &[(late, 0, 60)]);
            assert_eq!(reads, [(late.to_string(), 60)]);
            assert_eq!(two_ends.len(), 1);
            assert_eq!(two_ends[0].decided, Decided::AgainstGenes(2));
            assert_eq!(
                (two_ends[0].between.as_str(), two_ends[0].at_once),
                ("C", 60)
            );
            assert!(two_ends[0].between_is_gene);
        }
        // Reads that show the end leave nothing open.
        let (reads, two_ends) = settled(&[], ENDS_IN_C, &[(&FLANK[..19], 0, 60)]);
        assert_eq!(reads, [(FLANK[..19].to_string(), 60)]);
        assert_eq!(two_ends, []);
    }

    #[test]
    fn a_gene_that_other_genes_say_goes_on_is_taken_as_it_is_and_named() {
        let genes = [("A", vec![0]), ("B", vec![1]), ("C", vec![2])];
        let longer = &format!("TG{FLANK}")[..20];
        let contexts = vec![
            after(&[(longer, 0, 60), (FLANK, 0, 1)]),
            after(&[(OTHER, 0, 80)]),
            after(&[(OTHER, 0, 80)]),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads, [(FLANK.to_string(), 1), (longer.to_string(), 60)]);
        assert_eq!(two_ends.len(), 1);
        let ends = &two_ends[0];
        assert_eq!((ends.gene.as_str(), ends.between.as_str()), ("A", "TG"));
        assert_eq!(ends.decided, Decided::AgainstGenes(2));
        assert!(!ends.between_is_gene);
    }

    #[test]
    fn an_error_of_reading_moves_no_end() {
        let genes = [("A", vec![0]), ("B", vec![1])];
        let longer = &format!("T{FLANK}")[..20];
        // The gene is followed by a T; one read in a hundred of a donor
        // lacks it, and then begins like the flank of the other gene.
        let contexts = vec![
            after(&[
                (longer, 0, 990),
                (FLANK, 0, 10),
                (longer, 1, 40),
                (FLANK, 1, 2),
            ]),
            after(&[(OTHER, 0, 80)]),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads.len(), 2);
        assert_eq!(two_ends, []);
    }

    #[test]
    fn a_single_read_does_not_take_a_gene_its_flank() {
        let genes = [("A", vec![0]), ("B", vec![1])];
        let longer = &format!("T{FLANK}")[..20];
        // No donor has reads enough to show an end by itself.
        let shallow: Vec<(&str, Donor, u32)> = (0..10).map(|donor| (longer, donor, 2)).collect();
        let contexts = vec![
            after(&[shallow, vec![(FLANK, 10, 1)]].concat()),
            after(&[(OTHER, 0, 80)]),
        ];
        let (reads, two_ends) = left(&genes, contexts);
        assert_eq!(reads, [(FLANK.to_string(), 1), (longer.to_string(), 20)]);
        assert_eq!(two_ends, []);
    }

    #[test]
    fn a_read_that_ends_before_the_flank_tells_nothing() {
        let genes = [("A", vec![0]), ("B", vec![1])];
        let longer = &format!("T{FLANK}")[..20];
        let contexts = vec![
            after(&[
                (FLANK, 0, 60),
                (longer, 0, 40),
                ("", 0, 5),
                ("CAC", 0, 4),
                ("TCA", 0, 3),
            ]),
            after(&[(OTHER, 0, 80)]),
        ];
        // Three bases that only the longer sequence shows are of it.
        let (reads, _) = left(&genes, contexts);
        let reads: Vec<(&str, u32)> = reads.iter().map(|(f, n)| (f.as_str(), *n)).collect();
        assert_eq!(reads, [("", 5), ("CAC", 4), (FLANK, 60)]);
    }
}
