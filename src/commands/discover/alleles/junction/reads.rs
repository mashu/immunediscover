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
//! reads of a longer sequence. The other genes only choose between ends
//! that reads of the gene show: where every read of a gene has a base
//! more than its entries, the gene is taken as the database has it.
//! What the other genes did not decide is a guess, and the run says so
//! ([`TwoEnds`]).

use std::cmp::Reverse;
use std::collections::HashMap;

use rayon::prelude::*;

use super::TELLING_BASES;
use crate::commands::discover::alleles::flanks::contexts::{Contexts, Side};
use crate::commands::discover::alleles::flanks::versions::{
    differences_of, VersionSettings, MIN_READS,
};
use crate::commands::discover::alleles::plate::Donor;

/// The most readings of one side of a gene. Chosen: a gene has a few;
/// what comes after them, by reads, is reads with several errors.
const MOST_READINGS: usize = 64;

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

/// The first bases of a flank, as many as tell where it begins.
type Start = [u8; TELLING_BASES];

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
}

impl End {
    fn of(side: Side, members: &[&Contexts], others: OtherGenes, rules: &VersionSettings) -> End {
        let mut end = End {
            side,
            others,
            readings: Vec::new(),
            of_flank: HashMap::new(),
        };
        end.sort_into_readings(members, rules.max_variation);
        end.see_what_donors_show(members, rules.min_share);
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

    /// Which reading is taken for the end of the gene, of all those that
    /// lie to one another by a shift.
    fn decide(&mut self, max_variation: f64) {
        let mut order: Vec<usize> = (0..self.readings.len()).collect();
        order.sort_by_key(|&number| {
            let reading = &self.readings[number];
            (
                Reverse(reading.in_its_own_right),
                Reverse(reading.reads >= u64::from(MIN_READS)),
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

    /// Whether a read with this flank goes on beyond the end of the gene.
    fn goes_on(&self, flank: &[u8]) -> bool {
        if let Some(&number) = self.of_flank.get(flank) {
            return self.readings[number].bases > 0;
        }
        // The read ends before it tells where the flank begins. It goes
        // on if it begins like reads that do and like no others.
        let begins_like = |goes_on: bool| {
            (self.readings.iter())
                .filter(|reading| (reading.bases > 0) == goes_on)
                .any(|reading| reading.flank.starts_with(flank))
        };
        begins_like(true) && !begins_like(false)
    }

    /// The readings that donors show in their own right beside the one
    /// that was taken for the end of the gene.
    fn seen_twice<'a>(&'a self, gene: &'a str) -> impl Iterator<Item = TwoEnds> + 'a {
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
    /// Nothing but the number of reads.
    ByReads,
    /// That no read of the gene shows the other end. So many other genes
    /// begin there.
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
    genes: &'a [(&'a str, Vec<usize>)],
    /// Of every gene its two sides.
    ends: Vec<[End; 2]>,
}

impl<'a> Junctions<'a> {
    /// `genes` are the names of the genes and the numbers of their
    /// entries; `contexts` is what the reads show around every entry.
    pub fn of(
        genes: &'a [(&'a str, Vec<usize>)],
        contexts: &[Contexts],
        starts: &Starts,
        rules: &VersionSettings,
    ) -> Self {
        let ends = (genes.par_iter().enumerate())
            .map(|(gene, (_, members))| {
                let members: Vec<&Contexts> = members.iter().map(|&a| &contexts[a]).collect();
                Side::BOTH.map(|side| End::of(side, &members, starts.beside(gene, side), rules))
            })
            .collect();
        Junctions { genes, ends }
    }

    /// Take the reads out of `contexts` that go on beyond the end of
    /// their gene, on either side: they are reads of a longer sequence.
    pub fn leave_out_longer(&self, contexts: &mut [Contexts]) {
        for ((_, members), ends) in self.genes.iter().zip(&self.ends) {
            for &a in members {
                contexts[a]
                    .retain(|context| !(ends.iter()).any(|end| end.goes_on(context.on(end.side))));
            }
        }
    }

    /// The genes that end in two places: by their own reads, or by their
    /// reads and those of the other genes.
    pub fn two_ends(&self) -> Vec<TwoEnds> {
        (self.genes.iter().zip(&self.ends))
            .flat_map(|((gene, _), ends)| ends.iter().map(move |end| (gene, end)))
            .flat_map(|(gene, end)| end.seen_twice(gene).chain(end.seen_in_other_genes(gene)))
            .collect()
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

    /// The reads that are left of every flank of the first entry, and
    /// the genes that end in two places.
    fn left(
        genes: &[(&str, Vec<usize>)],
        mut contexts: Vec<Contexts>,
    ) -> (Vec<(String, u32)>, Vec<TwoEnds>) {
        let starts = Starts::of(genes, &contexts);
        let junctions = Junctions::of(genes, &contexts, &starts, &RULES);
        junctions.leave_out_longer(&mut contexts);
        let mut left: Vec<(String, u32)> = (contexts[0].iter())
            .map(|(context, reads)| {
                let flank = String::from_utf8(context.after.to_vec()).unwrap();
                (flank, reads)
            })
            .collect();
        left.sort();
        (left, junctions.two_ends())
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
