//! With which bases the flanks of the genes of a plate begin.
//!
//! Genes of one type end at the same signal, for example a heptamer: how
//! the flanks of the other genes begin tells where one gene ends.

use std::cmp::Reverse;
use std::collections::HashMap;

use super::TELLING_BASES;
use crate::commands::discover::alleles::flanks::contexts::{Contexts, Side};

/// The first bases of a flank, outwards, as many as tell where it begins.
pub type Start = [u8; TELLING_BASES];

/// The first bases of a flank, outwards, as many as tell where it
/// begins; none for a flank that has fewer.
pub(super) fn start_of(flank: &[u8]) -> Option<Start> {
    flank.first_chunk().copied()
}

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
    pub(super) fn beside(&self, gene: usize, side: Side) -> OtherGenes {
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
pub(super) struct OtherGenes {
    genes: HashMap<Start, u64>,
}

impl OtherGenes {
    /// How many begin like `flank`.
    pub(super) fn like(&self, flank: &[u8]) -> u64 {
        start_of(flank)
            .and_then(|start| self.genes.get(&start).copied())
            .unwrap_or(0)
    }

    /// The bases with which more than half of them begin, two at least,
    /// and how many do.
    pub(super) fn signal(&self) -> Option<(Start, u64)> {
        let all: u64 = self.genes.values().sum();
        most(self.genes.clone()).filter(|&(_, genes)| genes >= 2 && genes * 2 > all)
    }
}
