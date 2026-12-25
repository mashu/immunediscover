//! Blocks: alleles of different genes of a stretch that are inherited
//! together.
//!
//! A haplotype says what a chromosome carries at every gene of a
//! stretch. A block is the part of it that holds: a few alleles, not
//! one of every gene, that many chromosomes carry together whatever
//! they carry at the other genes.
//!
//! Blocks are read off the pairs. One allele comes with another when
//! nearly all chromosomes with it carry the other and few of the
//! chromosomes without it do ([`super::pairs::Together::comes_with`]). An allele and all
//! that it comes with are a block. Alleles that all come with one
//! another give the same block, once.

use std::collections::{BTreeMap, BTreeSet};

use super::cohort::State;
use super::limits::{self, Chromosomes};
use super::pairs::Together;
use super::run::Run;

/// Alleles of a stretch that are inherited together.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    /// Its alleles: the place of the gene in the stretch and the state,
    /// along the stretch. State 0 is no allele of the gene.
    pub states: Vec<(usize, State)>,
    /// The chromosomes that carry all of them.
    pub chromosomes: f64,
    /// The donors in whom one chromosome is sure to carry all of them.
    pub donors_sure: usize,
}

impl Block {
    /// Its chromosomes, as they are written.
    pub fn written(&self) -> Chromosomes {
        limits::chromosomes(self.chromosomes)
    }
}

/// The blocks of a run on at least `min_chromosomes` chromosomes, the
/// one on most chromosomes first. `pairs` are the states that lie
/// together on its chromosomes ([`super::pairs::together`]).
pub fn blocks(run: &Run, pairs: &[Together], min_chromosomes: usize) -> Vec<Block> {
    let all = run.all_chromosomes();
    // What every allele comes with.
    let mut with: BTreeMap<(usize, State), BTreeSet<(usize, State)>> = BTreeMap::new();
    for pair in pairs {
        let (a, b) = ((pair.genes.0, pair.states.0), (pair.genes.1, pair.states.1));
        let comes = pair.comes_with(all, min_chromosomes);
        if comes.0 {
            with.entry(a).or_default().insert(b);
        }
        if comes.1 {
            with.entry(b).or_default().insert(a);
        }
    }
    // An allele and all it comes with; the same alleles once.
    let sets: BTreeSet<Vec<(usize, State)>> = with
        .into_iter()
        .map(|(one, mut others)| {
            others.insert(one);
            others.into_iter().collect()
        })
        .collect();
    let has = |haplotype: &[State], states: &[(usize, State)]| {
        states.iter().all(|&(gene, state)| haplotype[gene] == state)
    };
    let mut found: Vec<Block> = sets
        .into_iter()
        .map(|states| {
            let carries: Vec<bool> = run
                .haplotypes
                .iter()
                .map(|haplotype| has(haplotype, &states))
                .collect();
            let chromosomes = run
                .chromosomes
                .iter()
                .zip(&carries)
                .filter(|(_, &carries)| carries)
                .fold(0.0, |sum, (chromosomes, _)| sum + chromosomes);
            // In how many donors one of the two chromosomes is sure to carry the block.
            let donors_sure = run
                .pairs
                .iter()
                .zip(&run.likely)
                .filter(|(pairs, likely)| {
                    let carrying = pairs
                        .iter()
                        .zip(likely.iter())
                        .filter(|(pair, _)| carries[pair.a as usize] || carries[pair.b as usize])
                        .fold(0.0, |sum, (_, weight)| sum + weight);
                    limits::probability(carrying).sure()
                })
                .count();
            Block {
                states,
                chromosomes,
                donors_sure,
            }
        })
        .filter(|block| block.written().on_at_least(min_chromosomes))
        .collect();
    // By the chromosomes as they are written; of two on as many, the one
    // whose alleles come first.
    found.sort_by(|x, y| {
        y.written()
            .value()
            .total_cmp(&x.written().value())
            .then_with(|| x.states.cmp(&y.states))
    });
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::analyze::haplotypes::cohort::Gene;
    use crate::commands::analyze::haplotypes::pairs::together;
    use crate::commands::analyze::haplotypes::stretches::{stretches, Settings};

    fn gene(name: &str, alleles: usize, seen: Vec<Vec<State>>) -> Gene {
        Gene {
            name: name.to_string(),
            alleles: (1..=alleles).map(|k| format!("{name}*{k:02}")).collect(),
            seen,
        }
    }

    fn settings() -> Settings {
        Settings::new(0.03, 4)
    }

    /// What 90 donors carry at three genes. Their chromosomes come in
    /// four versions: A1 B1 C1 (half of them), A2 B2 C1 and A2 B2 C2 (a
    /// fifth each), A1 B1 C2 (a tenth).
    fn cohort() -> Vec<Gene> {
        let versions: [[State; 3]; 10] = [
            [1, 1, 1],
            [1, 1, 1],
            [1, 1, 1],
            [1, 1, 1],
            [1, 1, 1],
            [2, 2, 1],
            [2, 2, 1],
            [2, 2, 2],
            [2, 2, 2],
            [1, 1, 2],
        ];
        let mut seen = vec![Vec::new(); 3];
        for donor in 0..90 {
            let (one, other) = (versions[donor % 10], versions[(donor / 10 + donor) % 10]);
            for at in 0..3 {
                let mut alleles = vec![one[at], other[at]];
                alleles.sort_unstable();
                alleles.dedup();
                seen[at].push(alleles);
            }
        }
        vec![
            gene("A", 2, seen[0].clone()),
            gene("B", 2, seen[1].clone()),
            gene("C", 2, seen[2].clone()),
        ]
    }

    #[test]
    fn alleles_that_come_with_one_another_are_one_block() {
        let genes = cohort();
        let found = stretches(&genes, &settings());
        assert_eq!(found.len(), 1, "the three genes are one stretch");
        let run = &found[0].run;
        let blocks = blocks(run, &together(run, &genes), 4);
        // A1 is always with B1 and B1 with A1: one block, not two, and
        // the same for A2 and B2. The alleles of C go with either, and
        // are in no block. The block on most chromosomes comes first.
        assert_eq!(
            blocks
                .iter()
                .map(|block| block.states.clone())
                .collect::<Vec<_>>(),
            [vec![(0, 1), (1, 1)], vec![(0, 2), (1, 2)]]
        );
        // Six tenths of the 180 chromosomes, and four tenths.
        assert!((blocks[0].chromosomes - 108.0).abs() < 3.0, "{blocks:?}");
        assert!((blocks[1].chromosomes - 72.0).abs() < 3.0, "{blocks:?}");
        // Most donors with a block are sure to carry it.
        assert!(blocks[1].donors_sure >= 40, "{blocks:?}");
        assert!(blocks[0].donors_sure >= blocks[1].donors_sure, "{blocks:?}");
    }

    #[test]
    fn a_block_needs_enough_chromosomes() {
        let genes = cohort();
        let found = stretches(&genes, &settings());
        // Only the block on 108 chromosomes is on a hundred or more.
        let run = &found[0].run;
        let pairs = together(run, &genes);
        assert_eq!(blocks(run, &pairs, 100).len(), 1);
        assert!(blocks(run, &pairs, 120).is_empty());
    }
}
