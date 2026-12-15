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

use super::limits::{self, Chromosomes, Support};
use super::model::{Gene, State};
use super::pairs::together;
use super::stretches::Stretch;
use super::Found;
use crate::error::Result;
use crate::frame::{Column, Frame};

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

/// The blocks of a stretch on at least `min_chromosomes` chromosomes,
/// the one on most chromosomes first.
pub fn blocks(stretch: &Stretch, genes: &[Gene], min_chromosomes: usize) -> Vec<Block> {
    let run = &stretch.run;
    let all = run.all_chromosomes();
    // What every allele comes with.
    let mut with: BTreeMap<(usize, State), BTreeSet<(usize, State)>> = BTreeMap::new();
    for pair in together(stretch, genes) {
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

/// One row for every allele of every block.
pub(super) fn blocks_frame(found: &[Found], min_chromosomes: usize) -> Result<Frame> {
    let mut locus: Vec<&str> = Vec::new();
    let mut stretch_id: Vec<Option<i64>> = Vec::new();
    let mut block_id: Vec<Option<i64>> = Vec::new();
    let mut block_alleles: Vec<Option<i64>> = Vec::new();
    let mut chromosomes: Vec<Option<f64>> = Vec::new();
    let mut donors_sure: Vec<Option<i64>> = Vec::new();
    let mut support: Vec<&str> = Vec::new();
    let mut gene: Vec<&str> = Vec::new();
    let mut gene_at: Vec<Option<i64>> = Vec::new();
    let mut allele: Vec<&str> = Vec::new();
    let mut id = 0;
    for one in found {
        for stretch in &one.stretches {
            id += 1;
            for (rank, block) in blocks(stretch, &one.genes, min_chromosomes)
                .iter()
                .enumerate()
            {
                for &(place, state) in &block.states {
                    let of = &one.genes[stretch.first + place];
                    locus.push(one.locus.as_deref().unwrap_or(""));
                    stretch_id.push(Some(id));
                    block_id.push(Some(rank as i64 + 1));
                    block_alleles.push(Some(block.states.len() as i64));
                    chromosomes.push(Some(block.written().value()));
                    donors_sure.push(Some(block.donors_sure as i64));
                    support.push(Support::of(block.donors_sure).word());
                    gene.push(&of.name);
                    gene_at.push(Some((stretch.first + place) as i64 + 1));
                    allele.push(of.name_of(state));
                }
            }
        }
    }
    Frame::from_columns([
        ("locus", Column::from_strings(locus)),
        ("stretch_id", Column::Int(stretch_id)),
        ("block_id", Column::Int(block_id)),
        ("block_alleles", Column::Int(block_alleles)),
        ("chromosomes", Column::Float(chromosomes)),
        ("donors_sure", Column::Int(donors_sure)),
        ("support", Column::from_strings(support)),
        ("gene", Column::from_strings(gene)),
        ("gene_at", Column::Int(gene_at)),
        ("allele", Column::from_strings(allele)),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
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
        let blocks = blocks(&found[0], &genes, 4);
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
        assert_eq!(blocks(&found[0], &genes, 100).len(), 1);
        assert!(blocks(&found[0], &genes, 120).is_empty());
    }
}
