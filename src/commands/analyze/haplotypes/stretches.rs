//! Where one stretch of a locus ends and the next begins.
//!
//! Over a few neighbouring genes the chromosomes of a cohort come in a
//! few versions. Over more genes they come in more, because chromosomes
//! are put together anew from one generation to the next, at some places
//! more often than at others. A stretch is a run of genes whose versions
//! are inherited in one piece.
//!
//! The locus is cut so that the chromosomes of the cohort are described
//! most briefly (the principle of the minimum description length, as it
//! is used to find haplotype blocks). A stretch is described by the list
//! of its haplotypes, each spelled out gene by gene with how common it
//! is, and by saying of every chromosome which of them it carries. Joining two runs of genes
//! pays when their versions go together: the joined list is hardly
//! longer, and one says of every chromosome once which version it
//! carries, not twice. It does not pay when they have nothing to do with
//! each other: the list would have to hold every combination.

use rayon::prelude::*;

use super::model::{Gene, Run};

/// What decides the haplotypes and the stretches.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// The chance that an allele a donor carries is not seen.
    pub missed: f64,
    /// A haplotype on at least this many chromosomes is common.
    pub min_chromosomes: f64,
}

/// A run is not made longer once describing it takes this many times
/// what describing its genes one by one takes: it is no stretch, and no
/// longer run from the same gene will be.
const NOT_WORTH_IT: f64 = 1.5;

/// The bits it takes to describe the chromosomes of the cohort over a
/// run of genes: every haplotype that a chromosome carries, spelled out
/// gene by gene with how common it is, and for every chromosome which
/// haplotype it carries.
fn description(run: &Run, genes: &[Gene]) -> f64 {
    let all: f64 = 2.0 * run.pairs.len() as f64;
    // To spell a haplotype out: one of the states of every gene.
    let spelled: f64 = genes
        .iter()
        .map(|gene| ((gene.alleles.len() + 1) as f64).log2())
        .sum();
    let mut haplotypes = 0.0;
    let mut naming = 0.0;
    for &chromosomes in &run.chromosomes {
        // A haplotype is listed once. One that is only a part of a
        // chromosome's guess counts for that part: where nothing can be
        // told, every chromosome ends up listed by itself.
        haplotypes += chromosomes.min(1.0);
        if chromosomes > 0.0 {
            naming -= chromosomes * (chromosomes / all).log2();
        }
    }
    // The list: every haplotype spelled out, and how common each is, to
    // the precision that this many chromosomes can tell.
    let listed = haplotypes * spelled + (haplotypes - 1.0).max(0.0) / 2.0 * all.log2();
    listed + naming
}

/// A run of neighbouring genes with its haplotypes.
#[derive(Debug)]
pub struct Stretch {
    /// The first and the last gene, as places in the locus.
    pub first: usize,
    pub last: usize,
    pub run: Run,
    /// The share of the chromosomes its common haplotypes account for.
    pub accounted: f64,
}

/// What it takes to describe every run that starts at `first`, gene by
/// gene, as long as it is worth looking at.
fn descriptions_from(first: usize, genes: &[Gene], alone: &[Run], settings: &Settings) -> Vec<f64> {
    let mut run = alone[first].clone();
    let mut one_by_one = description(&run, &genes[first..=first]);
    let mut costs = vec![one_by_one];
    for next in (first + 1)..genes.len() {
        run = run.with(&genes[next], &alone[next], settings.missed);
        one_by_one += description(&alone[next], &genes[next..=next]);
        let cost = description(&run, &genes[first..=next]);
        costs.push(cost);
        if cost > NOT_WORTH_IT * one_by_one {
            break;
        }
    }
    costs
}

/// The first genes of the stretches: the cuts with which the whole
/// takes the least to describe. `costs[i][k]` is what the run of `k + 1`
/// genes from gene `i` takes.
fn cuts(costs: &[Vec<f64>]) -> Vec<usize> {
    let genes = costs.len();
    // The least cost of the first `j` genes, and where their last stretch begins.
    let mut least = vec![f64::INFINITY; genes + 1];
    let mut begins = vec![0; genes + 1];
    least[0] = 0.0;
    for end in 1..=genes {
        for first in 0..end {
            let Some(cost) = costs[first].get(end - 1 - first) else {
                continue;
            };
            let cost = least[first] + cost;
            // Of two ways that take the same, the one with the longer
            // last stretch.
            if cost < least[end] - 1e-9 {
                least[end] = cost;
                begins[end] = first;
            }
        }
    }
    let mut firsts = Vec::new();
    let mut end = genes;
    while end > 0 {
        firsts.push(begins[end]);
        end = begins[end];
    }
    firsts.reverse();
    firsts
}

/// The stretches of a locus whose genes are given in their order.
pub fn stretches(genes: &[Gene], settings: &Settings) -> Vec<Stretch> {
    if genes.is_empty() {
        return Vec::new();
    }
    let alone: Vec<Run> = genes
        .par_iter()
        .map(|gene| Run::of_gene(gene, settings.missed))
        .collect();
    let costs: Vec<Vec<f64>> = (0..genes.len())
        .into_par_iter()
        .map(|first| descriptions_from(first, genes, &alone, settings))
        .collect();
    let firsts = cuts(&costs);
    let ends = firsts.iter().skip(1).copied().chain([genes.len()]);
    let bounds: Vec<(usize, usize)> = firsts.iter().copied().zip(ends).collect();
    bounds
        .into_par_iter()
        .map(|(first, end)| {
            let mut run = alone[first].clone();
            for next in (first + 1)..end {
                run = run.with(&genes[next], &alone[next], settings.missed);
            }
            let accounted = run.accounted(settings.min_chromosomes);
            Stretch {
                first,
                last: end - 1,
                run,
                accounted,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::analyze::haplotypes::model::State;

    #[test]
    fn the_cuts_are_those_with_which_the_whole_takes_least() {
        // Four genes. The first two and the last two take little as
        // pairs; any run across the middle takes much.
        let costs = vec![
            vec![10.0, 12.0, 40.0, 60.0],
            vec![10.0, 30.0, 50.0],
            vec![10.0, 12.0],
            vec![10.0],
        ];
        assert_eq!(cuts(&costs), [0, 2]);
        // When the whole takes least in one piece, it is one stretch.
        let one = vec![vec![10.0, 12.0, 14.0], vec![10.0, 12.0], vec![10.0]];
        assert_eq!(cuts(&one), [0]);
        // When joining never pays, every gene stands alone.
        let apart = vec![vec![10.0, 25.0, 40.0], vec![10.0, 25.0], vec![10.0]];
        assert_eq!(cuts(&apart), [0, 1, 2]);
        // Runs that were not looked at cannot be stretches.
        let short = vec![vec![10.0, 30.0], vec![10.0, 12.0], vec![10.0]];
        assert_eq!(cuts(&short), [0, 1]);
        assert_eq!(cuts(&[vec![3.0]]), [0]);
    }

    #[test]
    fn genes_that_go_together_are_one_stretch_and_a_free_gene_is_another() {
        // Sixty donors. A and B come in two versions that go together; C
        // has two alleles of its own that have nothing to do with them.
        let mut a: Vec<Vec<State>> = Vec::new();
        let mut c: Vec<Vec<State>> = Vec::new();
        for donor in 0..60 {
            a.push(match donor % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            });
            c.push(match (donor / 4) % 4 {
                0 => vec![1],
                1 => vec![2],
                _ => vec![1, 2],
            });
        }
        let gene = |name: &str, seen: &Vec<Vec<State>>| Gene {
            name: name.to_string(),
            alleles: vec![format!("{name}*01"), format!("{name}*02")],
            seen: seen.clone(),
        };
        let genes = [gene("A", &a), gene("B", &a), gene("C", &c)];
        let settings = Settings {
            missed: 0.02,
            min_chromosomes: 6.0,
        };
        let found = stretches(&genes, &settings);
        assert_eq!(
            found
                .iter()
                .map(|stretch| (stretch.first, stretch.last))
                .collect::<Vec<_>>(),
            [(0, 1), (2, 2)]
        );
        assert!(found[0].accounted > 0.95);
        assert!(stretches(&[], &settings).is_empty());
    }
}
