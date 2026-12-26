//! What there is to say of every stretch, worked out once: the
//! haplotypes that are listed, the two of every donor, the alleles that
//! lie together and the blocks. The tables ([`super::tables`]) and the
//! messages of the command are written from it.

use super::blocks::{blocks, Block};
use super::cohort::Gene;
use super::limits::{self, Chromosomes, Probability};
use super::pairs::{together, Together};
use super::run::Run;
use super::stretches::Stretch;

/// Genes that lie beside one another, with the stretches they are cut
/// into.
pub struct Locus {
    /// Its name; nothing for a gene of which it is not known where it
    /// lies, and which stands alone.
    pub name: Option<String>,
    /// The donors of whom something is known there, by their places in
    /// the cohort. The genes hold what these show, in this order.
    pub donors: Vec<usize>,
    pub genes: Vec<Gene>,
    pub stretches: Vec<Stretch>,
}

/// One haplotype of a stretch, as it is written.
pub struct Listed {
    /// Its place among the haplotypes of the run.
    at: usize,
    pub chromosomes: Chromosomes,
    /// Its share of the chromosomes of the donors of the locus:
    /// `chromosomes` of two for every donor.
    pub frequency: f64,
    /// Donors whose most likely pair has it.
    pub donors: usize,
    /// Those of them whose pair is sure.
    pub donors_sure: usize,
}

/// The most likely pair of haplotypes of a donor in a stretch.
pub struct Carries {
    /// The place of the donor in the cohort.
    pub donor: usize,
    /// The places of the two among the haplotypes that are listed.
    pub listed: (usize, usize),
    pub probability: Probability,
    /// Alleles of the two that were not seen of the donor.
    pub missed: Vec<String>,
    /// Alleles that were seen of the donor and are on neither.
    pub left_out: Vec<String>,
}

/// One stretch, with all that is said of it.
pub struct Report<'a> {
    /// The number of the stretch, from 1, over all loci.
    pub id: usize,
    pub locus: Option<&'a str>,
    /// Its genes, along the locus.
    pub genes: &'a [Gene],
    /// The place of its first gene in the locus, from 1.
    pub first_gene_at: usize,
    pub stretch: &'a Stretch,
    /// Haplotypes that are listed, the one on most chromosomes first.
    pub haplotypes: Vec<Listed>,
    pub donors: Vec<Carries>,
    pub pairs: Vec<Together>,
    pub blocks: Vec<Block>,
}

/// The report of every stretch, along the loci.
pub fn reports(loci: &[Locus], min_chromosomes: usize) -> Vec<Report<'_>> {
    let stretches = loci
        .iter()
        .flat_map(|locus| locus.stretches.iter().map(move |stretch| (locus, stretch)));
    (1..)
        .zip(stretches)
        .map(|(id, (locus, stretch))| {
            let genes = &locus.genes[stretch.first..=stretch.last];
            let run = &stretch.run;
            let haplotypes = listed(run, min_chromosomes);
            let pairs = together(run, genes);
            Report {
                id,
                locus: locus.name.as_deref(),
                genes,
                first_gene_at: stretch.first + 1,
                stretch,
                donors: carries(run, genes, &locus.donors, &haplotypes),
                blocks: blocks(run, &pairs, min_chromosomes),
                haplotypes,
                pairs,
            }
        })
        .collect()
}

impl Report<'_> {
    /// The states of a listed haplotype, gene by gene.
    pub fn alleles_of(&self, listed: &Listed) -> impl Iterator<Item = (usize, &str)> {
        let states = &self.stretch.run.haplotypes[listed.at];
        self.genes
            .iter()
            .zip(states)
            .enumerate()
            .map(|(place, (gene, &state))| (place, gene.name_of(state)))
    }

    /// The listed haplotypes that are on at least `min_chromosomes`.
    pub fn common(&self, min_chromosomes: usize) -> usize {
        self.haplotypes
            .iter()
            .filter(|haplotype| haplotype.chromosomes.on_at_least(min_chromosomes))
            .count()
    }
}

/// The haplotypes of a run that are written: the common ones, and those
/// of the most likely pair of some donor. The one on most chromosomes
/// first, as the chromosomes are written; of two on as many, the one
/// whose alleles come first.
fn listed(run: &Run, min_chromosomes: usize) -> Vec<Listed> {
    let mut donors = vec![0usize; run.haplotypes.len()];
    let mut sure = vec![0usize; run.haplotypes.len()];
    for (pair, probability) in run.best_pairs().into_iter().flatten() {
        let other = (pair.b != pair.a).then_some(pair.b);
        for haplotype in std::iter::once(pair.a).chain(other) {
            donors[haplotype as usize] += 1;
            sure[haplotype as usize] += usize::from(probability.sure());
        }
    }
    let mut list: Vec<Listed> = (0..run.haplotypes.len())
        .map(|at| Listed {
            at,
            chromosomes: limits::chromosomes(run.chromosomes[at]),
            frequency: run.share(at),
            donors: donors[at],
            donors_sure: sure[at],
        })
        .filter(|haplotype| {
            haplotype.chromosomes.on_at_least(min_chromosomes) || haplotype.donors > 0
        })
        .collect();
    list.sort_by(|x, y| {
        y.chromosomes
            .value()
            .total_cmp(&x.chromosomes.value())
            .then_with(|| run.haplotypes[x.at].cmp(&run.haplotypes[y.at]))
    });
    list
}

/// The most likely pair of every donor of the locus. Its haplotypes are
/// among those listed.
fn carries(run: &Run, genes: &[Gene], donors: &[usize], listed: &[Listed]) -> Vec<Carries> {
    let mut rank = vec![None; run.haplotypes.len()];
    for (place, haplotype) in listed.iter().enumerate() {
        rank[haplotype.at] = Some(place);
    }
    run.best_pairs()
        .into_iter()
        .enumerate()
        .filter_map(|(donor, best)| {
            let (pair, probability) = best?;
            let (a, b) = (rank[pair.a as usize]?, rank[pair.b as usize]?);
            let (mut missed, mut left_out) = (Vec::new(), Vec::new());
            let states = run.haplotypes[pair.a as usize]
                .iter()
                .zip(&run.haplotypes[pair.b as usize]);
            for (gene, (&on_a, &on_b)) in genes.iter().zip(states) {
                let seen = &gene.seen[donor];
                let mut has = vec![on_a, on_b];
                has.dedup();
                let names = |states: Vec<_>| {
                    states
                        .into_iter()
                        .map(|state| gene.name_of(state).to_string())
                };
                left_out.extend(names(
                    seen.iter()
                        .filter(|&state| !has.contains(state))
                        .copied()
                        .collect(),
                ));
                has.retain(|state| *state != 0 && !seen.contains(state));
                missed.extend(names(has));
            }
            Some(Carries {
                donor: donors[donor],
                listed: (a.min(b), a.max(b)),
                probability,
                missed,
                left_out,
            })
        })
        .collect()
}
