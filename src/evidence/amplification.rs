//! How many reads one copy of a gene gives in a well.
//!
//! `ln(reads of gene g in well w) = well[w] + gene[g]`: the depth of the
//! well and the efficiency of the gene, fitted over the plate
//! ([`Fit`]). `exp(well + gene) / copies[g]` is then the expectation for
//! ONE copy.
//!
//! **Every cell with reads enters the fit**, however few reads it has. A
//! fit that kept only the cells above a number of reads would keep, of a
//! shallow well or a weakly amplified gene, the cells that chance lifted
//! over the line, and would take their level for the usual one. Both
//! factors are medians: the depth of a well is the level that at least
//! half of its genes reach, the efficiency of a gene the level that at
//! least half of the donors holding it reach. A gene missing on one
//! chromosome or present on three in some donors does not move them, and
//! of two levels that half of the values stand at each, the higher one is
//! taken for two copies: a donor lacks a gene on one chromosome far more
//! often than it holds one twice on both.
//!
//! **What a gene gives is asked of the donors who have it.** A donor who
//! lacks a gene can show a few stray reads of it: reads given to the wrong
//! well, or reads of a like gene with one base read wrong. Where most
//! donors lack the gene, most cells with reads of it are such strays. A
//! donor who shows no more than strays do ([`crate::stats::held`]) has no
//! part in the efficiency of the gene, and
//! the cell none in the depth of its well. Where so few donors have the
//! gene that the high level is one of strays as well, the gene has no
//! unit ([`Fit::leave_out_genes_told_by_strays`]).
//!
//! **A median needs a majority.** The depth of a well is told by three
//! genes or more ([`MIN_GENES_PER_WELL`]), the efficiency of a gene by
//! three donors or more ([`MIN_DONORS_PER_GENE`]); with fewer, one odd
//! value is the median. Where the plate does not tell, there is no unit
//! and no number of copies: nothing is assumed about the donor instead.
//! The same holds where one copy is expected to give fewer than
//! [`MIN_UNIT_READS`] reads.
//!
//! The total of a gene is taken over its alleles, and over the main ones
//! only (at least [`MAIN_RATIO`] of the best one in the well). Its
//! alleles are the database alleles, and the sequences outside the
//! database that take their place ([`complement`]): without those, a
//! gene whose common allele the database lacks would be measured on the
//! wells that hold one copy of a known allele, and every count of the
//! gene would come out doubled. Reads carrying errors, a sizeable share
//! of a 300 nt amplicon, do not enter the unit, and neither does a
//! sequence of another locus that the search assigned to the gene,
//! however abundant. A gene without alleles in enough donors is fitted on
//! all its main sequences.
//!
//! `copies[g]` is two unless the donors show otherwise ([`copies_shown`]):
//! where a donor holds two or more database alleles of a gene and the
//! smallest of them has clearly less than half of the reads, the smallest
//! is one copy, and its share of the total says how many copies there
//! are. That is a statement about the donors of the plate: every donor
//! counts once, whatever the number of its wells, and the gene has more
//! than two copies only if more than half of the donors holding it show
//! so. This rule takes an allele that amplifies poorly for one copy among
//! several, and cannot do otherwise. It is therefore asked of the
//! database alleles only: the sequences outside the database add to the
//! reads of a gene, but none of them makes the gene one of four copies.
//!
//! `copies[g]` is one where the donors show that most of those who hold
//! the gene hold it once ([`chromosomes`]): a gene that more than a third
//! of the chromosomes lack, or one whose common allele is neither in the
//! database nor found by [`complement`].

use std::collections::{HashMap, HashSet};

use super::chromosomes::{self, Held};
use super::complement;
use super::{Observation, Wells};
use crate::stats::held::OF_A_GENE;
use crate::stats::robust::{lower_median, mad, upper_median};
use crate::stats::tails::fair_coin_lower_tail;

/// Share of the best sequence a sequence needs to count towards its gene.
/// Chosen: an allele that amplifies at a quarter of the efficiency of the
/// one beside it still counts, and reads with errors, which reach a few
/// percent of what they were copied from, do not.
pub const MAIN_RATIO: f64 = 0.2;
/// Genes with reads a well needs for its depth to be told: the smallest
/// number in which one odd gene (missing on one chromosome, say) is
/// outvoted.
pub const MIN_GENES_PER_WELL: usize = 3;
/// Donors holding a gene that are needed for its efficiency to be told:
/// the smallest number in which one odd donor is outvoted.
pub const MIN_DONORS_PER_GENE: usize = 3;
/// Reads one copy must be expected to give for a number of copies to be
/// written. Chosen: with five reads expected a copy gives no read at all
/// in fewer than one well in a hundred (e^-5), and one stray read is a
/// fifth of a copy, below what counts as carried
/// ([`COPY_LIKE`](super::plate::COPY_LIKE)).
pub const MIN_UNIT_READS: f64 = 5.0;
/// Donors that must show more than two copies of a gene, besides being
/// more than half of the donors holding it. Chosen: fewer than five can
/// be a family or the wells of a control.
const MIN_MULTI_DONORS: usize = 5;
/// Share of the reads of a gene in a donor at or below which the smallest
/// allele shows more than two copies: 0.4 is halfway between one copy of
/// two (a half) and one copy of three (a third) on the scale of copies,
/// where the total over the smallest is 2.5.
const MULTI_SHARE: f64 = 0.4;
/// Chance below which the smallest allele of a donor has fewer reads than
/// half of them by more than the luck of the draw. Chosen: one donor in a
/// hundred with one copy of each of two alleles is then taken to show
/// more; a majority of the donors is not reached that way.
const BY_CHANCE: f64 = 0.01;
/// Copies of a gene that both chromosomes carry once.
const TWO: f64 = 2.0;
/// Copies of a gene are not counted beyond this. Chosen as a bound: a
/// smallest allele with less than an eighth of the reads of its gene is
/// no measure of one copy.
const MAX_COPIES: f64 = 8.0;
/// A gene whose usual level is below this share of that of the middle gene
/// of the plate, and which a donor holds at more than [`MAX_COPIES`] times
/// that level, is told by strays. Chosen: of the reads of a plate a few in
/// a hundred at most are given to the wrong well.
const STRAY_LEVEL: f64 = 0.05;
/// Rounds of the fit at most. It stops when a round changes nothing; the
/// bound is for a table whose medians keep swapping.
const MAX_ROUNDS: usize = 50;

/// The fitted well and gene factors (natural log scale).
#[derive(Debug, Clone)]
pub struct Amplification {
    /// Depth of every well; `NaN` where the plate does not tell.
    pub well: Vec<f64>,
    /// Efficiency of every gene; `NaN` where the plate does not tell.
    pub gene: Vec<f64>,
    pub genes: Vec<String>,
    /// Copies of every gene at the level `gene` gives: those a donor who
    /// holds the gene usually holds.
    pub copies: Vec<f64>,
    /// Whether the gene was fitted on its alleles: the database alleles
    /// and the sequences that take their place.
    pub from_database: Vec<bool>,
    /// Sequences outside the database counted with the alleles of every
    /// gene.
    pub added: Vec<usize>,
    gene_index: HashMap<String, usize>,
    /// Residuals of the fitted cells.
    pub residuals: Vec<f64>,
}

/// Reads of the main sequences of every gene in every well.
struct Mains {
    /// `[well][gene]`: the reads of the gene's main sequences together.
    total: Vec<Vec<f64>>,
    /// `[well][gene]`: how many main sequences that is.
    sequences: Vec<Vec<usize>>,
}

impl Mains {
    fn of<'a>(
        observations: impl Iterator<Item = &'a Observation> + Clone,
        gene_index: &HashMap<String, usize>,
        n_wells: usize,
    ) -> Self {
        let mut best = vec![vec![0u64; gene_index.len()]; n_wells];
        for o in observations.clone() {
            let cell = &mut best[o.well][gene_index[&o.gene]];
            *cell = (*cell).max(o.count);
        }
        let mut total = vec![vec![0.0; gene_index.len()]; n_wells];
        let mut sequences = vec![vec![0; gene_index.len()]; n_wells];
        for o in observations {
            let g = gene_index[&o.gene];
            if o.count as f64 >= MAIN_RATIO * best[o.well][g] as f64 {
                total[o.well][g] += o.count as f64;
                sequences[o.well][g] += 1;
            }
        }
        Mains { total, sequences }
    }

    /// Donors with reads of the gene.
    fn donors_with(&self, gene: usize, wells: &Wells) -> usize {
        wells
            .by_donor()
            .iter()
            .filter(|of_donor| of_donor.iter().any(|w| self.total[*w][gene] > 0.0))
            .count()
    }
}

/// Copies of a gene that one donor shows, from the reads of its main
/// database alleles in all its wells: `None` where it shows nothing but
/// two. With two alleles or more of which the smallest has clearly less
/// than half of the reads, the smallest is one copy.
fn copies_shown(reads: &[u64]) -> Option<f64> {
    let best = reads.iter().copied().max()?;
    let main = || {
        reads
            .iter()
            .copied()
            .filter(|n| *n as f64 >= MAIN_RATIO * best as f64)
    };
    let (alleles, total, smallest) = (main().count(), main().sum::<u64>(), main().min()?);
    let clearly_less = smallest as f64 <= MULTI_SHARE * total as f64
        && fair_coin_lower_tail(smallest, total) < BY_CHANCE;
    (alleles >= 2 && clearly_less).then_some(total as f64 / smallest as f64)
}

/// Copies of every gene that its database alleles show a donor usually to
/// hold: two, unless more than half of the donors holding the gene, and at
/// least [`MIN_MULTI_DONORS`], show more.
fn copies_by_alleles(
    observations: &[Observation],
    gene_index: &HashMap<String, usize>,
    wells: &Wells,
) -> Vec<f64> {
    // gene => donor => sequence => reads in all wells of the donor
    let mut held: Vec<HashMap<usize, HashMap<&str, u64>>> = vec![HashMap::new(); gene_index.len()];
    for o in observations.iter().filter(|o| o.is_database_allele()) {
        *held[gene_index[&o.gene]]
            .entry(wells.donor_of(o.well))
            .or_default()
            .entry(o.sequence.as_str())
            .or_default() += o.count;
    }
    held.iter()
        .map(|donors| {
            let shown: Vec<f64> = donors
                .values()
                .map(|alleles| {
                    let reads: Vec<u64> = alleles.values().copied().collect();
                    copies_shown(&reads).unwrap_or(TWO)
                })
                .collect();
            let more = shown.iter().filter(|copies| copies.round() > TWO).count();
            if more < MIN_MULTI_DONORS || 2 * more <= shown.len() {
                return TWO;
            }
            lower_median(&shown).round().clamp(TWO, MAX_COPIES)
        })
        .collect()
}

/// The reads of one copy, from the reads a well is expected to show of a
/// gene with `copies` copies: `None` where that is not a number, or fewer
/// than [`MIN_UNIT_READS`].
fn unit(gene_reads: f64, copies: f64) -> Option<f64> {
    let reads = gene_reads / copies;
    (reads.is_finite() && reads >= MIN_UNIT_READS).then_some(reads)
}

/// The factors fitted on the totals of the alleles of every gene, or, for
/// a gene without alleles in enough donors, of all its main sequences.
struct Fit {
    /// Whether the gene has alleles in enough donors.
    by_alleles: Vec<bool>,
    well: Vec<f64>,
    gene: Vec<f64>,
    /// Copies of every gene at the level `gene` gives.
    copies: Vec<f64>,
    residuals: Vec<f64>,
}

impl Fit {
    /// `copies` are those the database alleles show.
    fn of(alleles: &Mains, all: &Mains, copies: &[f64], wells: &Wells) -> Self {
        let n_genes = copies.len();
        let n_wells = wells.len();
        let by_alleles: Vec<bool> = (0..n_genes)
            .map(|g| alleles.donors_with(g, wells) >= MIN_DONORS_PER_GENE)
            .collect();
        // Every cell with reads, as the log of its reads.
        let mut cells: Vec<Vec<Option<f64>>> = (0..n_wells)
            .map(|w| {
                (0..n_genes)
                    .map(|g| {
                        let of = if by_alleles[g] { alleles } else { all };
                        Some(of.total[w][g]).filter(|t| *t > 0.0).map(f64::ln)
                    })
                    .collect()
            })
            .collect();
        let by_donor = wells.by_donor();
        // A gene in too few donors has no factor, and its cells say
        // nothing about the depth of their wells; a well with too few
        // genes has no depth, and its cells say nothing about its genes.
        // Leaving out the one can leave the other with too few.
        loop {
            let mut left_out = false;
            for g in 0..n_genes {
                let donors = by_donor
                    .iter()
                    .filter(|of_donor| of_donor.iter().any(|w| cells[*w][g].is_some()))
                    .count();
                if (1..MIN_DONORS_PER_GENE).contains(&donors) {
                    cells.iter_mut().for_each(|row| row[g] = None);
                    left_out = true;
                }
            }
            for row in cells.iter_mut() {
                if (1..MIN_GENES_PER_WELL).contains(&row.iter().flatten().count()) {
                    row.iter_mut().for_each(|cell| *cell = None);
                    left_out = true;
                }
            }
            if !left_out {
                break;
            }
        }
        let mut well = vec![f64::NAN; n_wells];
        let mut gene = vec![0.0; n_genes];
        // From which level on, above the depth of the well, a donor has
        // the gene. Below it stand strays, which say nothing.
        let mut least = vec![f64::NEG_INFINITY; n_genes];
        for _ in 0..MAX_ROUNDS {
            let before = (well.clone(), gene.clone());
            for (depth, row) in well.iter_mut().zip(&cells) {
                let levels: Vec<f64> = row
                    .iter()
                    .zip(gene.iter().zip(&least))
                    .filter_map(|(cell, (g, least))| {
                        cell.filter(|x| depth.is_nan() || x - *depth >= *least)
                            .map(|x| x - g)
                    })
                    .collect();
                *depth = upper_median(&levels);
            }
            for (g, factor) in gene.iter_mut().enumerate() {
                // Every donor once: the level of its wells, then of the donors.
                let levels: Vec<f64> = by_donor
                    .iter()
                    .map(|of_donor| {
                        let levels: Vec<f64> = of_donor
                            .iter()
                            .filter_map(|w| cells[*w][g].map(|x| x - well[*w]))
                            .collect();
                        upper_median(&levels)
                    })
                    .filter(|level| !level.is_nan())
                    .collect();
                least[g] = OF_A_GENE
                    .least_held(levels.iter().map(|level| level.exp()))
                    .ln();
                let of_holders: Vec<f64> = levels
                    .into_iter()
                    .filter(|level| *level >= least[g])
                    .collect();
                *factor = upper_median(&of_holders);
            }
            let same = |a: &[f64], b: &[f64]| {
                a.iter()
                    .zip(b)
                    .all(|(x, y)| x == y || (x.is_nan() && y.is_nan()))
            };
            if same(&before.0, &well) && same(&before.1, &gene) {
                break;
            }
        }
        let residuals = cells
            .iter()
            .zip(&well)
            .flat_map(|(row, w)| {
                row.iter()
                    .zip(gene.iter().zip(&least))
                    .filter_map(move |(cell, (g, least))| {
                        cell.filter(|x| x - w >= *least).map(|x| x - w - g)
                    })
            })
            .collect();
        let copies = by_alleles
            .iter()
            .zip(copies)
            .map(|(by_alleles, copies)| if *by_alleles { *copies } else { TWO })
            .collect();
        let mut fit = Fit {
            by_alleles,
            well,
            gene,
            copies,
            residuals,
        };
        fit.leave_out_genes_told_by_strays(alleles, all);
        fit.find_genes_held_once(alleles, all, wells);
        fit
    }

    /// Take the unit from every gene whose usual level is one of strays: a
    /// small part of what the other genes give, while a donor or two hold
    /// the gene in many times that amount. They are too few to say what a
    /// copy gives, and by the strays they would hold dozens of copies.
    fn leave_out_genes_told_by_strays(&mut self, alleles: &Mains, all: &Mains) {
        let told: Vec<f64> = self.gene.iter().copied().filter(|g| !g.is_nan()).collect();
        let weak = upper_median(&told) + STRAY_LEVEL.ln();
        for g in 0..self.gene.len() {
            if self.gene[g].is_nan() || self.gene[g] >= weak {
                continue;
            }
            let of = if self.by_alleles[g] { alleles } else { all };
            let held_in_plenty = (0..self.well.len()).any(|w| {
                self.expected(w, g).is_some_and(|expected| {
                    of.total[w][g] > MAX_COPIES * expected.max(MIN_UNIT_READS)
                })
            });
            if held_in_plenty {
                self.gene[g] = f64::NAN;
            }
        }
    }

    /// Ask of every gene of two copies whether the donors show that its
    /// usual level is one, and set it to the level of one copy if so.
    fn find_genes_held_once(&mut self, alleles: &Mains, all: &Mains, wells: &Wells) {
        let scatter = mad(&self.residuals);
        let by_donor = wells.by_donor();
        for g in 0..self.gene.len() {
            if self.copies[g] != TWO || self.gene[g].is_nan() {
                continue;
            }
            let of = if self.by_alleles[g] { alleles } else { all };
            let donors: Vec<Held> = by_donor
                .iter()
                .filter_map(|of_donor| self.held(of, of_donor, g))
                .collect();
            if let Some(level) = chromosomes::usual_level_is_one_copy(&donors, scatter) {
                self.gene[g] += level;
                self.copies[g] = 1.0;
            }
        }
    }

    /// What a donor shows of a gene in the wells `of_donor` that would
    /// show one copy of it: `None` where none of them would.
    fn held(&self, of: &Mains, of_donor: &[usize], gene: usize) -> Option<Held> {
        let deep: Vec<(usize, f64)> = of_donor
            .iter()
            .filter_map(|&w| Some((w, self.expected(w, gene)?)))
            .filter(|(_, expected)| unit(*expected, TWO).is_some())
            .collect();
        if deep.is_empty() {
            return None;
        }
        let levels: Vec<f64> = deep
            .iter()
            .map(|(w, expected)| of.total[*w][gene] / expected)
            .collect();
        Some(Held {
            level: Some(upper_median(&levels))
                .filter(|level| *level > 0.0)
                .map(f64::ln),
            reads: deep.iter().map(|(w, _)| of.total[*w][gene]).sum(),
            alleles: deep
                .iter()
                .map(|(w, _)| of.sequences[*w][gene])
                .max()
                .unwrap_or(0),
        })
    }

    /// Reads one copy of a gene is expected to give in a well.
    fn per_copy(&self, well: usize, gene: usize) -> Option<f64> {
        unit(self.expected(well, gene)?, self.copies[gene])
    }

    /// Reads the fit expects of a gene in a well, where it tells.
    fn expected(&self, well: usize, gene: usize) -> Option<f64> {
        Some((self.well[well] + self.gene[gene]).exp()).filter(|reads| reads.is_finite())
    }
}

impl Amplification {
    /// Fit the factors. `wells` says which wells hold the same donor: the
    /// depth is fitted per well, and what a gene usually gives is asked
    /// of donors.
    pub fn fit(observations: &[Observation], wells: &Wells) -> Self {
        let n_wells = wells.len();
        let mut genes: Vec<String> = observations.iter().map(|o| o.gene.clone()).collect();
        genes.sort();
        genes.dedup();
        let gene_index: HashMap<String, usize> = genes
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, g)| (g, i))
            .collect();

        let all = Mains::of(observations.iter(), &gene_index, n_wells);
        // Database alleles first: they say how deep every well is.
        let known = Mains::of(
            observations.iter().filter(|o| o.is_database_allele()),
            &gene_index,
            n_wells,
        );
        // Whether a gene has more than two copies is asked of its database
        // alleles.
        let copies = copies_by_alleles(observations, &gene_index, wells);
        let mut fit = Fit::of(&known, &all, &copies, wells);
        // Then the sequences that take the place of database alleles.
        let added: HashSet<(&str, &str)> = complement::in_place_of_alleles(
            observations,
            &|well, gene| {
                let g = gene_index[gene];
                fit.per_copy(well, g).filter(|_| fit.by_alleles[g])
            },
            wells,
        );
        if !added.is_empty() {
            let alleles = Mains::of(
                observations.iter().filter(|o| {
                    o.is_database_allele()
                        || added.contains(&(o.gene.as_str(), o.sequence.as_str()))
                }),
                &gene_index,
                n_wells,
            );
            fit = Fit::of(&alleles, &all, &copies, wells);
        }
        let mut added_to = vec![0; genes.len()];
        for (gene, _) in &added {
            added_to[gene_index[*gene]] += 1;
        }
        Amplification {
            well: fit.well,
            gene: fit.gene,
            genes,
            copies: fit.copies,
            from_database: fit.by_alleles,
            added: added_to,
            gene_index,
            residuals: fit.residuals,
        }
    }

    /// Expected reads of one copy of the observation's gene in its well.
    /// `None` where the plate does not tell the depth of the well or the
    /// efficiency of the gene, or expects fewer than [`MIN_UNIT_READS`].
    pub fn per_copy_reads(&self, o: &Observation) -> Option<f64> {
        let g = *self.gene_index.get(&o.gene)?;
        unit((self.well[o.well] + self.gene[g]).exp(), self.copies[g])
    }

    /// The donors of whom a well says what one copy of a gene gives there,
    /// for every gene by its name: only they can be told to carry one of
    /// its sequences, or not to.
    pub fn donors_told(&self, wells: &Wells) -> HashMap<&str, usize> {
        let by_donor = wells.by_donor();
        self.genes
            .iter()
            .enumerate()
            .map(|(g, name)| {
                let told = |w: &usize| {
                    unit((self.well[*w] + self.gene[g]).exp(), self.copies[g]).is_some()
                };
                let donors = by_donor.iter().filter(|of_donor| of_donor.iter().any(told));
                (name.as_str(), donors.count())
            })
            .collect()
    }

    /// Wells whose depth the plate tells.
    pub fn wells_told(&self) -> usize {
        self.well.iter().filter(|depth| depth.is_finite()).count()
    }

    /// Genes whose efficiency the plate tells.
    pub fn genes_told(&self) -> usize {
        self.gene.iter().filter(|factor| factor.is_finite()).count()
    }

    pub fn set_dosage(&self, observations: &mut [Observation]) {
        for o in observations.iter_mut() {
            o.evidence.per_copy_reads = self.per_copy_reads(o);
            o.evidence.dosage = o
                .evidence
                .per_copy_reads
                .map(|reads| o.count as f64 / reads);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::{observation, Dice};

    #[test]
    fn dosage_is_in_copies_whatever_the_depth_and_the_primer() {
        // Three donors (depth x1, x2, x4), three genes (efficiency x1, x3, x0.5);
        // one copy gives 100 * depth * efficiency reads.
        let (depths, efficiencies) = ([1.0, 2.0, 4.0], [1.0, 3.0, 0.5]);
        let mut observations = Vec::new();
        for (d, depth) in depths.iter().enumerate() {
            for (g, efficiency) in efficiencies.iter().enumerate() {
                let one_copy = (100.0 * depth * efficiency) as u64;
                let gene = format!("G{g}");
                if (d, g) == (0, 0) {
                    // heterozygous, plus an artifact at 5 % of a copy
                    observations.push(observation(d, &gene, "AAAA", one_copy));
                    observations.push(observation(d, &gene, "AAAT", one_copy));
                    observations.push(observation(d, &gene, "AATT", one_copy / 20));
                } else {
                    observations.push(observation(d, &gene, "AAAA", 2 * one_copy));
                }
            }
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(3));
        model.set_dosage(&mut observations);
        let dosage: Vec<f64> = observations
            .iter()
            .map(|o| o.evidence.dosage.unwrap())
            .collect();
        assert!((dosage[0] - 1.0).abs() < 1e-9 && (dosage[1] - 1.0).abs() < 1e-9);
        assert!((dosage[2] - 0.05).abs() < 1e-9);
        assert!(dosage[3..].iter().all(|d| (d - 2.0).abs() < 1e-9));
        assert!(model.residuals.iter().all(|r| r.abs() < 1e-9));
        assert_eq!((model.wells_told(), model.genes_told()), (3, 3));
    }

    /// Forty donors at 1000 reads per copy, `holding` of whom have one copy
    /// of a gene; the others show ten stray reads of it.
    fn with_strays(holding: usize) -> Vec<Observation> {
        let donors = 40;
        let mut observations: Vec<Observation> = (0..donors)
            .map(|d| observation(d, "R", "AAAA", if d < holding { 1000 } else { 10 }))
            .collect();
        for (gene, sequence) in [("H", "CCCC"), ("I", "GGGG"), ("J", "TTTT")] {
            observations.extend((0..donors).map(|d| observation(d, gene, sequence, 2000)));
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(donors));
        model.set_dosage(&mut observations);
        observations
    }

    #[test]
    fn a_gene_that_most_donors_lack_is_not_measured_on_stray_reads() {
        // Before: 200 copies in the donors who hold one, two in the others.
        let observations = with_strays(12);
        assert!((dosage_of(&observations, 0, "AAAA").unwrap() - 1.0).abs() < 0.05);
        assert!(dosage_of(&observations, 30, "AAAA").unwrap() < 0.02);
        // Three donors are enough to say what the gene gives.
        let observations = with_strays(3);
        assert!(dosage_of(&observations, 0, "AAAA").unwrap() < 2.1);
        assert!(dosage_of(&observations, 30, "AAAA").unwrap() < 0.05);
        // Two are not: no number of copies, in them or in the others.
        for observations in [with_strays(2), with_strays(1)] {
            assert_eq!(dosage_of(&observations, 0, "AAAA"), None);
            assert_eq!(dosage_of(&observations, 30, "AAAA"), None);
            let other = dosage_of(&observations, 30, "CCCC").unwrap();
            assert!((other - 2.0).abs() < 1e-9);
        }
    }

    /// Ten donors at 100 reads per copy: the gene of `cell`, and two
    /// ordinary genes that say how deep the wells are.
    fn dosages(cell: impl Fn(usize) -> Vec<Observation>) -> Vec<Observation> {
        let mut observations: Vec<Observation> = (0..10).flat_map(cell).collect();
        observations.extend((0..10).map(|d| observation(d, "H", "CCCC", 200)));
        observations.extend((0..10).map(|d| observation(d, "I", "GGGG", 200)));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(10));
        model.set_dosage(&mut observations);
        observations
    }

    fn unknown(donor: usize, gene: &str, sequence: &str, count: u64) -> Observation {
        let mut o = observation(donor, gene, sequence, count);
        o.db_distance = 5;
        o
    }

    fn dosage_of(observations: &[Observation], well: usize, sequence: &str) -> Option<f64> {
        observations
            .iter()
            .find(|o| o.well == well && o.sequence == sequence)
            .and_then(|o| o.evidence.dosage)
    }

    #[test]
    fn a_foreign_sequence_does_not_set_the_unit() {
        // Every donor: the database allele twice, and ten times as many
        // reads of a sequence of another locus assigned to the gene.
        let observations = dosages(|d| {
            vec![
                observation(d, "G", "AAAA", 200),
                unknown(d, "G", "TTTT", 2000),
            ]
        });
        assert!((observations[0].evidence.dosage.unwrap() - 2.0).abs() < 1e-9);
        assert!((observations[1].evidence.dosage.unwrap() - 20.0).abs() < 1e-9);
    }

    #[test]
    fn one_copy_of_a_duplicated_gene_is_a_quarter_of_it() {
        // Four copies per donor: one allele three times and another once in
        // most donors (six of ten), two and two in the others. Donor 0
        // also holds an unknown allele on one more copy.
        let observations = dosages(|d| {
            let mut cell = if d % 3 == 0 {
                vec![
                    observation(d, "G", "AAAA", 200),
                    observation(d, "G", "AAAT", 200),
                ]
            } else {
                vec![
                    observation(d, "G", "AAAA", 300),
                    observation(d, "G", "AAAT", 100),
                ]
            };
            if d == 0 {
                cell.push(unknown(d, "G", "AATT", 100));
            }
            cell
        });
        assert!((dosage_of(&observations, 0, "AATT").unwrap() - 1.0).abs() < 1e-9);
        assert!((dosage_of(&observations, 1, "AAAA").unwrap() - 3.0).abs() < 1e-9);
        assert!((dosage_of(&observations, 1, "AAAT").unwrap() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn what_a_donor_shows_of_the_copies_of_a_gene() {
        // One allele, or two with the same reads: nothing but two copies.
        assert_eq!(copies_shown(&[200]), None);
        assert_eq!(copies_shown(&[100, 100]), None);
        // One of three, one of four: the smallest is one copy.
        assert_eq!(copies_shown(&[200, 100]), Some(3.0));
        assert_eq!(copies_shown(&[300, 100]), Some(4.0));
        assert_eq!(copies_shown(&[100, 200, 100]), Some(4.0));
        // 45 % of the reads is nearer to one copy of two than of three.
        assert_eq!(copies_shown(&[110, 90]), None);
        // Seven reads beside thirteen: a third of the reads, but with
        // twenty reads one copy of two gives seven or fewer in one donor
        // of eight (the chance of at most 7 heads in 20 tosses is 0.13).
        assert_eq!(copies_shown(&[13, 7]), None);
        // The same shares with ten times the reads are no chance.
        assert_eq!(copies_shown(&[130, 70]), Some(200.0 / 70.0));
        // Reads with errors (under a fifth of the best) are no allele.
        assert_eq!(copies_shown(&[200, 30]), None);
        assert_eq!(copies_shown(&[]), None);
    }

    /// A plate of `donors` donors at 60 reads per copy with three
    /// ordinary genes and gene G, of which donor `d` holds `g_of(d)`:
    /// alleles and reads, in every one of its wells. The first donor sits
    /// in `wells_of_first` wells.
    fn copies_of_g(
        donors: usize,
        wells_of_first: usize,
        g_of: impl Fn(usize) -> Vec<(&'static str, u64)>,
    ) -> (f64, Vec<Observation>) {
        let n_wells = donors + wells_of_first - 1;
        let donor_of = |well: usize| well.saturating_sub(wells_of_first - 1);
        let keys: Vec<(String, String)> = (0..n_wells)
            .map(|well| (well.to_string(), format!("D{}", donor_of(well))))
            .collect();
        let wells = Wells::of(&keys);
        let mut observations = Vec::new();
        for well in 0..n_wells {
            for gene in ["H", "I", "J"] {
                observations.push(observation(well, gene, "CCCC", 120));
            }
            for (sequence, reads) in g_of(donor_of(well)) {
                observations.push(observation(well, "G", sequence, reads));
            }
        }
        let model = Amplification::fit(&observations, &wells);
        model.set_dosage(&mut observations);
        let g = model.genes.iter().position(|gene| gene == "G").unwrap();
        (model.copies[g], observations)
    }

    #[test]
    fn one_donor_in_many_wells_does_not_decide_the_copies_of_a_gene() {
        // Nineteen donors hold one allele on both chromosomes. A control
        // holds a second allele that gives 0.3 of the reads of the first.
        // It is one donor of twenty, in one well or in five.
        for wells_of_control in [1, 4, 5, 12] {
            let (copies, observations) = copies_of_g(20, wells_of_control, |donor| match donor {
                0 => vec![("AAAA", 60), ("AAAT", 18)],
                _ => vec![("AAAA", 120)],
            });
            assert_eq!(copies, 2.0, "control in {wells_of_control} wells");
            let last = observations.iter().map(|o| o.well).max().unwrap();
            let two = dosage_of(&observations, last, "AAAA").unwrap();
            assert!((two - 2.0).abs() < 1e-9, "{two}");
            assert!((dosage_of(&observations, 0, "AAAA").unwrap() - 1.0).abs() < 1e-9);
            assert!((dosage_of(&observations, 0, "AAAT").unwrap() - 0.3).abs() < 1e-9);
        }
    }

    #[test]
    fn a_gene_has_more_than_two_copies_only_if_most_of_its_donors_show_it() {
        // Sixteen donors hold allele 1 twice; eight hold it beside an
        // allele that is read less well, whatever its reads: a third of
        // the donors, not most of them.
        for second in [100, 67, 66, 50, 40] {
            let (copies, observations) = copies_of_g(24, 1, |donor| match donor {
                0..8 => vec![("AAAA", 60), ("AAAT", second * 60 / 100)],
                _ => vec![("AAAA", 120)],
            });
            assert_eq!(copies, 2.0, "second allele at {second} %");
            assert!((dosage_of(&observations, 23, "AAAA").unwrap() - 2.0).abs() < 1e-9);
            assert!((dosage_of(&observations, 0, "AAAA").unwrap() - 1.0).abs() < 1e-9);
        }
        // Thirteen of twenty-four are most of them: one copy of four.
        let (copies, observations) = copies_of_g(24, 1, |donor| match donor {
            0..13 => vec![("AAAA", 180), ("AAAT", 60)],
            _ => vec![("AAAA", 240)],
        });
        assert_eq!(copies, 4.0);
        assert!((dosage_of(&observations, 0, "AAAT").unwrap() - 1.0).abs() < 1e-9);
        assert!((dosage_of(&observations, 23, "AAAA").unwrap() - 4.0).abs() < 1e-9);
        // Twelve of twenty-four are half, not more than half.
        let (copies, _) = copies_of_g(24, 1, |donor| match donor {
            0..12 => vec![("AAAA", 180), ("AAAT", 60)],
            _ => vec![("AAAA", 240)],
        });
        assert_eq!(copies, 2.0);
        // Four donors of six are most of them, but four donors are no
        // more than a family.
        let (copies, _) = copies_of_g(6, 1, |donor| match donor {
            0..4 => vec![("AAAA", 180), ("AAAT", 60)],
            _ => vec![("AAAA", 240)],
        });
        assert_eq!(copies, 2.0);
    }

    #[test]
    fn two_alleles_at_few_reads_do_not_make_a_third_copy() {
        // Twenty-four donors, all with one copy each of two alleles of G
        // at ten reads per copy: by chance the smaller of the two has
        // 40 % of the reads or less in about half of the donors. That is
        // the luck of twenty reads, and the gene keeps its two copies.
        let mut dice = Dice::new(11);
        for _ in 0..20 {
            let reads: Vec<(u64, u64)> = (0..24)
                .map(|_| (dice.poisson(10.0), dice.poisson(10.0)))
                .collect();
            let (copies, _) = copies_of_g(24, 1, |donor| {
                vec![
                    ("AAAA", reads[donor].0.max(1)),
                    ("AAAT", reads[donor].1.max(1)),
                ]
            });
            assert_eq!(copies, 2.0, "{reads:?}");
        }
    }

    #[test]
    fn a_gene_seen_in_too_few_donors_has_no_unit() {
        // Gene R is in two donors only: what it gives where a donor holds
        // two copies of it cannot be told, and nothing is assumed.
        let mut observations = dosages(|d| vec![observation(d, "G", "AAAA", 200)]);
        observations.push(unknown(4, "R", "TTTT", 180));
        observations.push(unknown(5, "R", "TTTT", 90));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(10));
        model.set_dosage(&mut observations);
        assert_eq!(dosage_of(&observations, 4, "TTTT"), None);
        assert_eq!(dosage_of(&observations, 5, "TTTT"), None);
        assert_eq!((model.wells_told(), model.genes_told()), (10, 3));
        // The other genes of the two wells are measured as everywhere.
        assert!((dosage_of(&observations, 4, "AAAA").unwrap() - 2.0).abs() < 1e-9);
        // A third donor makes a majority possible: one copy in donor 5.
        observations.push(unknown(6, "R", "TTTT", 180));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(10));
        model.set_dosage(&mut observations);
        assert!((dosage_of(&observations, 4, "TTTT").unwrap() - 2.0).abs() < 1e-9);
        assert!((dosage_of(&observations, 5, "TTTT").unwrap() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_few_stray_reads_are_no_measure() {
        // Well 10 is all but empty: two reads of the allele every other
        // well holds, one read of a variant, and two dozen reads of a
        // sequence that no other well shows. One gene, or two, do not say
        // how deep a well is.
        let mut observations: Vec<Observation> = (0..10)
            .flat_map(|d| {
                [
                    observation(d, "G", "AAAA", 200),
                    observation(d, "H", "CCCC", 200),
                    observation(d, "I", "GGGG", 200),
                ]
            })
            .collect();
        observations.push(observation(10, "G", "AAAA", 2));
        observations.push(unknown(10, "G", "AAAT", 1));
        observations.push(observation(10, "H", "CCCC", 24));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(11));
        model.set_dosage(&mut observations);
        for sequence in ["AAAA", "AAAT", "CCCC"] {
            let stray = observations
                .iter()
                .find(|o| o.well == 10 && o.sequence == sequence)
                .unwrap();
            assert_eq!(stray.evidence.per_copy_reads, None, "{sequence}");
            assert_eq!(stray.evidence.dosage, None, "{sequence}");
        }
        assert_eq!(model.wells_told(), 10);
        // The wells that can be measured are measured as before.
        assert!((observations[0].evidence.dosage.unwrap() - 2.0).abs() < 1e-9);
        // Three genes say how deep it is, and that it is too shallow: a
        // copy gives one read there.
        observations.push(observation(10, "I", "GGGG", 2));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(11));
        model.set_dosage(&mut observations);
        assert_eq!(model.wells_told(), 11);
        assert_eq!(dosage_of(&observations, 10, "CCCC"), None);
    }

    /// `genes` genes at 80 reads for two copies in twelve donors; the
    /// first donor holds one copy of the genes `single`. The copies of
    /// the first donor, gene by gene.
    fn copies_of_first_donor(genes: usize, single: &[usize]) -> Vec<Option<f64>> {
        let mut observations = Vec::new();
        for donor in 0..12 {
            for gene in 0..genes {
                let reads = if donor == 0 && single.contains(&gene) {
                    40
                } else {
                    80
                };
                observations.push(observation(donor, &format!("G{gene}"), "AAAA", reads));
            }
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(12));
        model.set_dosage(&mut observations);
        observations[..genes]
            .iter()
            .map(|o| o.evidence.dosage)
            .collect()
    }

    #[test]
    fn the_depth_of_a_well_takes_three_genes() {
        // One gene: whatever a donor holds of it would be two copies. Two
        // genes: one copy of the one and two of the other would be 1.41
        // and 2.83. Nothing is said.
        assert_eq!(copies_of_first_donor(1, &[0]), [None]);
        assert_eq!(copies_of_first_donor(2, &[0]), [None, None]);
        // Three genes outvote the one that is missing on a chromosome.
        let three = copies_of_first_donor(3, &[0]);
        for (copies, expected) in three.iter().zip([1.0, 2.0, 2.0]) {
            assert!((copies.unwrap() - expected).abs() < 1e-9, "{three:?}");
        }
        // Two genes of four at half the reads of the other two: the
        // higher level is two copies.
        let four = copies_of_first_donor(4, &[0, 1]);
        for (copies, expected) in four.iter().zip([1.0, 1.0, 2.0, 2.0]) {
            assert!((copies.unwrap() - expected).abs() < 1e-9, "{four:?}");
        }
    }

    /// Copies of the rows of a plate of 24 wells and `genes` genes on
    /// which every donor holds every gene on both chromosomes. Reads are
    /// drawn by chance around `shallow` reads per copy in the cells for
    /// which `is_shallow(well, gene)`, and around 40 in the others. Only
    /// the rows of the shallow cells are returned: `None` where no number
    /// of copies is written.
    fn simulated_copies(
        shallow: f64,
        genes: usize,
        is_shallow: impl Fn(usize, usize) -> bool,
        seed: u64,
    ) -> Vec<Option<f64>> {
        let mut dice = Dice::new(seed);
        let mut observations = Vec::new();
        let mut asked = Vec::new();
        for well in 0..24 {
            for gene in 0..genes {
                let per_copy = if is_shallow(well, gene) {
                    shallow
                } else {
                    40.0
                };
                let reads = dice.poisson(2.0 * per_copy);
                if reads > 0 {
                    asked.push(is_shallow(well, gene));
                    observations.push(observation(well, &format!("G{gene}"), "AAAA", reads));
                }
            }
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(24));
        model.set_dosage(&mut observations);
        observations
            .iter()
            .zip(asked)
            .filter(|(_, asked)| *asked)
            .map(|(o, _)| o.evidence.dosage)
            .collect()
    }

    /// Middle value and mean of the copies written, and the share of the
    /// rows without a number.
    fn summary(copies: &[Option<f64>]) -> (f64, f64, f64) {
        let written: Vec<f64> = copies.iter().flatten().copied().collect();
        let empty = (copies.len() - written.len()) as f64 / copies.len() as f64;
        let mean = written.iter().sum::<f64>() / written.len() as f64;
        (crate::stats::median(&written), mean, empty)
    }

    /// Two copies read as two copies whatever the depth: in shallow
    /// wells, for weakly amplified genes, with thirty genes and with
    /// four. (Where only the cells with twenty reads or more entered the
    /// fit, two copies at 7.5 reads per copy read as 1.3.) The reads of a
    /// row are a matter of chance, so single rows scatter: at 7.5 reads
    /// per copy two copies are 15 reads, give or take 4.
    #[test]
    fn two_copies_are_two_copies_at_any_depth() {
        for genes in [30, 4] {
            for per_copy in [7.5, 9.0, 12.0, 20.0, 40.0, 100.0] {
                let mut wells = Vec::new();
                let mut weak = Vec::new();
                for seed in 0..10 {
                    wells.extend(simulated_copies(per_copy, genes, |well, _| well < 6, seed));
                    weak.extend(simulated_copies(
                        per_copy,
                        genes,
                        |_, gene| gene < 1,
                        100 + seed,
                    ));
                }
                for (what, copies) in [("shallow wells", wells), ("weak genes", weak)] {
                    let (middle, mean, empty) = summary(&copies);
                    let at = format!("{genes} genes, {what} at {per_copy} reads per copy");
                    assert!((1.9..=2.1).contains(&middle), "{at}: middle {middle}");
                    // With four genes the depth of a well is the third of
                    // four levels, a little above the middle of them.
                    let low = if genes == 4 { 1.8 } else { 1.9 };
                    assert!((low..=2.1).contains(&mean), "{at}: mean {mean}");
                    assert!(empty < 0.02, "{at}: {empty} of the rows without copies");
                }
            }
        }
    }

    /// At five reads per copy a well is at the limit of what can be said:
    /// about half of the rows have no number, and the numbers written are
    /// about two all the same.
    #[test]
    fn at_the_limit_a_row_has_two_copies_or_no_number() {
        let mut copies = Vec::new();
        for seed in 0..10 {
            copies.extend(simulated_copies(5.0, 30, |well, _| well < 6, seed));
        }
        let (middle, mean, empty) = summary(&copies);
        assert!((1.85..=2.15).contains(&middle), "middle {middle}");
        assert!((1.85..=2.15).contains(&mean), "mean {mean}");
        assert!((0.2..=0.8).contains(&empty), "{empty}");
        // Below the limit nothing is written.
        let below = simulated_copies(3.0, 30, |well, _| well < 6, 1);
        assert!(below.iter().all(|copies| copies.is_none()));
    }

    /// A gene of 24 donors whose common allele is not in the database:
    /// 14 hold it twice, 8 beside the database allele, 2 not at all.
    fn common_allele_outside_the_database() -> Vec<Observation> {
        let mut observations = Vec::new();
        for d in 0..24 {
            observations.push(observation(d, "H", "CCCC", 300));
            observations.push(observation(d, "I", "GGGG", 300));
            match d {
                0..14 => observations.push(unknown(d, "G", "AAAT", 300)),
                14..22 => {
                    observations.push(unknown(d, "G", "AAAT", 150));
                    observations.push(observation(d, "G", "AAAA", 150));
                }
                _ => observations.push(observation(d, "G", "AAAA", 300)),
            }
        }
        observations
    }

    #[test]
    fn an_allele_outside_the_database_counts_towards_its_gene() {
        let mut observations = common_allele_outside_the_database();
        let model = Amplification::fit(&observations, &Wells::one_per_donor(24));
        model.set_dosage(&mut observations);
        let g = model.genes.iter().position(|gene| gene == "G").unwrap();
        assert_eq!((model.added[g], model.copies[g]), (1, 2.0));
        let dosage_of = |well, sequence| dosage_of(&observations, well, sequence).unwrap();
        // Two copies where it is alone, one and one beside the database
        // allele, two of the database allele where that one is alone.
        assert!((dosage_of(0, "AAAT") - 2.0).abs() < 1e-9);
        assert!((dosage_of(14, "AAAT") - 1.0).abs() < 1e-9);
        assert!((dosage_of(14, "AAAA") - 1.0).abs() < 1e-9);
        assert!((dosage_of(23, "AAAA") - 2.0).abs() < 1e-9);
        // The other genes are as they were.
        assert!((dosage_of(0, "CCCC") - 2.0).abs() < 1e-9);
    }

    /// An allele outside the database that amplifies poorly: 0.4 of the
    /// reads of the database allele beside it, in 8 donors of 24. It is an
    /// allele of the gene, and its reads count towards the gene; but it
    /// does not make the gene one of four copies: how many copies a gene
    /// has is asked of the database alleles.
    #[test]
    fn an_allele_outside_the_database_that_amplifies_poorly_does_not_double_its_gene() {
        let mut observations = Vec::new();
        for d in 0..24 {
            observations.push(observation(d, "H", "CCCC", 300));
            observations.push(observation(d, "I", "GGGG", 300));
            if d < 8 {
                observations.push(observation(d, "G", "AAAA", 150));
                observations.push(unknown(d, "G", "AAAT", 60));
            } else {
                observations.push(observation(d, "G", "AAAA", 300));
            }
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(24));
        model.set_dosage(&mut observations);
        let g = model.genes.iter().position(|gene| gene == "G").unwrap();
        assert_eq!((model.added[g], model.copies[g]), (1, 2.0));
        let dosage_of = |well, sequence| dosage_of(&observations, well, sequence).unwrap();
        assert!((dosage_of(0, "AAAA") - 1.0).abs() < 1e-9);
        assert!((dosage_of(0, "AAAT") - 0.4).abs() < 1e-9);
        assert!((dosage_of(23, "AAAA") - 2.0).abs() < 1e-9);
    }

    /// The same allele in 12 donors of 24, and in 13. The unit is that of
    /// the donors without it while they are half of the donors or more;
    /// where most donors carry it, the unit is theirs, and every number
    /// of the gene is too high by 2 / (1 + 0.4).
    #[test]
    fn an_allele_that_amplifies_poorly_sets_the_unit_only_where_most_donors_carry_it() {
        let dosages = |carriers: usize| {
            let mut observations = Vec::new();
            for d in 0..24 {
                observations.push(observation(d, "H", "CCCC", 300));
                observations.push(observation(d, "I", "GGGG", 300));
                if d < carriers {
                    observations.push(observation(d, "G", "AAAA", 150));
                    observations.push(unknown(d, "G", "AAAT", 60));
                } else {
                    observations.push(observation(d, "G", "AAAA", 300));
                }
            }
            let model = Amplification::fit(&observations, &Wells::one_per_donor(24));
            model.set_dosage(&mut observations);
            [(0, "AAAA"), (0, "AAAT"), (23, "AAAA")]
                .map(|(well, sequence)| dosage_of(&observations, well, sequence).unwrap())
        };
        for (got, expected) in dosages(12).iter().zip([1.0, 0.4, 2.0]) {
            assert!((got - expected).abs() < 1e-9, "{got} {expected}");
        }
        let high = 2.0 / 1.4;
        for (got, expected) in dosages(13).iter().zip([high, 0.4 * high, 2.0 * high]) {
            assert!((got - expected).abs() < 1e-9, "{got} {expected}");
        }
    }

    /// Carriers that all hold the new allele beside the database allele:
    /// 16 donors of 24, the others with the database allele alone. Donors
    /// with the same reads are equal in rank, whatever the last digits
    /// of the arithmetic say, and the new allele is seen to take the
    /// place of the known one.
    #[test]
    fn donors_with_the_same_reads_are_equal_in_rank() {
        let mut observations = Vec::new();
        for d in 0..24 {
            // Wells of three depths, so that the quotients are not round.
            let depth = [70, 100, 130][d % 3];
            observations.push(observation(d, "H", "CCCC", 2 * depth));
            observations.push(observation(d, "I", "GGGG", 3 * depth));
            if d < 16 {
                observations.push(observation(d, "G", "AAAA", depth));
                observations.push(unknown(d, "G", "AAAT", depth));
            } else {
                observations.push(observation(d, "G", "AAAA", 2 * depth));
            }
        }
        let model = Amplification::fit(&observations, &Wells::one_per_donor(24));
        model.set_dosage(&mut observations);
        let g = model.genes.iter().position(|gene| gene == "G").unwrap();
        assert_eq!((model.added[g], model.copies[g]), (1, 2.0));
        for o in observations.iter().filter(|o| o.gene == "G") {
            let copies = if o.well < 16 { 1.0 } else { 2.0 };
            assert!((o.evidence.dosage.unwrap() - copies).abs() < 1e-9, "{o:?}");
        }
    }

    #[test]
    fn on_a_small_plate_the_database_alleles_alone_set_the_unit() {
        // The same gene in eight donors: too few to say that the sequence
        // takes the place of the database allele.
        let mut observations: Vec<Observation> = common_allele_outside_the_database()
            .into_iter()
            .filter(|o| o.well >= 16)
            .map(|mut o| {
                o.well -= 16;
                o
            })
            .collect();
        let model = Amplification::fit(&observations, &Wells::one_per_donor(8));
        model.set_dosage(&mut observations);
        assert!(model.added.iter().all(|added| *added == 0));
    }
}
