//! How many reads one copy of a gene gives in a well.
//!
//! `ln(reads of gene g in well w) = well[w] + gene[g]`, fitted by median
//! polish, which a deleted or duplicated gene in a few wells does not
//! disturb. `exp(well + gene) / copies[g]` is then the expectation for
//! ONE copy.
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
//! however abundant.
//!
//! `copies[g]` is two unless the wells show otherwise: where a well holds
//! two or more database alleles of a gene, the smallest of them is one
//! copy, and its share of the total says how many copies there are. A
//! gene that is duplicated in most donors has four, and one copy of it is
//! a quarter of its reads, not half. This rule takes an allele that
//! amplifies poorly for one copy among several, and cannot do otherwise.
//! It is therefore asked of the database alleles only: the sequences
//! outside the database add to the reads of a gene, but none of them
//! makes the gene one of four copies. (They did, in the first version
//! that counted them: a new allele with 0.4 of the reads of the allele
//! beside it doubled the copies of every sequence of its gene.)
//!
//! A gene without alleles in enough wells is fitted on all its main
//! sequences. Where even that fails, the unit is half of what the well
//! itself shows for the gene, if it shows at least [`MIN_GENE_READS`]
//! reads of it: a few stray reads are no measure, and the gene then has
//! no unit in the well.

use std::collections::{HashMap, HashSet};

use super::complement;
use super::{Observation, Wells};
use crate::stats::median;
use crate::stats::robust::median_polish;
use crate::stats::tails::{log10_normal_cdf, log10_poisson_cdf};

/// Share of the best sequence a sequence needs to count towards its gene.
pub const MAIN_RATIO: f64 = 0.2;
/// Reads a gene needs in a well for the cell to enter the fit, and for
/// the well to give the gene a unit of its own.
pub const MIN_GENE_READS: f64 = 20.0;
/// Wells a gene needs for its efficiency to be estimated.
pub const MIN_WELLS_PER_GENE: usize = 3;
/// Wells with two or more alleles a gene needs for its number of copies
/// to be estimated.
const MIN_RESOLVED_WELLS: usize = 5;
const MAX_COPIES: f64 = 8.0;

/// The fitted well and gene factors (natural log scale).
#[derive(Debug, Clone)]
pub struct Amplification {
    pub well: Vec<f64>,
    pub gene: Vec<f64>,
    pub genes: Vec<String>,
    /// Copies of every gene a donor usually holds.
    pub copies: Vec<f64>,
    /// Whether the gene was fitted on its alleles: the database alleles
    /// and the sequences that take their place.
    pub from_database: Vec<bool>,
    /// Sequences outside the database counted with the alleles of every
    /// gene.
    pub added: Vec<usize>,
    gene_index: HashMap<String, usize>,
    /// Reads per copy from the well's own reads, per well and gene, for
    /// the genes without a fitted factor.
    own_unit: Vec<Vec<f64>>,
    /// Residuals of the fitted cells.
    pub residuals: Vec<f64>,
}

/// Reads of the main sequences of every gene in every well.
struct Mains {
    /// `[well][gene]`: the sequences counted, most abundant first.
    counts: Vec<Vec<Vec<f64>>>,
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
        let mut counts = vec![vec![Vec::new(); gene_index.len()]; n_wells];
        for o in observations {
            let g = gene_index[&o.gene];
            if o.count as f64 >= MAIN_RATIO * best[o.well][g] as f64 {
                counts[o.well][g].push(o.count as f64);
            }
        }
        Mains { counts }
    }

    fn total(&self, well: usize, gene: usize) -> f64 {
        self.counts[well][gene].iter().sum()
    }

    /// Wells in which the gene has enough reads to enter the fit.
    fn wells_with(&self, gene: usize) -> usize {
        (0..self.counts.len())
            .filter(|w| self.total(*w, gene) >= MIN_GENE_READS)
            .count()
    }

    /// Copies of a gene, from the wells holding two or more of its
    /// sequences: the smallest is one copy.
    fn copies(&self, gene: usize) -> f64 {
        let resolved: Vec<f64> = self
            .counts
            .iter()
            .map(|row| &row[gene])
            .filter(|cell| cell.len() >= 2 && cell.iter().sum::<f64>() >= MIN_GENE_READS)
            .map(|cell| cell.iter().sum::<f64>() / cell.iter().copied().fold(f64::MAX, f64::min))
            .collect();
        if resolved.len() < MIN_RESOLVED_WELLS {
            return 2.0;
        }
        median(&resolved).round().clamp(2.0, MAX_COPIES)
    }
}

/// The factors fitted on the totals of the alleles of every gene, or, for
/// a gene without alleles in enough wells, of all its main sequences.
struct Polished {
    /// Whether the gene has alleles in enough wells.
    by_alleles: Vec<bool>,
    well: Vec<f64>,
    gene: Vec<f64>,
    residuals: Vec<f64>,
}

impl Polished {
    fn fit(alleles: &Mains, all: &Mains, n_genes: usize) -> Self {
        let n_wells = all.counts.len();
        let by_alleles: Vec<bool> = (0..n_genes)
            .map(|g| alleles.wells_with(g) >= MIN_WELLS_PER_GENE)
            .collect();
        let mut cells: Vec<Vec<Option<f64>>> = (0..n_wells)
            .map(|w| {
                (0..n_genes)
                    .map(|g| {
                        let total = if by_alleles[g] {
                            alleles.total(w, g)
                        } else {
                            all.total(w, g)
                        };
                        Some(total).filter(|t| *t >= MIN_GENE_READS).map(f64::ln)
                    })
                    .collect()
            })
            .collect();
        // A gene in too few wells has no factor, and its cells say
        // nothing about the depth of their wells either.
        for g in 0..n_genes {
            if cells.iter().filter(|row| row[g].is_some()).count() < MIN_WELLS_PER_GENE {
                cells.iter_mut().for_each(|row| row[g] = None);
            }
        }
        let fit = median_polish(&cells, n_genes, 30);
        let residuals = cells
            .iter()
            .zip(&fit.row)
            .flat_map(|(row, w)| {
                row.iter()
                    .zip(&fit.column)
                    .filter_map(move |(cell, g)| cell.map(|x| x - w - g))
            })
            .filter(|r| !r.is_nan())
            .collect();
        Polished {
            by_alleles,
            well: fit.row,
            gene: fit.column,
            residuals,
        }
    }
}

impl Amplification {
    /// Fit the factors. `wells` says which wells hold the same donor: the
    /// fit is per well, but whether a sequence takes the place of a
    /// gene's alleles is asked of donors.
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
        // How many copies a gene has is asked of its database alleles.
        let copies_by_database: Vec<f64> = (0..genes.len()).map(|g| known.copies(g)).collect();
        let mut polished = Polished::fit(&known, &all, genes.len());
        // Then the sequences that take the place of database alleles.
        let added: HashSet<(&str, &str)> = complement::in_place_of_alleles(
            observations,
            &|well, gene| {
                let g = gene_index[gene];
                Some((polished.well[well] + polished.gene[g]).exp())
                    .filter(|reads| polished.by_alleles[g] && reads.is_finite())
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
            polished = Polished::fit(&alleles, &all, genes.len());
        }
        let copies = (0..genes.len())
            .map(|g| {
                if polished.by_alleles[g] {
                    copies_by_database[g]
                } else {
                    2.0
                }
            })
            .collect();
        let own_unit = (0..n_wells)
            .map(|w| {
                (0..genes.len())
                    .map(|g| {
                        Some(all.total(w, g))
                            .filter(|total| *total >= MIN_GENE_READS)
                            .map_or(f64::NAN, |total| total / 2.0)
                    })
                    .collect()
            })
            .collect();
        let mut added_to = vec![0; genes.len()];
        for (gene, _) in &added {
            added_to[gene_index[*gene]] += 1;
        }
        Amplification {
            well: polished.well,
            gene: polished.gene,
            genes,
            copies,
            from_database: polished.by_alleles,
            added: added_to,
            gene_index,
            own_unit,
            residuals: polished.residuals,
        }
    }

    /// Expected reads of one copy of the observation's gene in its well.
    /// `None` where neither the plate nor the well itself says.
    pub fn per_copy_reads(&self, o: &Observation) -> Option<f64> {
        let g = *self.gene_index.get(&o.gene)?;
        let fitted = (self.well[o.well] + self.gene[g]).exp() / self.copies[g];
        let reads = if fitted.is_finite() {
            fitted
        } else {
            self.own_unit[o.well][g]
        };
        (reads.is_finite() && reads > 0.0).then_some(reads)
    }

    /// Whether the unit of the observation's gene comes from the plate.
    pub fn is_fitted(&self, o: &Observation) -> bool {
        self.gene_index
            .get(&o.gene)
            .is_some_and(|g| (self.well[o.well] + self.gene[*g]).is_finite())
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

    /// Fill in `log10_p_copy` given the allele-level noise.
    pub fn set_copy_tail(&self, observations: &mut [Observation], sigma: f64) {
        for o in observations.iter_mut() {
            o.evidence.log10_p_copy = self
                .per_copy_reads(o)
                .map(|reads| log10_copy_tail(o.count, reads, sigma));
        }
    }
}

/// Spread of the log dosage of database alleles around one or two copies.
pub fn allele_noise(observations: &[Observation]) -> f64 {
    let residuals: Vec<f64> = observations
        .iter()
        .filter(|o| o.is_database_allele() && o.count >= 10)
        .filter_map(|o| o.evidence.dosage)
        .filter(|d| (0.3..=3.0).contains(d))
        .map(|d| d.ln().abs().min((d / 2.0).ln().abs()))
        .collect();
    if residuals.is_empty() {
        return 0.3;
    }
    // The median of |x| for a normal x is 0.6745 standard deviations.
    (median(&residuals) / 0.6745).max(0.1)
}

/// log10 P(at most `k` reads | one copy): Poisson sampling around a
/// per-copy expectation that itself varies log-normally between alleles.
pub fn log10_copy_tail(k: u64, per_copy: f64, sigma: f64) -> f64 {
    if k > 300 {
        // Sampling noise is negligible next to sigma.
        let z = ((k as f64 + 0.5) / per_copy).ln() / (sigma * sigma + 1.0 / per_copy).sqrt();
        return log10_normal_cdf(z);
    }
    let step = 0.25;
    let total: f64 = (-24..=24)
        .map(|i| {
            let z = i as f64 * step;
            let weight = (-z * z / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt() * step;
            weight * 10f64.powf(log10_poisson_cdf(k, per_copy * (sigma * z).exp()))
        })
        .sum();
    if total > 0.0 {
        total.log10().min(0.0)
    } else {
        -300.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;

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
    }

    /// Ten donors, one gene, 100 reads per copy.
    fn dosages(cell: impl Fn(usize) -> Vec<Observation>) -> Vec<Observation> {
        let mut observations: Vec<Observation> = (0..10).flat_map(cell).collect();
        // A second, ordinary gene keeps the donor factors apart from the gene's.
        observations.extend((0..10).map(|d| observation(d, "H", "CCCC", 200)));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(10));
        model.set_dosage(&mut observations);
        observations
    }

    fn unknown(donor: usize, gene: &str, sequence: &str, count: u64) -> Observation {
        let mut o = observation(donor, gene, sequence, count);
        o.db_distance = 5;
        o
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
        // most donors, two and two in the others. Donor 0 also holds an
        // unknown allele on one more copy.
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
        let novel = observations.iter().find(|o| o.sequence == "AATT").unwrap();
        assert!((novel.evidence.dosage.unwrap() - 1.0).abs() < 1e-9);
        let dosage_of = |donor: usize, sequence: &str| {
            observations
                .iter()
                .find(|o| o.well == donor && o.sequence == sequence)
                .and_then(|o| o.evidence.dosage)
                .unwrap()
        };
        assert!((dosage_of(1, "AAAA") - 3.0).abs() < 1e-9);
        assert!((dosage_of(1, "AAAT") - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_gene_seen_in_one_donor_takes_its_unit_from_that_donor() {
        let mut observations = dosages(|d| vec![observation(d, "G", "AAAA", 200)]);
        observations.push(unknown(4, "R", "GGGG", 180));
        observations.push(unknown(4, "R", "GGGT", 9));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(10));
        model.set_dosage(&mut observations);
        let rare = &observations[observations.len() - 2];
        assert!(!model.is_fitted(rare));
        assert_eq!(rare.evidence.dosage, Some(2.0));
        assert!(model.is_fitted(&observations[0]));
    }

    #[test]
    fn a_few_stray_reads_are_no_measure() {
        // Well 10 is all but empty: two reads of the allele every other
        // well holds, one read of a variant. Half of three reads is no
        // unit: the well says nothing about copies.
        let mut observations: Vec<Observation> = (0..10)
            .flat_map(|d| {
                [
                    observation(d, "G", "AAAA", 200),
                    observation(d, "H", "CCCC", 200),
                ]
            })
            .collect();
        observations.push(observation(10, "G", "AAAA", 2));
        observations.push(unknown(10, "G", "AAAT", 1));
        // A gene only this well shows, with enough reads for a unit.
        observations.push(unknown(10, "R", "GGGG", 24));
        let model = Amplification::fit(&observations, &Wells::one_per_donor(11));
        model.set_dosage(&mut observations);
        let stray = |sequence: &str| {
            observations
                .iter()
                .find(|o| o.well == 10 && o.sequence == sequence)
                .unwrap()
        };
        assert_eq!(stray("AAAA").evidence.per_copy_reads, None);
        assert_eq!(stray("AAAA").evidence.dosage, None);
        assert_eq!(stray("AAAT").evidence.dosage, None);
        assert_eq!(stray("GGGG").evidence.dosage, Some(2.0));
        // The wells that can be measured are measured as before.
        assert!((observations[0].evidence.dosage.unwrap() - 2.0).abs() < 1e-9);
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
        let dosage_of = |well: usize, sequence: &str| {
            observations
                .iter()
                .find(|o| o.well == well && o.sequence == sequence)
                .and_then(|o| o.evidence.dosage)
                .unwrap()
        };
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
    /// does not make the gene one of four copies. (It did: "the smallest
    /// allele of a well is one copy" took it for one copy of 3.5, and
    /// every sequence of the gene had twice its copies.)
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
        let dosage_of = |well: usize, sequence: &str| {
            observations
                .iter()
                .find(|o| o.well == well && o.sequence == sequence)
                .and_then(|o| o.evidence.dosage)
                .unwrap()
        };
        assert!((dosage_of(0, "AAAA") - 1.0).abs() < 1e-9);
        assert!((dosage_of(0, "AAAT") - 0.4).abs() < 1e-9);
        assert!((dosage_of(23, "AAAA") - 2.0).abs() < 1e-9);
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

    #[test]
    fn copy_tail_is_small_only_well_below_one_copy() {
        // 100 reads expected per copy, 20 % spread between alleles.
        assert!(log10_copy_tail(100, 100.0, 0.2) > -0.5);
        assert!(log10_copy_tail(250, 100.0, 0.2) > -0.01);
        assert!(log10_copy_tail(50, 100.0, 0.2) < -2.5);
        assert!(log10_copy_tail(5, 100.0, 0.2) < -12.0);
        // Monotone in the count, and continuous across the approximation switch.
        assert!(log10_copy_tail(10, 100.0, 0.2) < log10_copy_tail(20, 100.0, 0.2));
        let (below, above) = (
            log10_copy_tail(300, 400.0, 0.2),
            log10_copy_tail(301, 400.0, 0.2),
        );
        assert!((below - above).abs() < 0.05, "{below} {above}");
    }
}
