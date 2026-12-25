//! Whether the level most donors show of a gene is one copy of it or two.
//!
//! The fit of [`amplification`](super::amplification) gives every gene the
//! level that at least half of the donors holding it reach. Where nearly
//! every chromosome carries the gene that level is two copies. It is one
//! copy where many chromosomes do not: a gene that is deleted on more
//! than a third of the chromosomes is held once by most of the donors who
//! hold it at all, and several V genes of the human heavy chain are. The
//! same holds, for the reads of the counted alleles, of a gene whose
//! common allele the database lacks: a chromosome that carries it shows
//! no counted allele, whatever the reason.
//!
//! The donors say which of the two it is. With a share `q` of the
//! chromosomes without the gene, donors hold none, one or two copies in
//! the proportions `q^2`, `2q(1 - q)` and `(1 - q)^2`, and two copies give
//! twice the reads of one. Where the usual level is one copy, some donors
//! stand at twice that level and some have no reads of the gene at all;
//! where it is two copies, some may stand at half of it and few lack the
//! gene. A donor with two alleles of the gene holds two copies, which
//! places that donor under either reading. Both readings are fitted
//! ([`Reading`]), each with the share `q` and the exact level that suit
//! it best, and one copy is concluded only where it explains the donors
//! clearly better ([`CLEARLY_BETTER`]): without that, a gene has two
//! copies.
//!
//! What this cannot tell from a chromosome without the gene is an allele
//! that is common and amplifies at a third of the others or less.

use std::f64::consts::{LN_2, PI};

/// Times better than two copies that one copy must explain the donors to
/// be concluded. Chosen: with twenty, two simulated cohorts in a hundred
/// of 6 or 12 donors, and none in a hundred of 24 or 48, were read as one
/// copy where a fifth of the chromosomes lack the gene. Where half of
/// them lack it, 72 in a hundred cohorts of 48 donors were, and 21 of 12.
const CLEARLY_BETTER: f64 = 20.0;
/// Share of the donors that are taken to stand where the model does not
/// put them: three copies, a failed amplification, reads of another well.
/// Chosen: one in fifty, about two donors of a plate.
const ODD_DONORS: f64 = 0.02;
/// Range of levels, in natural logarithms, over which an odd donor may
/// lie anywhere: a factor of ten to either side.
const ODD_RANGE: f64 = 2.0 * std::f64::consts::LN_10;
/// Smallest scatter of a donor around the level of its copies, besides
/// the luck of the count. Chosen: 10 %, less than any two amplifications
/// of one sample agree to.
const MIN_SCATTER: f64 = 0.1;
/// Share of the usual level below which a donor has no copy of the gene:
/// a quarter of a copy where the usual level is two.
const NO_COPY: f64 = 0.125;
/// Steps of the level of one copy, in natural logarithms (5 %).
const LEVEL_STEP: f64 = 0.05;
/// Steps to either side of a reading's level. Seven reach halfway to the
/// level of the other reading, half of ln 2 away.
const LEVEL_STEPS: i32 = 7;
/// Steps of the share of chromosomes without the gene.
const SHARE_STEPS: u32 = 50;

/// What a donor shows of a gene, where its wells are deep enough to show
/// a copy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Held {
    /// Natural logarithm of the donor's reads over those of the usual
    /// level; `None` without reads of the gene.
    pub level: Option<f64>,
    /// The reads that level rests on.
    pub reads: f64,
    /// Alleles of the gene the donor shows.
    pub alleles: usize,
}

/// The density of a normal deviate.
fn normal(x: f64, deviation: f64) -> f64 {
    (-0.5 * (x / deviation).powi(2)).exp() / (deviation * (2.0 * PI).sqrt())
}

/// The best account of the donors with the level of one copy near a given
/// one.
#[derive(Debug, Clone, Copy)]
struct Reading {
    ln_likelihood: f64,
    /// Level of one copy, as [`Held::level`] is measured.
    one_copy: f64,
}

impl Reading {
    /// Fit the level of one copy, near `around`, and the share of
    /// chromosomes without the gene.
    fn near(around: f64, donors: &[Held], scatter: f64) -> Reading {
        (-LEVEL_STEPS..=LEVEL_STEPS)
            .map(|step| around + f64::from(step) * LEVEL_STEP)
            .map(|one_copy| {
                // Per donor: how well one copy and two copies fit.
                let fits: Vec<Option<[f64; 2]>> = donors
                    .iter()
                    .map(|donor| {
                        let level = donor.level.filter(|level| *level >= NO_COPY.ln())?;
                        let deviation = (scatter * scatter + 1.0 / donor.reads).sqrt();
                        // Two alleles do not sit on one chromosome.
                        let single = if donor.alleles > 1 { ODD_DONORS } else { 1.0 };
                        Some([
                            single * normal(level - one_copy, deviation),
                            normal(level - one_copy - LN_2, deviation),
                        ])
                    })
                    .collect();
                let ln_likelihood = (0..SHARE_STEPS)
                    .map(|step| f64::from(step) / f64::from(SHARE_STEPS))
                    .map(|without| ln_likelihood(&fits, without))
                    .fold(f64::NEG_INFINITY, f64::max);
                Reading {
                    ln_likelihood,
                    one_copy,
                }
            })
            .max_by(|a, b| a.ln_likelihood.total_cmp(&b.ln_likelihood))
            .expect("a level or more")
    }
}

/// How likely the donors are with a share `without` of the chromosomes
/// without the gene. `fits`: how well one and two copies fit a donor's
/// level, `None` for a donor without the gene.
fn ln_likelihood(fits: &[Option<[f64; 2]>], without: f64) -> f64 {
    let with = 1.0 - without;
    let odd = ODD_DONORS / 2.0;
    fits.iter()
        .map(|fit| match fit {
            None => (1.0 - ODD_DONORS) * without * without + odd,
            Some([one, two]) => {
                (1.0 - ODD_DONORS) * (2.0 * without * with * one + with * with * two)
                    + odd / ODD_RANGE
            }
        })
        .map(f64::ln)
        .sum()
}

/// The level of one copy, as [`Held::level`] is measured, where the
/// donors show that the usual level (0) is one copy of the gene and not
/// two. `scatter` is the spread (standard deviation of the logarithm) of
/// the reads of a gene around what the fit expects.
pub fn usual_level_is_one_copy(donors: &[Held], scatter: f64) -> Option<f64> {
    let scatter = scatter.max(MIN_SCATTER);
    let one = Reading::near(0.0, donors, scatter);
    let two = Reading::near(-LN_2, donors, scatter);
    (one.ln_likelihood - two.ln_likelihood > CLEARLY_BETTER.ln()).then_some(one.one_copy)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::Dice;
    use crate::stats::robust::upper_median;

    /// Donors with a gene that `without` of the chromosomes lack, at 60
    /// reads per copy, and levels that scatter by a fifth. Half of the
    /// chromosomes with the gene carry the one allele, half the other.
    fn cohort(donors: usize, without: f64, dice: &mut Dice) -> (Vec<Held>, usize) {
        let mut held: Vec<Held> = (0..donors)
            .map(|_| {
                let mut copies = [0u32; 2];
                for _ in 0..2 {
                    if dice.uniform() >= without {
                        copies[usize::from(dice.uniform() < 0.5)] += 1;
                    }
                }
                // Twelve uniform numbers add up to nearly a normal one.
                let deviate = (0..12).map(|_| dice.uniform()).sum::<f64>() - 6.0;
                let per_copy = 60.0 * (0.2 * deviate).exp();
                let reads: u64 = copies
                    .iter()
                    .map(|n| dice.poisson(per_copy * f64::from(*n)))
                    .sum();
                Held {
                    level: (reads > 0).then(|| (reads as f64).ln()),
                    reads: reads as f64,
                    alleles: copies.iter().filter(|n| **n > 0).count(),
                }
            })
            .collect();
        let levels: Vec<f64> = held.iter().filter_map(|donor| donor.level).collect();
        let usual = upper_median(&levels);
        for donor in &mut held {
            donor.level = donor.level.map(|level| level - usual);
        }
        // The copies that the usual level is, by the reads of one copy.
        (held, (usual.exp() / 60.0).round() as usize)
    }

    /// Of `cohorts` cohorts, those whose usual level is `usual` copies,
    /// and how many of these are read as one copy. Which of the two it is
    /// differs by chance between cohorts of one kind.
    fn read_as_one_copy(donors: usize, without: f64, cohorts: usize, usual: usize) -> [usize; 2] {
        let mut dice = Dice::new(17);
        let mut found = [0, 0];
        for _ in 0..cohorts {
            let (held, truly) = cohort(donors, without, &mut dice);
            if truly == usual {
                found[0] += 1;
                found[1] += usize::from(usual_level_is_one_copy(&held, 0.2).is_some());
            }
        }
        found
    }

    #[test]
    fn a_gene_on_most_chromosomes_has_two_copies_at_its_usual_level() {
        for donors in [6, 12, 24, 48] {
            for without in [0.0, 0.1, 0.2] {
                let [cohorts, read] = read_as_one_copy(donors, without, 40, 2);
                assert!(cohorts >= 20, "{donors} {without}: {cohorts}");
                assert!(read <= 1, "{donors} {without}: {read} of {cohorts}");
            }
        }
    }

    #[test]
    fn a_gene_missing_on_most_chromosomes_has_one_copy_at_its_usual_level() {
        for without in [0.6, 0.7, 0.8] {
            let [cohorts, read] = read_as_one_copy(48, without, 40, 1);
            assert!(cohorts >= 30, "{without}: {cohorts}");
            assert!(4 * read >= 3 * cohorts, "{without}: {read} of {cohorts}");
        }
    }

    #[test]
    fn the_level_of_one_copy_is_found_where_it_is() {
        let mut dice = Dice::new(5);
        for _ in 0..20 {
            let (held, usual) = cohort(96, 0.6, &mut dice);
            assert_eq!(usual, 1);
            let level = usual_level_is_one_copy(&held, 0.2).expect("one copy");
            assert!(level.abs() <= 0.2, "{level}");
        }
    }

    /// Donors with these levels, in copies of 100 reads, and alleles.
    fn donors(of: &[(usize, f64, usize)]) -> Vec<Held> {
        of.iter()
            .flat_map(|&(n, level, alleles)| {
                std::iter::repeat_n(
                    Held {
                        level: (level > 0.0).then(|| level.ln()),
                        reads: 100.0 * level,
                        alleles,
                    },
                    n,
                )
            })
            .collect()
    }

    #[test]
    fn two_alleles_at_the_usual_level_are_two_copies() {
        // Twenty donors at the usual level, eight at twice of it, eight
        // without the gene: one copy, if each shows one allele. Donors
        // with two alleles at the usual level hold two copies there.
        let one = donors(&[(20, 1.0, 1), (8, 2.0, 1), (8, 0.0, 0)]);
        assert!(usual_level_is_one_copy(&one, 0.1).is_some());
        let two = donors(&[(20, 1.0, 2), (8, 2.0, 1), (8, 0.0, 0)]);
        assert_eq!(usual_level_is_one_copy(&two, 0.1), None);
    }

    #[test]
    fn one_level_and_nobody_without_the_gene_is_two_copies() {
        assert_eq!(usual_level_is_one_copy(&donors(&[(48, 1.0, 1)]), 0.1), None);
        assert_eq!(usual_level_is_one_copy(&[], 0.1), None);
        // Stray reads are no copy: the donors without the gene.
        let stray = donors(&[(20, 1.0, 1), (8, 2.0, 1), (8, 0.02, 1)]);
        assert!(usual_level_is_one_copy(&stray, 0.1).is_some());
    }
}
