//! Who has a thing at all, and who only shows strays of it.
//!
//! A few reads of a gene stand in wells whose donor lacks it: reads that
//! were given to the wrong well, or reads of a like gene with one base
//! read wrong. They are a small part of what a copy gives, but where most
//! donors lack the gene most of the wells with reads of it have only
//! these, and the median over "the donors with reads of the gene" is the
//! level of the strays. What is usual for the donors who have a thing is
//! therefore asked of those who come near the ones with the most of it.
//!
//! That the others are far below the most is not enough to call them
//! strays. Three wells can have twenty times the reads of the other
//! ninety, and three donors a common allele that the primers fit while
//! the others have one that they fit badly. Strays are few in two ways:
//! each of them is a small part of what a donor has, and so are all of
//! them together ([`Strays`]). The others of a plate are not: what most
//! of the reads show, or a good part of them, is no accident.

/// Donors that must stand at a level or above it before it says how much
/// of a thing there is where it is. The smallest number in which one odd
/// donor, and a second, do not decide.
const OUTVOTED: usize = 3;

/// What strays come to at most, beside the amounts of those who have a
/// thing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Strays {
    /// Each, as a share of the high amounts.
    each: f64,
    /// All of them together, as a share of all amounts.
    together: f64,
}

/// Strays of a gene or an allele. Chosen: a donor with one copy beside
/// donors with four stands at a quarter, and half of that leaves room for
/// uneven amplification. The strays of 90 donors, each a hundredth of what
/// a copy gives, come to a quarter of all when three donors have the gene:
/// the fewest of whom it is asked.
pub const OF_A_GENE: Strays = Strays {
    each: 0.125,
    together: 0.25,
};

/// The reads of wells without a sample. Chosen: wells differ in their
/// reads far more than donors do in their copies. Of the reads of a plate
/// a few in a hundred are given to the wrong well, and never a tenth,
/// however many of the wells are empty.
pub const OF_A_PLATE: Strays = Strays {
    each: 0.05,
    together: 0.1,
};

impl Strays {
    /// The amount from which on a donor has the thing: [`Strays::each`] of
    /// a high amount. That is the third highest, or the next one below it
    /// beside which the amounts that are left out are no more together
    /// than strays are. Nought where fewer than three amounts are given:
    /// each of them then counts.
    pub fn least_held(self, amounts: impl IntoIterator<Item = f64>) -> f64 {
        let mut amounts: Vec<f64> = amounts
            .into_iter()
            .filter(|amount| amount.is_finite())
            .map(|amount| amount.max(0.0))
            .collect();
        amounts.sort_unstable_by(|a, b| b.total_cmp(a));
        let all: f64 = amounts.iter().sum();
        amounts
            .iter()
            .skip(OUTVOTED - 1)
            .map(|high| self.each * high)
            .find(|least| {
                let held = amounts.partition_point(|amount| amount >= least);
                amounts[held..].iter().sum::<f64>() <= self.together * all
            })
            .unwrap_or(0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How many of the amounts are held.
    fn held(strays: Strays, amounts: &[f64]) -> usize {
        let least = strays.least_held(amounts.iter().copied());
        amounts.iter().filter(|amount| **amount >= least).count()
    }

    #[test]
    fn strays_are_told_from_what_a_donor_has() {
        // Three donors have the gene, six show strays of it: a median
        // over all nine would be a stray.
        let amounts = [1200.0, 9.0, 7.0, 640.0, 12.0, 8.0, 1100.0, 10.0, 9.0];
        assert_eq!(OF_A_GENE.least_held(amounts), 80.0);
        assert_eq!(held(OF_A_GENE, &amounts), 3);
        // Two odd donors do not make strays of the others.
        assert_eq!(
            OF_A_GENE.least_held([9000.0, 8000.0, 100.0, 90.0, 110.0]),
            110.0 / 8.0
        );
        // Three donors of 94 have the gene, the others a hundredth of it.
        let rare = [vec![100.0; 3], vec![1.0; 91]].concat();
        assert_eq!(held(OF_A_GENE, &rare), 3);
        // Most wells of a plate are empty.
        let wells = [vec![15_000.0; 28], vec![400.0; 68]].concat();
        assert_eq!(held(OF_A_PLATE, &wells), 28);
    }

    #[test]
    fn what_a_good_part_of_the_reads_shows_is_no_stray() {
        // Three wells with many times the reads of the others.
        for times in [19.0, 21.0, 100.0] {
            let wells = [vec![200.0 * times; 3], vec![200.0; 45]].concat();
            assert_eq!(held(OF_A_PLATE, &wells), 48, "{times}");
            // And some that are empty: they are left out as ever.
            let wells = [wells, vec![2.0; 15]].concat();
            assert_eq!(held(OF_A_PLATE, &wells), 48, "{times}");
        }
        // Three donors have an allele that amplifies ten times as well as
        // the one the others have.
        let gene = [vec![0.17; 3], vec![0.0196; 30]].concat();
        assert_eq!(held(OF_A_GENE, &gene), 33);
    }

    #[test]
    fn with_fewer_than_three_donors_everyone_counts() {
        assert_eq!(OF_A_GENE.least_held([]), 0.0);
        assert_eq!(OF_A_GENE.least_held([500.0, 3.0]), 0.0);
        assert_eq!(OF_A_GENE.least_held([500.0, 3.0, f64::NAN]), 0.0);
    }
}
