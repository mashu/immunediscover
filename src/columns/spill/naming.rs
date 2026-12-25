//! Which wells are named as those the reads of a well may come from.

use rayon::prelude::*;

use super::background::Background;
use super::likelihood::Receiver;
use super::plate::Plate;

/// A well is named from this likelihood ratio on, as its log10, however
/// few wells there are.
///
/// Derived: as far as the model of a well without reads of another is
/// right, such a well has a ratio of c or more with a probability of at
/// most 1 / c (the mean of the ratio is then 1; Markov's inequality).
/// Every well is held against every other, so for no more than one pair of
/// wells to be expected beyond the limit, it has to be the number of
/// pairs: 10,000 for a plate of 100 wells. In truth such pairs are far
/// fewer ("How far to trust it" in the guide). Fewer wells are held to the
/// same limit, so that a mark says as much on any plate.
pub const LIMIT: f64 = 4.0;

/// The ratio, as its log10, from which on a well is named: that of
/// [`LIMIT`], and for more than 100 wells their number of pairs.
fn limit_of(wells: usize) -> f64 {
    let pairs = wells * wells.saturating_sub(1);
    LIMIT.max((pairs.max(1) as f64).log10())
}

/// A well that is named for another.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Origin {
    pub(super) well: usize,
    /// The alleles with few reads of the other that this well carries as
    /// main alleles, but for those a well named before it carries.
    pub(super) alleles: Vec<usize>,
}

/// What is made of a well.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Weighed {
    /// For every well: how many times likelier this one is with reads of it
    /// than without, as a log10 ([`Receiver::log10_ratio`]). `None` for
    /// those whose reads would not show, as for the wells of the same donor.
    pub(super) ratios: Vec<Option<f64>>,
    /// The wells that are named, the likeliest first. Empty: the well is
    /// not marked.
    pub(super) from: Vec<Origin>,
}

impl Weighed {
    fn of(plate: &Plate<'_>, background: &Background, well: usize, limit: f64) -> Self {
        // Every other well but those that are named already.
        let weigh = |receiver: &Receiver<'_>, named: &[Origin]| -> Vec<Option<f64>> {
            let is_named = |other: usize| named.iter().any(|origin| origin.well == other);
            (0..plate.wells())
                .map(|other| {
                    if is_named(other) {
                        None
                    } else {
                        receiver.log10_ratio(other)
                    }
                })
                .collect()
        };
        let mut receiver = Receiver::of(plate, background, well);
        let mut from: Vec<Origin> = Vec::new();
        let ratios = weigh(&receiver, &from);
        let mut left: Vec<usize> = plate.few(well).collect();
        let mut next = likeliest(&ratios);
        while let Some((other, _)) = next.filter(|&(_, ratio)| ratio >= limit) {
            let carried = |allele: &usize| plate.carries(other, *allele);
            let (alleles, rest) = left.into_iter().partition(carried);
            left = rest;
            from.push(Origin {
                well: other,
                alleles,
            });
            // A further well is named when it explains as clearly what the
            // ones before it leave to be explained.
            receiver = receiver.knowing(other);
            next = likeliest(&weigh(&receiver, &from));
        }
        Weighed { ratios, from }
    }
}

/// The well with the highest ratio; of several, the first.
pub(super) fn likeliest(ratios: &[Option<f64>]) -> Option<(usize, f64)> {
    ratios
        .iter()
        .enumerate()
        .filter_map(|(well, ratio)| ratio.map(|ratio| (well, ratio)))
        .max_by(|x, y| x.1.total_cmp(&y.1).then(y.0.cmp(&x.0)))
}

/// Weigh every well of the plate against every other.
///
/// What a named well explains is taken out of the background
/// ([`Background::leave_out`]), and the wells are weighed again, until no
/// more is explained. Every round takes out something, so that they end.
/// The background of the last round is returned beside what is made of
/// the wells.
pub(super) fn weighed(plate: &Plate<'_>) -> (Vec<Weighed>, Background) {
    let limit = limit_of(plate.wells());
    let mut background = Background::of(plate);
    loop {
        let made: Vec<Weighed> = (0..plate.wells())
            .into_par_iter()
            .map(|well| Weighed::of(plate, &background, well, limit))
            .collect();
        let mut more_explained = false;
        for (well, of_well) in made.iter().enumerate() {
            for origin in &of_well.from {
                for allele in plate.brought(origin.well, well) {
                    more_explained |= background.leave_out(well, allele);
                }
            }
        }
        if !more_explained {
            return (made, background);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_limit_is_the_number_of_pairs_of_wells_from_a_hundred_wells_on() {
        for few in [0, 1, 2, 3, 96, 100] {
            assert_eq!(limit_of(few), LIMIT);
        }
        assert!((limit_of(384) - (384.0f64 * 383.0).log10()).abs() < 1e-12);
    }

    #[test]
    fn of_equal_ratios_the_first_well_is_the_likeliest() {
        assert_eq!(likeliest(&[None, None]), None);
        let ratios = [None, Some(-1.0), Some(2.0), None, Some(2.0)];
        assert_eq!(likeliest(&ratios), Some((2, 2.0)));
    }
}
