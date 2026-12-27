//! Which donor every well holds.
//!
//! A sample is measured per well: reads, copies and evidence belong to
//! the well. A donor is a name of the column `donor`. Where donors are
//! counted or compared (`donors_seen`, `carriers`, `segregates`), two
//! wells that hold the same donor are one donor.

use std::collections::HashMap;

use super::observations::Donor;

/// The donor of every well, by the number the observations give the well.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Wells {
    donor_of: Vec<usize>,
    donors: usize,
}

impl Wells {
    /// A plate on which every well holds a donor of its own.
    pub fn one_per_donor(wells: usize) -> Self {
        Wells {
            donor_of: (0..wells).collect(),
            donors: wells,
        }
    }

    /// The wells as they are keyed, by well and donor: wells with the
    /// same donor are one donor.
    pub fn of(keys: &[Donor]) -> Self {
        let mut numbers: HashMap<&str, usize> = HashMap::new();
        let donor_of = keys
            .iter()
            .map(|(_, donor)| {
                let next = numbers.len();
                *numbers.entry(donor.as_str()).or_insert(next)
            })
            .collect();
        Wells {
            donor_of,
            donors: numbers.len(),
        }
    }

    /// The number of wells.
    pub fn len(&self) -> usize {
        self.donor_of.len()
    }

    pub fn is_empty(&self) -> bool {
        self.donor_of.is_empty()
    }

    /// The number of donors.
    pub fn donors(&self) -> usize {
        self.donors
    }

    pub fn donor_of(&self, well: usize) -> usize {
        self.donor_of[well]
    }

    /// The wells of every donor, by the number of the donor.
    pub fn by_donor(&self) -> Vec<Vec<usize>> {
        let mut wells = vec![Vec::new(); self.donors];
        for (well, donor) in self.donor_of.iter().enumerate() {
            wells[*donor].push(well);
        }
        wells
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wells_of_one_donor_are_one_donor() {
        let key = |well: &str, donor: &str| (well.to_string(), donor.to_string());
        let wells = Wells::of(&[key("1", "D1"), key("2", "D2"), key("3", "D1")]);
        assert_eq!((wells.len(), wells.donors()), (3, 2));
        assert_eq!(wells.donor_of(0), wells.donor_of(2));
        assert_ne!(wells.donor_of(0), wells.donor_of(1));
        assert_eq!(wells.by_donor(), [vec![0, 2], vec![1]]);
        // Without names every well is a donor.
        let wells = Wells::one_per_donor(3);
        assert_eq!((wells.len(), wells.donors()), (3, 3));
        assert_eq!(wells.by_donor(), [vec![0], vec![1], vec![2]]);
    }
}
