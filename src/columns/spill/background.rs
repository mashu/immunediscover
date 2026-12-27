//! How often an allele has few reads in a well for reasons of its own.

use super::plate::{Plate, Shows};

/// For every allele, the wells that tell of it ([`Shows::tells`]), and
/// those of them in which it has few reads.
///
/// An allele that is read poorly has few reads in many wells, and so has
/// one that an error makes of a common allele. Few reads of it then say
/// little of any one well. What a well shows because it received the reads
/// of a well that is known is no such reason, and is left out
/// ([`Background::leave_out`]): where one well spilled into many, its
/// alleles would else seem to be read poorly.
#[derive(Debug)]
pub(super) struct Background {
    /// For every allele, how many wells count, and how many of these have
    /// few reads of it.
    wells: Vec<usize>,
    few: Vec<usize>,
    /// Well by well, for every allele: whether the well has few reads of
    /// it; `None` where the well does not count.
    told: Vec<Option<bool>>,
}

impl Background {
    pub(super) fn of(plate: &Plate<'_>) -> Self {
        let mut background = Background {
            wells: vec![0; plate.alleles()],
            few: vec![0; plate.alleles()],
            told: Vec::with_capacity(plate.wells() * plate.alleles()),
        };
        for well in 0..plate.wells() {
            for allele in 0..plate.alleles() {
                let shows = plate.shows(well, allele);
                background.wells[allele] += usize::from(shows.tells());
                background.few[allele] += usize::from(shows == Shows::Few);
                let told = shows.tells().then_some(shows == Shows::Few);
                background.told.push(told);
            }
        }
        background
    }

    fn at(&self, well: usize, allele: usize) -> usize {
        well * self.wells.len() + allele
    }

    /// From now on `well` does not count for `allele`. Whether it did.
    pub(super) fn leave_out(&mut self, well: usize, allele: usize) -> bool {
        let at = self.at(well, allele);
        let told = self.told[at].take();
        self.wells[allele] -= usize::from(told.is_some());
        self.few[allele] -= usize::from(told == Some(true));
        told.is_some()
    }

    /// How likely `allele` is to have few reads in `well`, by how often it
    /// has them in the other wells.
    ///
    /// Derived: half a well with few reads and half a well without are
    /// added to those that were seen (the estimate of Jeffreys). So an
    /// allele that no other well shows in few reads is not held to be
    /// impossible there: with 93 other wells, it is taken to happen in one
    /// of 188.
    pub(super) fn in_well(&self, well: usize, allele: usize) -> f64 {
        let own = self.told[self.at(well, allele)];
        let few = self.few[allele] - usize::from(own == Some(true));
        let wells = self.wells[allele] - usize::from(own.is_some());
        (few as f64 + 0.5) / (wells as f64 + 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::super::plate::Seen;
    use super::*;

    #[test]
    fn the_other_wells_tell_how_often_an_allele_has_few_reads() {
        // Allele 2: a main allele in the first well, few reads in the next
        // two, not seen in the last three.
        let counts = [80, 10, 9, 0, 0, 0];
        let row = |well: usize, allele: &str, count: i64| Seen {
            well: well.to_string(),
            donor: format!("D{well}"),
            gene: "G".to_string(),
            allele: allele.to_string(),
            count,
        };
        let seen: Vec<Seen> = counts
            .iter()
            .enumerate()
            .flat_map(|(well, &count)| [row(well, "G*1", 100), row(well, "G*2", count)])
            .collect();
        let plate = Plate::of(&seen);
        let mut background = Background::of(&plate);
        // Five wells tell of it, two with few reads; a well does not count
        // for itself.
        assert_eq!(background.in_well(1, 1), 1.5 / 5.0);
        assert_eq!(background.in_well(3, 1), 2.5 / 5.0);
        // The first well carries it and does not count for any.
        assert_eq!(background.in_well(0, 1), 2.5 / 6.0);
        // What the second well shows is explained.
        assert!(background.leave_out(1, 1));
        assert!(!background.leave_out(1, 1));
        assert_eq!(background.in_well(1, 1), 1.5 / 5.0);
        assert_eq!(background.in_well(2, 1), 0.5 / 4.0);
        assert_eq!(background.in_well(3, 1), 1.5 / 4.0);
        // Allele 1 is a main allele everywhere: nothing is known of it.
        assert_eq!(background.in_well(2, 0), 0.5);
    }
}
