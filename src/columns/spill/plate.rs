//! What every allele is in every well of the plate.

use std::collections::{BTreeMap, BTreeSet, HashMap};

/// An allele counts from this many reads in a well.
///
/// Chosen: fewer are left to chance. One read of an allele is mostly a
/// read of another allele with an error at the right place.
pub const MIN_READS: i64 = 3;
/// An allele has few reads with less than this share of the reads of the
/// allele of its gene with the most in the well.
///
/// Chosen: the two alleles of a gene that a donor carries have about as
/// many reads each. One with less than half the reads of the other is
/// read poorly, or came from elsewhere.
pub const FEW: f64 = 0.5;

/// An allele in a well. `well` is empty for a table that does not say
/// where its donors sit: every donor is then one well.
#[derive(Debug, Clone, PartialEq)]
pub struct Seen {
    pub well: String,
    pub donor: String,
    pub gene: String,
    pub allele: String,
    pub count: i64,
}

/// What an allele is in a well.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shows {
    /// A main allele: it has [`MIN_READS`] reads or more, and not few.
    Main,
    /// Not a main allele here, but one in another well of the same donor:
    /// the donor's own, however few reads it has here. So the reads of a
    /// well of the same donor bring nothing that would show.
    Own,
    /// It has [`MIN_READS`] reads or more, and few beside the main allele
    /// of its gene ([`FEW`]).
    Few,
    /// It is not there, or in fewer reads than count.
    Absent,
    /// It is no main allele, and its gene has so few reads in the well, or
    /// none, that no allele beside the main one could be seen in few.
    Untold,
}

impl Shows {
    /// Whether the well tells of the allele: reads of it that came from
    /// another well could show here, in few reads.
    pub(super) fn tells(self) -> bool {
        matches!(self, Shows::Few | Shows::Absent)
    }
}

/// How a well is named where donors are named: by its donor, and, for a
/// donor that sits in more than one well, with the well.
fn named(well: &str, donor: &str, wells_of_donor: usize) -> String {
    if wells_of_donor > 1 {
        format!("{donor} (well {well})")
    } else {
        donor.to_string()
    }
}

/// The reads of every allele in every well. Wells and alleles are known
/// by their numbers, which are given in the order of their names: the
/// order of the rows decides nothing, not even between two wells that
/// explain another equally well.
#[derive(Debug)]
pub(super) struct Plate<'a> {
    /// The wells, as donor and well: in the order of the donors.
    wells: Vec<(&'a str, &'a str)>,
    /// How every well is named ([`named`]).
    names: Vec<String>,
    /// The alleles, as gene and allele.
    alleles: Vec<(&'a str, &'a str)>,
    /// The reads of every allele, well by well.
    reads: Vec<i64>,
    /// What every allele is, well by well.
    shows: Vec<Shows>,
    /// For every well and allele: the reads of the allele of the same gene
    /// with the most.
    most: Vec<i64>,
    /// For every well: the reads of all its alleles together.
    of_well: Vec<i64>,
    /// For every allele: its reads in all wells together.
    of_allele: Vec<i64>,
    /// The reads of all alleles in all wells together.
    all: i64,
}

/// Every one of `all` with its place in their order.
fn numbered<T: Ord + std::hash::Hash + Copy>(
    all: impl Iterator<Item = T>,
) -> (Vec<T>, HashMap<T, usize>) {
    let sorted: Vec<T> = all.collect::<BTreeSet<T>>().into_iter().collect();
    let number = sorted
        .iter()
        .enumerate()
        .map(|(at, of)| (*of, at))
        .collect();
    (sorted, number)
}

impl<'a> Plate<'a> {
    /// An allele that is given more than once for a well (once for
    /// everything that stands beside it in the reads) is one allele, with
    /// the most reads it is given with.
    pub(super) fn of(seen: &'a [Seen]) -> Self {
        let well_of = |row: &'a Seen| (row.donor.as_str(), row.well.as_str());
        let allele_of = |row: &'a Seen| (row.gene.as_str(), row.allele.as_str());
        let (wells, well_number) = numbered(seen.iter().map(well_of));
        let (alleles, allele_number) = numbered(seen.iter().map(allele_of));
        let mut reads = vec![0i64; wells.len() * alleles.len()];
        for row in seen {
            let at = well_number[&well_of(row)] * alleles.len() + allele_number[&allele_of(row)];
            reads[at] = reads[at].max(row.count);
        }

        let mut most = Vec::with_capacity(reads.len());
        for well in 0..wells.len() {
            let here = &reads[well * alleles.len()..][..alleles.len()];
            let mut of_gene: HashMap<&str, i64> = HashMap::new();
            for ((gene, _), &count) in alleles.iter().zip(here) {
                let entry = of_gene.entry(gene).or_insert(0);
                *entry = (*entry).max(count);
            }
            most.extend(alleles.iter().map(|(gene, _)| of_gene[gene]));
        }

        let mut wells_of_donor: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for (well, (donor, _)) in wells.iter().enumerate() {
            wells_of_donor.entry(donor).or_default().push(well);
        }
        let names = wells
            .iter()
            .map(|(donor, well)| named(well, donor, wells_of_donor[donor].len()))
            .collect();

        let mut shows: Vec<Shows> = reads
            .iter()
            .zip(&most)
            .map(|(&count, &most)| shown(count, most))
            .collect();
        for of_donor in wells_of_donor.values().filter(|wells| wells.len() > 1) {
            for allele in 0..alleles.len() {
                let at = |well: &usize| well * alleles.len() + allele;
                if of_donor.iter().any(|well| shows[at(well)] == Shows::Main) {
                    for here in of_donor.iter().map(at) {
                        if shows[here] != Shows::Main {
                            shows[here] = Shows::Own;
                        }
                    }
                }
            }
        }

        let of_well: Vec<i64> = (0..wells.len())
            .map(|well| reads[well * alleles.len()..][..alleles.len()].iter().sum())
            .collect();
        let of_allele = (0..alleles.len())
            .map(|allele| reads.iter().skip(allele).step_by(alleles.len()).sum())
            .collect();
        Plate {
            wells,
            names,
            alleles,
            reads,
            shows,
            most,
            all: of_well.iter().sum(),
            of_well,
            of_allele,
        }
    }

    /// How many wells there are.
    pub(super) fn wells(&self) -> usize {
        self.wells.len()
    }

    /// How many alleles were found in any of them.
    pub(super) fn alleles(&self) -> usize {
        self.alleles.len()
    }

    /// A well, as well and donor.
    pub(super) fn well(&self, well: usize) -> (&'a str, &'a str) {
        let (donor, well) = self.wells[well];
        (well, donor)
    }

    /// A well as it is named where donors are named.
    pub(super) fn name(&self, well: usize) -> &str {
        &self.names[well]
    }

    /// An allele, as gene and allele.
    pub(super) fn allele(&self, allele: usize) -> (&'a str, &'a str) {
        self.alleles[allele]
    }

    fn at(&self, well: usize, allele: usize) -> usize {
        well * self.alleles.len() + allele
    }

    pub(super) fn shows(&self, well: usize, allele: usize) -> Shows {
        self.shows[self.at(well, allele)]
    }

    pub(super) fn reads(&self, well: usize, allele: usize) -> i64 {
        self.reads[self.at(well, allele)]
    }

    /// The reads of an allele beside those of the allele of its gene with
    /// the most.
    pub(super) fn ratio(&self, well: usize, allele: usize) -> f64 {
        self.reads(well, allele) as f64 / self.most[self.at(well, allele)] as f64
    }

    /// All reads of a well that show an allele.
    pub(super) fn all_reads(&self, well: usize) -> f64 {
        self.of_well[well] as f64
    }

    /// The share of the reads of a well that show an allele. Shares, not
    /// reads, are held against each other between wells: a well with many
    /// reads has more of everything.
    pub(super) fn share(&self, well: usize, allele: usize) -> f64 {
        self.reads(well, allele) as f64 / self.all_reads(well).max(1.0)
    }

    /// The share of an allele among the reads of all wells but one.
    pub(super) fn share_elsewhere(&self, well: usize, allele: usize) -> f64 {
        let all = self.all - self.of_well[well];
        (self.of_allele[allele] - self.reads(well, allele)) as f64 / (all as f64).max(1.0)
    }

    /// The alleles with few reads of a well.
    pub(super) fn few(&self, well: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.alleles()).filter(move |&allele| self.shows(well, allele) == Shows::Few)
    }

    /// The alleles that reads of `other` would bring to `well`, and that
    /// would tell of it: the main alleles of `other` that are none of
    /// `well`, where `well` tells of them.
    pub(super) fn brought(&self, other: usize, well: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.alleles())
            .filter(move |&allele| self.carries(other, allele) && self.shows(well, allele).tells())
    }

    /// The allele is a main allele of the well.
    pub(super) fn carries(&self, well: usize, allele: usize) -> bool {
        self.shows(well, allele) == Shows::Main
    }
}

/// What an allele with `count` reads is in a well where the allele of its
/// gene with the most has `most`, as far as this well alone says.
fn shown(count: i64, most: i64) -> Shows {
    let few_below = FEW * most as f64;
    if count >= MIN_READS && count as f64 >= few_below {
        Shows::Main
    } else if MIN_READS as f64 >= few_below {
        Shows::Untold
    } else if count >= MIN_READS {
        Shows::Few
    } else {
        Shows::Absent
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_an_allele_is_beside_the_main_allele_of_its_gene() {
        assert_eq!(shown(100, 100), Shows::Main);
        assert_eq!(shown(50, 100), Shows::Main);
        assert_eq!(shown(49, 100), Shows::Few);
        assert_eq!(shown(3, 100), Shows::Few);
        assert_eq!(shown(2, 100), Shows::Absent);
        assert_eq!(shown(0, 100), Shows::Absent);
        // With seven reads of the main allele three are few; with six they
        // are half of them, so that nothing could be seen in few.
        assert_eq!(shown(3, 7), Shows::Few);
        assert_eq!(shown(0, 7), Shows::Absent);
        assert_eq!(shown(3, 6), Shows::Main);
        assert_eq!(shown(0, 6), Shows::Untold);
        assert_eq!(shown(0, 0), Shows::Untold);
        assert_eq!(shown(2, 2), Shows::Untold);
    }

    #[test]
    fn a_donor_in_two_wells_has_its_own_alleles_in_both() {
        let row = |well: &str, donor: &str, allele: &str, count: i64| Seen {
            well: well.to_string(),
            donor: donor.to_string(),
            gene: "G".to_string(),
            allele: allele.to_string(),
            count,
        };
        let seen = [
            row("2", "D1", "G*2", 10),
            row("2", "D1", "G*1", 90),
            row("1", "D1", "G*1", 90),
            row("1", "D1", "G*2", 80),
            row("10", "D2", "G*1", 40),
            row("10", "D2", "G*2", 10),
            // Once more, with other bases beside it.
            row("10", "D2", "G*2", 4),
        ];
        let plate = Plate::of(&seen);
        assert_eq!((plate.wells(), plate.alleles()), (3, 2));
        // The donors in their order, whatever their wells are called.
        assert_eq!(plate.well(2), ("10", "D2"));
        let of_well = |well: usize| [plate.shows(well, 0), plate.shows(well, 1)];
        assert_eq!(of_well(0), [Shows::Main, Shows::Main]);
        assert_eq!(of_well(1), [Shows::Main, Shows::Own]);
        assert_eq!(of_well(2), [Shows::Main, Shows::Few]);
        assert_eq!(plate.name(1), "D1 (well 2)");
        assert_eq!(plate.name(2), "D2");
        assert_eq!(plate.reads(2, 1), 10);
        assert_eq!(plate.share(2, 1), 0.2);
        assert_eq!(plate.share_elsewhere(2, 1), 90.0 / 270.0);
        assert_eq!(plate.brought(0, 2).collect::<Vec<_>>(), [1]);
        assert_eq!(plate.brought(0, 1).count(), 0);
        assert_eq!(plate.few(2).collect::<Vec<_>>(), [1]);
    }
}
