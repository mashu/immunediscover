//! Could a well hold reads of another well?
//!
//! Reads that end up in the wrong well bring the alleles of that well
//! with them, in small numbers. Most of them are too few to be reported
//! as alleles of the donor; some are enough, and the donor then seems to
//! carry two alleles of genes of which it has one, or three where it has
//! two. Either way they are in the reads: alleles with far fewer reads
//! than the main allele of their gene in the well.
//!
//! Every well has some of these. An allele can be read poorly, and a
//! read now and then lands in a well it does not belong to. So every well
//! is held against every other, and it is asked how many times likelier
//! the well shows what it shows when some of its reads came from the
//! other than when none did (a likelihood ratio). One job, one module:
//!
//! 1. `plate`: what every allele is in every well. An allele has **few
//!    reads** in a well when it has at least [`MIN_READS`] and less than
//!    [`FEW`] of the reads of the allele of the same gene with the most;
//!    with more it is a main allele. All alleles found count here, also
//!    those with too few reads to be reported.
//! 2. `background`: how often an allele has few reads in a well without
//!    any reads of the one other well, by how often it has them in the
//!    wells of the plate. An allele that has few reads everywhere is read
//!    poorly, and says nothing of any one well.
//! 3. `likelihood`: the main alleles of the other well that are none of
//!    this one are those its reads would bring. If a share of the reads
//!    came from there, most of them have few reads here, the more so the
//!    more reads they have there. If not, they have few reads as often as
//!    in the other wells, or because reads of the whole plate came here
//!    (index hopping). That a brought allele is missing counts against the
//!    other well as its presence counts for it.
//! 4. `naming`: the likeliest well is named, and this one is marked,
//!    when the ratio reaches a limit that no more than one pair of wells
//!    of a clean plate is expected to reach ([`LIMIT`]). A further well is
//!    named when it reaches the limit once the reads of the first are
//!    known. What the named wells explain is no longer background for the
//!    others, and all are weighed again.
//! 5. `tables`: the columns, and the table of what they rest on.
//!
//! This finds a well in which up to about a third of the reads are those
//! of another. With more, the alleles of the other well no longer have
//! few reads beside the donor's own, and the two cannot be told apart
//! this way.
//!
//! All of this is a matter of wells. A donor that sits in two wells is
//! looked at well by well: reads of another well in one of them say
//! nothing of the other. The wells of one donor carry the same alleles,
//! so they cannot be told apart this way either: an allele that the
//! donor carries as a main allele in another of its wells is the donor's
//! own here too, however few reads it has, and a well of the same donor
//! is never looked at as the well the reads came from.
//!
//! Nothing is taken out of the table. The mark is a reason to look at the
//! well.

mod background;
mod likelihood;
mod naming;
mod plate;
mod tables;

pub use self::naming::LIMIT;
pub use self::plate::{Seen, FEW, MIN_READS};
pub use self::tables::{COLUMNS, EVIDENCE_COLUMNS};

use self::background::Background;
use self::naming::{likeliest, weighed, Weighed};
use self::plate::Plate;

/// What is made of every well of a plate.
pub struct Spill<'a> {
    plate: Plate<'a>,
    weighed: Vec<Weighed>,
    /// How often every allele has few reads in a well that no other well
    /// explains.
    background: Background,
}

/// A well that may hold reads of another well.
#[derive(Debug, Clone, PartialEq)]
pub struct Marked<'a> {
    /// The well, by the name of its donor; with the well, where a donor sits
    /// in several.
    pub well: &'a str,
    /// How many alleles with few reads it has.
    pub few: usize,
    /// How many times likelier it is with reads of the first well of
    /// `from` than without, as a log10.
    pub log10_ratio: f64,
    /// The wells its reads may come from, the likeliest first, each with
    /// how many of its alleles with few reads that well carries.
    pub from: Vec<(&'a str, usize)>,
}

impl<'a> Spill<'a> {
    /// `seen` is every allele found in every well, also those with too few
    /// reads to be reported.
    pub fn of(seen: &'a [Seen]) -> Self {
        let plate = Plate::of(seen);
        let (weighed, background) = weighed(&plate);
        Spill {
            plate,
            weighed,
            background,
        }
    }

    /// The wells that are marked, in the order of their names.
    pub fn marked(&self) -> Vec<Marked<'_>> {
        self.weighed
            .iter()
            .enumerate()
            .filter(|(_, made)| !made.from.is_empty())
            .filter_map(|(well, made)| {
                let from = made.from.iter();
                Some(Marked {
                    well: self.plate.name(well),
                    few: self.plate.few(well).count(),
                    log10_ratio: likeliest(&made.ratios)?.1,
                    from: from
                        .map(|origin| (self.plate.name(origin.well), origin.alleles.len()))
                        .collect(),
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;

    /// Genes of the plates made up here.
    const GENES: usize = 24;

    fn one(donor: usize, gene: usize, allele: usize, count: i64) -> Seen {
        Seen {
            well: String::new(),
            donor: format!("D{donor:02}"),
            gene: format!("G{gene:02}"),
            allele: format!("G{gene:02}*{allele:02}"),
            count,
        }
    }

    /// As [`one`], in a well that is named.
    fn in_well(well: &str, donor: usize, gene: usize, allele: usize, count: i64) -> Seen {
        Seen {
            well: well.to_string(),
            ..one(donor, gene, allele, count)
        }
    }

    /// A plate of `donors` donors. Every donor has allele 01 of every gene;
    /// every fifth donor has allele 02 of one gene as well, a gene of its
    /// own, and every seventh a few reads of allele 05 of one gene.
    fn plate(donors: usize) -> Vec<Seen> {
        let mut seen = Vec::new();
        for donor in 0..donors {
            for gene in 0..GENES {
                seen.push(one(donor, gene, 1, 100));
                if donor % 5 == 0 && gene == (donor / 5) % GENES {
                    seen.push(one(donor, gene, 2, 90));
                }
                if donor % 7 == 0 && gene == (donor / 7) % GENES {
                    seen.push(one(donor, gene, 5, 6));
                }
            }
        }
        seen
    }

    /// Allele `allele` of `genes`: a main allele of donor `from`, and in few
    /// reads in the wells of `into`.
    fn spill(
        seen: &mut Vec<Seen>,
        from: usize,
        genes: std::ops::Range<usize>,
        allele: usize,
        into: &[usize],
    ) {
        for gene in genes {
            seen.push(one(from, gene, allele, 100));
            seen.extend(into.iter().map(|&well| one(well, gene, allele, 10)));
        }
    }

    /// The marked wells, each with the wells named for it.
    fn named_for(seen: &[Seen]) -> Vec<(String, Vec<(String, usize)>)> {
        let spill = Spill::of(seen);
        let marked = spill.marked().into_iter();
        marked
            .map(|marked| {
                let from = marked.from.into_iter();
                let from = from.map(|(well, alleles)| (well.to_string(), alleles));
                (marked.well.to_string(), from.collect())
            })
            .collect()
    }

    fn named(well: &str, from: &[(&str, usize)]) -> (String, Vec<(String, usize)>) {
        let from = from
            .iter()
            .map(|(from, alleles)| (from.to_string(), *alleles));
        (well.to_string(), from.collect())
    }

    #[test]
    fn a_plate_where_donors_differ_as_donors_do_has_no_mark() {
        assert_eq!(named_for(&plate(40)), []);
        assert_eq!(named_for(&[]), []);
        assert_eq!(named_for(&plate(1)), []);
    }

    #[test]
    fn a_well_with_the_alleles_of_another_in_few_reads_is_marked() {
        let mut seen = plate(40);
        // D08 carries allele 03 of six genes, as nobody else does. A tenth
        // of its reads ended up in D20.
        spill(&mut seen, 8, 0..6, 3, &[20]);
        // Two reads of an allele are too few to count.
        seen.push(one(20, 9, 4, 2));
        assert_eq!(named_for(&seen), [named("D20", &[("D08", 6)])]);
        let spill = Spill::of(&seen);
        let marked = &spill.marked()[0];
        assert_eq!(marked.few, 6);
        assert!(marked.log10_ratio > LIMIT);
        // With half of the alleles missing the same reads say too little.
        let mut seen = plate(40);
        spill_half(&mut seen);
        assert_eq!(named_for(&seen), []);
    }

    /// D08 carries allele 03 of six genes, and D20 has few reads of three.
    fn spill_half(seen: &mut Vec<Seen>) {
        spill(seen, 8, 0..3, 3, &[20]);
        spill(seen, 8, 3..6, 3, &[]);
    }

    /// Two rules stood in the way before. The limit was taken from the
    /// numbers of the plate, so that no well stood out once many had
    /// received reads; and an allele that one donor carries was taken for
    /// one that is read poorly once a few wells had received it.
    #[test]
    fn wells_with_reads_of_another_are_marked_up_to_half_of_the_plate() {
        for wells in [1, 4, 5, 10, 15, 19] {
            let mut seen = plate(40);
            let into: Vec<usize> = (2..2 + wells).collect();
            spill(&mut seen, 1, 0..20, 3, &into);
            let received: Vec<_> = into
                .iter()
                .map(|well| named(&format!("D{well:02}"), &[("D01", 20)]))
                .collect();
            assert_eq!(named_for(&seen), received);
        }
        // Where most of the wells have few reads of the alleles, these say
        // too little of any one well.
        let mut seen = plate(40);
        spill(&mut seen, 1, 0..20, 3, &(2..30).collect::<Vec<usize>>());
        assert_eq!(named_for(&seen), []);
        // When every well has them from another, half of the plate can.
        let mut seen = plate(40);
        for well in 0..20 {
            spill(&mut seen, well, 0..8, 10 + well, &[20 + well]);
        }
        assert_eq!(named_for(&seen).len(), 20);
    }

    /// D01 gave reads to sixteen wells, all of which are marked. Its alleles
    /// then have few reads in many wells, but not because they are read
    /// poorly: in a seventeenth, which tells of half of them only, they
    /// still speak for D01.
    #[test]
    fn what_a_named_well_explains_does_not_hide_a_further_well() {
        let mut seen = plate(40);
        let into: Vec<usize> = (2..19).collect();
        spill(&mut seen, 1, 0..20, 3, &into);
        // The last of them has no reads of eleven of the genes.
        seen.retain(|row| row.donor != "D18" || !("G09".."G20").contains(&row.gene.as_str()));
        let marked = named_for(&seen);
        assert_eq!(marked.len(), 17);
        assert_eq!(marked[16], named("D18", &[("D01", 9)]));
        assert!(marked[..16].iter().all(|well| well.1[0].1 == 20));
    }

    #[test]
    fn an_allele_read_poorly_wherever_it_is_says_nothing() {
        // D08 has many reads of allele 03 of twenty genes. So has half of
        // the plate, in few reads.
        let mut seen = plate(40);
        for gene in 0..20 {
            seen.push(one(8, gene, 3, 100));
            for well in (9..40).filter(|well| (well + gene) % 2 == 0) {
                seen.push(one(well, gene, 3, 10));
            }
        }
        assert_eq!(named_for(&seen), []);
    }

    /// Without the explanation by the whole plate the well with many reads
    /// is said to hold the reads of whichever well.
    #[test]
    fn reads_that_hop_over_the_whole_plate_mark_no_well() {
        // Every donor carries an allele of its own of six genes. Half a
        // percent of the reads of every well are those of the plate: in a
        // well with a hundred times the reads of the others they show every
        // allele, in the others none in three reads.
        let mut seen = Vec::new();
        for well in 0..40 {
            let times = if well == 20 { 100 } else { 1 };
            for gene in 0..GENES {
                seen.push(one(well, gene, 1, 100 * times));
            }
            for own in 0..6 {
                seen.push(one(well, (well + own) % GENES, 10 + well, 100 * times));
                for other in (0..40).filter(|&other| other != well) {
                    let count = if well == 20 { 8 } else { 1 };
                    seen.push(one(well, (other + own) % GENES, 10 + other, count));
                }
            }
        }
        assert_eq!(named_for(&seen), []);
    }

    #[test]
    fn alleles_with_few_reads_that_no_well_carries_are_no_spill() {
        let mut seen = plate(40);
        // Eight alleles with few reads that nobody carries: errors, or
        // alleles of the donor that are read poorly.
        seen.extend((0..8).map(|gene| one(20, gene, 6, 12)));
        assert_eq!(named_for(&seen), []);
        // Nor when another donor has them with few reads too,
        seen.extend((0..8).map(|gene| one(9, gene, 6, 40)));
        assert_eq!(named_for(&seen), []);
        // or when no other well has any allele this one lacks.
        let seen: Vec<Seen> = (0..3)
            .flat_map(|well| (0..GENES).map(move |gene| one(well, gene, 1, 100)))
            .chain((0..8).map(|gene| one(1, gene, 6, 12)))
            .collect();
        assert_eq!(named_for(&seen), []);
    }

    #[test]
    fn a_plate_of_three_wells_can_be_judged() {
        let own = |well: usize| (0..GENES).map(move |gene| one(well, gene, 1 + well, 100));
        let mut seen: Vec<Seen> = (0..3).flat_map(own).collect();
        assert_eq!(named_for(&seen), []);
        seen.extend((0..GENES).map(|gene| one(2, gene, 1, 10)));
        assert_eq!(named_for(&seen), [named("D02", &[("D00", GENES)])]);
        // Eight such alleles say too little where one other well only tells
        // how often an allele has few reads.
        let mut seen: Vec<Seen> = (0..3).flat_map(own).collect();
        seen.extend((0..8).map(|gene| one(2, gene, 1, 10)));
        assert_eq!(named_for(&seen), []);
    }

    #[test]
    fn two_wells_can_each_have_given_reads() {
        let mut seen = plate(40);
        spill(&mut seen, 8, 0..8, 3, &[21]);
        spill(&mut seen, 9, 8..15, 4, &[21]);
        // The likelier well comes first.
        let two = named("D21", &[("D08", 8), ("D09", 7)]);
        assert_eq!(named_for(&seen), [two]);
        // Two alleles of a further well are too few to name it.
        let mut seen = plate(40);
        spill(&mut seen, 8, 0..8, 3, &[21]);
        spill(&mut seen, 9, 8..10, 4, &[21]);
        assert_eq!(named_for(&seen), [named("D21", &[("D08", 8)])]);
        // Nor does a well that carries the same alleles come second.
        let mut seen = plate(40);
        spill(&mut seen, 8, 0..8, 3, &[21]);
        spill(&mut seen, 9, 0..7, 3, &[]);
        assert_eq!(named_for(&seen), [named("D21", &[("D08", 8)])]);
    }

    /// Two wells carry the alleles with few reads. The one that has further
    /// alleles, of which the well shows nothing, is the less likely origin.
    #[test]
    fn of_two_wells_the_one_with_fewer_of_its_alleles_missing_is_named() {
        let mut seen = plate(30);
        spill(&mut seen, 2, 0..8, 3, &[]);
        spill(&mut seen, 3, 0..8, 3, &[9]);
        // Donor 2, which comes first, has four more.
        spill(&mut seen, 2, 8..12, 7, &[]);
        assert_eq!(named_for(&seen), [named("D09", &[("D03", 8)])]);
        let evidence = Spill::of(&seen).evidence(&HashSet::new()).unwrap();
        let ratios = evidence.written("other_log10_ratio").unwrap();
        let of = |other: &str| -> f64 {
            let others = evidence.written("other_donor").unwrap();
            let row = others.iter().position(|donor| donor == other).unwrap();
            ratios[row].parse().unwrap()
        };
        assert!(of("D03") > of("D02") + 1.0);
    }

    #[test]
    fn an_allele_given_twice_is_one_allele() {
        let mut seen = plate(40);
        spill(&mut seen, 8, 0..6, 3, &[20]);
        let once = named_for(&seen);
        // Once more, for other bases beside it, with fewer reads.
        seen.extend((0..6).map(|gene| one(20, gene, 3, 4)));
        assert_eq!(named_for(&seen), once);
    }

    #[test]
    fn the_order_of_the_rows_decides_nothing() {
        let mut seen = plate(40);
        // D08 and D09 carry the same alleles in as many reads: each
        // explains D20 as well as the other.
        spill(&mut seen, 9, 0..8, 3, &[20]);
        spill(&mut seen, 8, 0..8, 3, &[]);
        let forward = named_for(&seen);
        // Between the two the name decides, not which was read first.
        assert_eq!(forward, [named("D20", &[("D08", 8)])]);
        let table = Spill::of(&seen).evidence(&HashSet::new()).unwrap();
        let mut turned = seen.clone();
        turned.reverse();
        assert_eq!(named_for(&turned), forward);
        let again = Spill::of(&turned).evidence(&HashSet::new()).unwrap();
        for name in EVIDENCE_COLUMNS {
            assert_eq!(table.column(name).unwrap(), again.column(name).unwrap());
        }
    }

    /// A plate of forty donors, a well each, as [`plate`], with the wells
    /// named by their numbers. Donor 20 sits in a second well, "b", with
    /// the same alleles.
    fn plate_with_a_second_well() -> Vec<Seen> {
        let number = |row: Seen| Seen {
            well: row.donor[1..].to_string(),
            ..row
        };
        let mut seen: Vec<Seen> = plate(40).into_iter().map(number).collect();
        let second: Vec<Seen> = seen
            .iter()
            .filter(|row| row.donor == "D20")
            .map(|row| Seen {
                well: "b".to_string(),
                ..row.clone()
            })
            .collect();
        seen.extend(second);
        seen
    }

    #[test]
    fn of_two_wells_of_a_donor_only_the_one_with_reads_of_another_well_is_marked() {
        let mut seen = plate_with_a_second_well();
        // D08 carries allele 03 of eight genes. A tenth of its reads ended
        // up in the first well of D20, none in the second.
        for gene in 0..8 {
            seen.push(in_well("08", 8, gene, 3, 100));
            seen.push(in_well("20", 20, gene, 3, 10));
        }
        // A donor in two wells is named with the well.
        let first = named("D20 (well 20)", &[("D08", 8)]);
        assert_eq!(named_for(&seen), [first]);
        // Taken for one well, as a table without wells gives them, the
        // donor is marked as a whole.
        for row in &mut seen {
            row.well = String::new();
        }
        assert_eq!(named_for(&seen), [named("D20", &[("D08", 8)])]);
    }

    #[test]
    fn what_a_donor_carries_in_its_other_well_is_its_own() {
        let mut seen = plate_with_a_second_well();
        // D20 carries allele 03 of eight genes. In its second well they are
        // read poorly: few reads, but the donor's own.
        for gene in 0..8 {
            seen.push(in_well("20", 20, gene, 3, 100));
            seen.push(in_well("b", 20, gene, 3, 10));
        }
        assert_eq!(named_for(&seen), []);
        // In the well of another donor the same reads are a reason to mark
        // it, and the well they came from is named by the donor and, as the
        // donor sits in two wells, the well.
        seen.extend((0..8).map(|gene| in_well("09", 9, gene, 3, 10)));
        assert_eq!(named_for(&seen), [named("D09", &[("D20 (well 20)", 8)])]);
    }
}
