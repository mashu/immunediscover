//! How a sequence behaves across the donors of the plate.
//!
//! Being seen in many donors is not, by itself, evidence: a recurrent
//! artifact is seen wherever its parent is. What tells the two apart is
//! the pattern. A real allele is carried by some donors in a copy-like
//! amount and absent from others, also where the parent is present. A
//! recurrent artifact follows its parent everywhere, at a steady low
//! ratio, and is not carried without it.
//!
//! Donors are counted here, not wells: the wells of one donor are one
//! donor, who is seen with a sequence, or carries it, if one of the wells
//! does. The reads of a donor are those of all its wells.
//!
//! Whether a donor carries a sequence can be told only where a well of
//! the donor says what one copy of the gene of that sequence gives. A
//! donor whose wells are too shallow for that is no carrier and no
//! non-carrier: "nearly all donors" are nearly all of the donors that can
//! be told, and those are others for a gene that amplifies poorly than
//! for one that amplifies well ([`set_context`]).

use std::collections::HashMap;

use super::{Observation, Wells};
use crate::stats::robust::lower_median;

/// Dosage from which a well counts as carrying a sequence. Chosen: a
/// quarter of a copy is half of what an allele that amplifies at half the
/// efficiency of its gene gives, and more than twice what the artifacts
/// measured below [`ARTIFACT_ONLY`](super::artifact_rate::ARTIFACT_ONLY)
/// reach in their upper range.
pub const COPY_LIKE: f64 = 0.25;
/// Typical dosage above which a sequence has more copies than one gene on
/// two chromosomes can hold. Chosen: two copies read 2.0, and 2.8 is
/// nearer to three copies than to two.
pub const MULTI_COPY: f64 = 2.8;
/// Share of the donors from which a sequence counts as not segregating:
/// of the donors that can be told to carry a sequence of the gene or not.
/// Chosen: nine in ten leaves room for a donor or
/// two that lack the gene or failed.
pub const UBIQUITOUS_SHARE: f64 = 0.9;
/// Donors a plate needs before anything is said about segregation: the
/// donors that can be told to carry a sequence of the gene or not. Derived from [`UBIQUITOUS_SHARE`]: ten is the
/// smallest number of donors of which nine in ten is not all of them, so
/// that one donor without a sequence makes a difference.
pub const MIN_PLATE_DONORS: usize = 10;
/// Two ratios to the parent within this factor are the same level.
/// Chosen: the ratio of a recurrent artifact to its parent varies between
/// donors by a factor of about 1.6 (one standard deviation, the default
/// spread of [`recurrence`](super::recurrence)); a factor of three is
/// beyond two such deviations, and still far from the ten-fold and more
/// between a carrier and a donor that only shows the artifact.
const SAME_LEVEL: f64 = 3.0;
/// Parent reads another donor needs for its ratio to be informative.
/// Chosen: with twenty reads of the parent a sequence at a twentieth of
/// it is expected to show one read.
const MIN_PARENT_READS: u64 = 20;
/// Other donors needed before a usual ratio is reported: three is the
/// smallest number in which one odd donor is outvoted.
const MIN_OTHER_DONORS: usize = 3;

/// Whether no other donor of the plate carries the sequence.
pub fn is_private(o: &Observation) -> bool {
    o.evidence.other_carriers == 0
}

/// Whether the plate has donors enough to say that a sequence segregates
/// or does not: `measured` is the number of donors that can be told to
/// carry a sequence or not. The one place where
/// [`MIN_PLATE_DONORS`] is asked.
pub fn segregation_is_told(measured: usize) -> bool {
    measured >= MIN_PLATE_DONORS
}

/// The donors of whom a well says what one copy of some gene gives there:
/// those with a dosage for one of their sequences. Of the others the
/// plate tells nothing. Needs dosage.
pub fn measured_donors(observations: &[Observation], wells: &Wells) -> usize {
    let mut measured = vec![false; wells.donors()];
    for o in observations {
        if o.evidence.dosage.is_some() {
            measured[wells.donor_of(o.well)] = true;
        }
    }
    measured.into_iter().filter(|measured| *measured).count()
}

/// A sequence in one donor: the reads of all the donor's wells, and
/// whether one of the wells holds a copy-like amount of it.
#[derive(Debug, Clone, Copy, Default)]
struct InDonor {
    reads: u64,
    carried: bool,
}

/// Fill in `donors_seen`, `carriers`, `other_carriers`, `recurrent_ratio`,
/// `steady`, `with_parent`, `segregation_told` and `ubiquitous`. Needs
/// dosage and parents. `donors_told` gives, for a gene, the donors of
/// whom a well says what one copy of it gives, whether they show reads of
/// it or none.
pub fn set_context(
    observations: &mut [Observation],
    wells: &Wells,
    donors_told: impl Fn(&str) -> usize,
) {
    // sequence => donor => what the donor holds of it
    let mut seen: HashMap<&str, HashMap<usize, InDonor>> = HashMap::new();
    for o in observations.iter() {
        let held = seen
            .entry(o.sequence.as_str())
            .or_default()
            .entry(wells.donor_of(o.well))
            .or_default();
        held.reads += o.count;
        held.carried |= o.evidence.dosage.is_some_and(|d| d >= COPY_LIKE);
    }
    struct Context {
        donors_seen: usize,
        carriers: usize,
        other_carriers: usize,
        recurrent: Option<f64>,
        steady: Option<f64>,
        with_parent: Option<f64>,
    }
    let mut context = Vec::with_capacity(observations.len());
    for o in observations.iter() {
        let donor = wells.donor_of(o.well);
        let own = &seen[o.sequence.as_str()];
        let carriers = own.values().filter(|held| held.carried).count();
        let other_carriers = carriers - usize::from(own[&donor].carried);
        let (mut recurrent, mut steady, mut with_parent) = (None, None, None);
        if let Some((parent, _)) = o.evidence.parent {
            let of_parent = &seen[observations[parent].sequence.as_str()];
            // Ratio to the parent in every OTHER donor with enough parent reads.
            let ratios: Vec<f64> = of_parent
                .iter()
                .filter(|(d, held)| **d != donor && held.reads >= MIN_PARENT_READS)
                .map(|(d, held)| own.get(d).map_or(0, |x| x.reads) as f64 / held.reads as f64)
                .collect();
            if ratios.len() >= MIN_OTHER_DONORS {
                // A ratio that donors show: the middle one, and of an even
                // number the lower of the two middle ones. Where half of
                // the donors do not show the sequence, that is 0, not a
                // value halfway that no donor has.
                recurrent = Some(lower_median(&ratios));
                let here = o.count as f64 / observations[parent].count as f64;
                let same_level = ratios
                    .iter()
                    .filter(|r| (here / SAME_LEVEL..=here * SAME_LEVEL).contains(*r))
                    .count();
                steady = Some(same_level as f64 / ratios.len() as f64);
            }
            // Of the other donors that carry it, those that hold the parent.
            if other_carriers > 0 {
                let beside_parent = own
                    .iter()
                    .filter(|(d, held)| **d != donor && held.carried)
                    .filter(|(d, _)| {
                        of_parent
                            .get(d)
                            .is_some_and(|held| held.reads >= MIN_PARENT_READS)
                    })
                    .count();
                with_parent = Some(beside_parent as f64 / other_carriers as f64);
            }
        }
        context.push(Context {
            donors_seen: own.len(),
            carriers,
            other_carriers,
            recurrent,
            steady,
            with_parent,
        });
    }
    for (o, context) in observations.iter_mut().zip(context) {
        // A donor whose wells are too shallow to say what a copy of this
        // gene gives is not counted in `carriers`, whatever it holds. It
        // is then not one of the donors either that nearly all carry the
        // sequence: with all donors as the whole, or all donors in whom
        // some other gene is told, a sequence that every donor holds
        // would be "carried by few" where its gene amplifies poorly.
        let of_gene = donors_told(&o.gene);
        let told = segregation_is_told(of_gene);
        // It follows its parent: at the same share of it wherever the
        // parent is, and carried by no donor (one in ten aside) without it.
        let follows_parent = context.steady.is_some_and(|s| s >= UBIQUITOUS_SHARE)
            && context.with_parent.is_none_or(|s| s >= UBIQUITOUS_SHARE);
        let in_nearly_all = context.carriers as f64 >= UBIQUITOUS_SHARE * of_gene as f64;
        o.evidence.donors_seen = context.donors_seen;
        o.evidence.carriers = context.carriers;
        o.evidence.other_carriers = context.other_carriers;
        o.evidence.recurrent_ratio = context.recurrent;
        o.evidence.steady = context.steady;
        o.evidence.with_parent = context.with_parent;
        o.evidence.segregation_told = told;
        o.evidence.ubiquitous = told && (in_nearly_all || follows_parent);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::parents;
    use crate::evidence::testing::observation;

    /// A sequence in a well, at a hundred reads per copy.
    fn held(well: usize, sequence: &str, count: u64) -> Observation {
        let mut o = observation(well, "A", sequence, count);
        o.evidence.dosage = Some(count as f64 / 100.0);
        o
    }

    fn assessed(mut observations: Vec<Observation>, wells: &Wells) -> Vec<Observation> {
        parents::assign(&mut observations);
        let told = measured_donors(&observations, wells);
        set_context(&mut observations, wells, |_| told);
        observations
    }

    fn find<'a>(observations: &'a [Observation], well: usize, sequence: &str) -> &'a Observation {
        observations
            .iter()
            .find(|o| o.well == well && o.sequence == sequence)
            .unwrap()
    }

    /// Ten donors all carry the parent (100 reads, dosage 1). `hotspot`
    /// follows it at 5 % everywhere; `allele` is carried by two donors only.
    fn plate() -> Vec<Observation> {
        plate_of(10)
    }

    fn plate_of(donors: usize) -> Vec<Observation> {
        let mut observations = Vec::new();
        for donor in 0..donors {
            observations.push(held(donor, "AAAAAAAA", 100));
            observations.push(held(donor, "AAAAAAAC", 5));
            if donor < 2 {
                observations.push(held(donor, "AAAAAAAG", 90));
            }
        }
        assessed(observations, &Wells::one_per_donor(donors))
    }

    #[test]
    fn a_handful_of_donors_says_nothing_about_segregation() {
        // The parent is in all five donors, as it would be in any five.
        let observations = plate_of(5);
        assert_eq!(observations[0].evidence.carriers, 5);
        assert!(observations.iter().all(|o| !o.evidence.ubiquitous));
    }

    /// A donor whose wells are too shallow to say what a copy gives is
    /// not counted as a carrier, so it is not one of the donors either
    /// that nearly all carry a sequence. (It was: an allele that every
    /// donor holds counted as carried by 24 of 27, and segregated.)
    #[test]
    fn donors_that_cannot_be_told_are_not_among_those_that_nearly_all_carry_it() {
        let wells = Wells::one_per_donor(27);
        let mut observations: Vec<Observation> =
            (0..27).map(|well| held(well, "AAAAAAAA", 100)).collect();
        // Three shallow wells: a dozen reads, and no unit to count them in.
        for o in observations.iter_mut().skip(24) {
            o.count = 12;
            o.evidence.dosage = None;
        }
        // An allele that four of the donors carry beside it.
        observations.extend((0..4).map(|well| held(well, "CCCCGGGG", 100)));
        let observations = assessed(observations, &wells);
        assert_eq!(measured_donors(&observations, &wells), 24);
        let everywhere = find(&observations, 0, "AAAAAAAA");
        assert_eq!(everywhere.evidence.donors_seen, 27);
        assert_eq!(everywhere.evidence.carriers, 24);
        assert!(everywhere.evidence.ubiquitous);
        let rare = find(&observations, 0, "CCCCGGGG");
        assert_eq!(rare.evidence.carriers, 4);
        assert!(!rare.evidence.ubiquitous);

        // Nine donors that can be told say nothing, as nine donors do.
        let wells = Wells::one_per_donor(12);
        let mut few: Vec<Observation> = (0..12).map(|well| held(well, "AAAAAAAA", 100)).collect();
        for o in few.iter_mut().skip(9) {
            o.evidence.dosage = None;
        }
        let few = assessed(few, &wells);
        assert_eq!(measured_donors(&few, &wells), 9);
        assert!(few.iter().all(|o| !o.evidence.ubiquitous));
    }

    /// Of a gene that amplifies poorly fewer donors can be told. (All
    /// donors in whom any gene can be told were taken for the whole: an
    /// allele that every donor holds counted as carried by 14 of 20.)
    #[test]
    fn the_donors_are_those_in_whom_the_gene_of_the_sequence_can_be_told() {
        let wells = Wells::one_per_donor(20);
        let mut observations: Vec<Observation> =
            (0..20).map(|well| held(well, "AAAAAAAA", 100)).collect();
        for well in 0..20 {
            let mut weak = held(well, "CCCCGGGG", 13);
            weak.gene = "W".to_string();
            weak.evidence.dosage = (well < 14).then_some(2.0);
            observations.push(weak);
        }
        parents::assign(&mut observations);
        set_context(
            &mut observations,
            &wells,
            |gene| {
                if gene == "W" {
                    14
                } else {
                    20
                }
            },
        );
        let weak = find(&observations, 0, "CCCCGGGG");
        assert_eq!(weak.evidence.carriers, 14);
        assert!(weak.evidence.segregation_told && weak.evidence.ubiquitous);
        assert!(find(&observations, 0, "AAAAAAAA").evidence.ubiquitous);
    }

    #[test]
    fn recurrent_artifact_follows_its_parent_everywhere() {
        let observations = plate();
        let hotspot = find(&observations, 0, "AAAAAAAC");
        assert_eq!(hotspot.evidence.recurrent_ratio, Some(0.05));
        assert_eq!(hotspot.evidence.carriers, 0);
        assert_eq!(hotspot.evidence.donors_seen, 10);
        // The same 5 % of the parent in every other donor: it does not
        // segregate, although no donor carries a copy of it.
        assert_eq!(hotspot.evidence.steady, Some(1.0));
        assert_eq!(hotspot.evidence.with_parent, None);
        assert!(hotspot.evidence.ubiquitous);
        // The parent itself is carried by every donor.
        assert!(observations[0].evidence.ubiquitous);
    }

    #[test]
    fn real_allele_is_carried_by_some_donors_and_absent_from_the_others() {
        let observations = plate();
        let allele = find(&observations, 0, "AAAAAAAG");
        assert_eq!(allele.evidence.carriers, 2);
        assert_eq!(allele.evidence.other_carriers, 1);
        assert_eq!(allele.evidence.donors_seen, 2);
        // In most of the other donors with the parent it is not there at all.
        assert_eq!(allele.evidence.recurrent_ratio, Some(0.0));
        // One of the nine other donors holds it at the same level.
        assert_eq!(allele.evidence.steady, Some(1.0 / 9.0));
        assert!(!allele.evidence.ubiquitous);
        assert!(!is_private(allele));
    }

    #[test]
    fn two_wells_of_one_donor_are_one_donor() {
        // Twelve wells, eleven donors: the first donor sits in wells 0 and
        // 1 and is the only one with the allele.
        let mut observations = Vec::new();
        for well in 0..12 {
            observations.push(held(well, "AAAAAAAA", 100));
            if well < 2 {
                observations.push(held(well, "AAAAAAAG", 90));
            }
        }
        let keys: Vec<(String, String)> = (0..12)
            .map(|well| (well.to_string(), format!("D{}", well.max(1))))
            .collect();
        let wells = Wells::of(&keys);
        assert_eq!((wells.len(), wells.donors()), (12, 11));
        let observations = assessed(observations, &wells);
        for well in 0..2 {
            let allele = find(&observations, well, "AAAAAAAG");
            assert_eq!(allele.evidence.donors_seen, 1);
            assert_eq!(allele.evidence.carriers, 1);
            assert_eq!(allele.evidence.other_carriers, 0);
            assert!(is_private(allele));
            // The other well of the donor is not another donor: the ten
            // other donors hold the parent without it.
            assert_eq!(allele.evidence.steady, Some(0.0));
            assert!(!allele.evidence.ubiquitous);
        }
        // The parent is carried by all eleven donors, not by twelve.
        let parent = find(&observations, 5, "AAAAAAAA");
        assert_eq!(
            (parent.evidence.donors_seen, parent.evidence.carriers),
            (11, 11)
        );
        assert!(parent.evidence.ubiquitous);
        // Counted as wells the same plate has two carriers.
        let as_wells = assessed(
            observations
                .iter()
                .map(|o| held(o.well, &o.sequence, o.count))
                .collect(),
            &Wells::one_per_donor(12),
        );
        assert_eq!(find(&as_wells, 0, "AAAAAAAG").evidence.carriers, 2);
    }

    #[test]
    fn the_reads_of_a_donor_are_those_of_all_its_wells() {
        // Donor 0 sits in wells 0 and 1. Its ratio to the parent, as the
        // other donors see it, is that of both wells together.
        let mut observations = vec![
            held(0, "AAAAAAAA", 100),
            held(0, "AAAAAAAC", 30),
            held(1, "AAAAAAAA", 300),
            held(1, "AAAAAAAC", 10),
        ];
        for well in 2..12 {
            observations.push(held(well, "AAAAAAAA", 100));
            observations.push(held(well, "AAAAAAAC", 10));
        }
        let keys: Vec<(String, String)> = (0..12)
            .map(|well| (well.to_string(), format!("D{}", well.max(1))))
            .collect();
        let observations = assessed(observations, &Wells::of(&keys));
        // From well 2: ten other donors, nine at 0.1 and donor 0 at 40 / 400.
        let other = find(&observations, 2, "AAAAAAAC");
        assert_eq!(other.evidence.recurrent_ratio, Some(0.1));
        assert_eq!(other.evidence.steady, Some(1.0));
        // From well 0: the ten donors of the other wells, not its own well 1.
        let own = find(&observations, 0, "AAAAAAAC");
        assert_eq!(own.evidence.recurrent_ratio, Some(0.1));
        assert_eq!(own.evidence.steady, Some(1.0));
        assert_eq!(own.evidence.donors_seen, 11);
    }

    /// Eight other donors hold the parent; `with_it` of them show the
    /// sequence too, at 60 reads to the parent's 100.
    fn usual_ratio_with(with_it: usize) -> Option<f64> {
        let mut observations = vec![held(0, "AAAAAAAA", 100), held(0, "AAAAAAAC", 60)];
        for donor in 1..9 {
            observations.push(held(donor, "AAAAAAAA", 100));
            if donor <= with_it {
                observations.push(held(donor, "AAAAAAAC", 60));
            }
        }
        let observations = assessed(observations, &Wells::one_per_donor(9));
        find(&observations, 0, "AAAAAAAC").evidence.recurrent_ratio
    }

    #[test]
    fn the_usual_ratio_is_one_that_most_of_the_other_donors_reach() {
        // Three and four of eight are not most of them: most donors do
        // not show the sequence, and the usual ratio is 0. (With four of
        // eight it was 0.3, the mean of 0 and 0.6: a ratio no donor has.)
        assert_eq!(usual_ratio_with(3), Some(0.0));
        assert_eq!(usual_ratio_with(4), Some(0.0));
        // Five of eight are.
        assert_eq!(usual_ratio_with(5), Some(0.6));
        assert_eq!(usual_ratio_with(8), Some(0.6));
    }

    #[test]
    fn what_follows_its_parent_is_said_of_as_many_donors_as_what_is_in_nearly_all() {
        // Ten donors: the artifact that follows its parent does not
        // segregate. The same plate with only nine donors that can be
        // told says nothing, for it as for the parent.
        let ten = plate_of(10);
        assert!(find(&ten, 0, "AAAAAAAC").evidence.ubiquitous);
        let mut eleven: Vec<Observation> = plate_of(11);
        for o in eleven.iter_mut().filter(|o| o.well >= 9) {
            o.evidence.dosage = None;
        }
        let wells = Wells::one_per_donor(11);
        let told = measured_donors(&eleven, &wells);
        assert_eq!(told, 9);
        set_context(&mut eleven, &wells, |_| told);
        assert_eq!(find(&eleven, 0, "AAAAAAAC").evidence.steady, Some(1.0));
        assert!(eleven.iter().all(|o| !o.evidence.ubiquitous));
        assert!(segregation_is_told(10) && !segregation_is_told(9));
    }

    const A: &str = "AAAAAAAAAAAA";
    /// A rare allele, three bases from A.
    const B: &str = "ACCCAAAAAAAA";
    /// One base from B.
    const C: &str = "ACCCAAAAAAAT";

    /// Twenty-four donors. Four hold the rare allele B and `beside_b`;
    /// the others hold A alone, or, every second of them, A and
    /// `elsewhere`.
    fn rare_parent(beside_b: &[(&str, u64)], elsewhere: Option<(&str, u64)>) -> Vec<Observation> {
        let mut observations = Vec::new();
        for donor in 0..24 {
            if donor < 4 {
                observations.push(held(donor, B, 110));
                observations.extend(beside_b.iter().map(|(s, count)| held(donor, s, *count)));
            } else if let Some((sequence, count)) = elsewhere.filter(|_| donor % 2 == 0) {
                observations.push(held(donor, A, 110));
                observations.push(held(donor, sequence, count));
            } else {
                observations.push(held(donor, A, 200));
            }
        }
        assessed(observations, &Wells::one_per_donor(24))
    }

    #[test]
    fn a_sequence_that_goes_with_a_rare_allele_and_nowhere_else_does_not_segregate() {
        // C is in every donor of B at half the reads of B and in no other
        // donor: an artifact of B, or a second copy beside it, but
        // nothing that segregates on its own. Being in four donors of
        // twenty-four does not make it segregate.
        let observations = rare_parent(&[(A, 100), (C, 55)], None);
        let c = find(&observations, 0, C);
        assert_eq!(c.evidence.parent.map(|(_, distance)| distance), Some(1));
        assert_eq!((c.evidence.donors_seen, c.evidence.carriers), (4, 4));
        assert_eq!(c.evidence.steady, Some(1.0));
        assert_eq!(c.evidence.with_parent, Some(1.0));
        assert!(c.evidence.ubiquitous);
        // B itself segregates: it is in four donors of twenty-four, and
        // in none of them at a steady share of something else.
        assert!(!find(&observations, 0, B).evidence.ubiquitous);
    }

    #[test]
    fn an_allele_carried_without_its_parent_segregates() {
        // The four donors of B hold C beside it, and ten donors hold C
        // without B. That every donor of B holds C at the same share of B
        // does not make C follow B.
        let observations = rare_parent(&[(C, 100)], Some((C, 100)));
        let c = find(&observations, 0, C);
        assert_eq!(c.evidence.carriers, 14);
        assert_eq!(c.evidence.steady, Some(1.0));
        assert_eq!(c.evidence.with_parent, Some(3.0 / 13.0));
        assert!(!c.evidence.ubiquitous);
    }
}
