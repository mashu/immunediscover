//! Made-up pairs counted as a run counts them, and what was counted read
//! back from the tables.

use super::summary::{bases_in, quantile_in, OfRead, Summary, SAMPLED_PAIRS};
use super::tables::HIGHEST_MIN_QUALITY;
use crate::frame::Frame;
use crate::pairs::merge::complement;
use crate::pairs::quality::{self, Qualities};
use crate::pairs::{Merger, Settings};

/// 120 bases without repeats of note.
const FRAGMENT: &[u8] = b"GATTACAGGCTTACCGGATCAAGTCCGATAGCTTAGGCATCGATTGCAAGGCTTAACGGTACCATGGCATTCGGAACTTGACCGTAGGCTAACGTTAGCCGATACGGTCAATGCCTAGGA";

/// A pair of reads over [`FRAGMENT`]: the forward read covers bases
/// 1 to 80 at quality 40, the reverse read 41 to 120 at quality 20.
/// The reverse read is wrong at the given bases (counted from 1),
/// each with its quality. Returns the reads as a sequencer writes
/// them.
fn pair(wrong: &[(usize, u8)]) -> [Vec<u8>; 4] {
    let mut turned = FRAGMENT[40..].to_vec();
    let mut turned_quality = [quality::OFFSET + 20; 80];
    for (base, quality) in wrong {
        let at = base - 41;
        turned[at] = if turned[at] == b'A' { b'C' } else { b'A' };
        turned_quality[at] = quality::OFFSET + quality;
    }
    [
        FRAGMENT[..80].to_vec(),
        vec![quality::OFFSET + 40; 80],
        turned.iter().rev().map(|base| complement(*base)).collect(),
        turned_quality.iter().rev().copied().collect(),
    ]
}

/// The pairs are counted by the number of bases on which their reads
/// differ, and ten of every number are kept with their reads: the
/// same ten in whatever order the pairs come.
#[test]
fn pairs_are_sampled_by_their_number_of_differences() {
    // With a number of differing bases beside the share.
    let settings = Settings {
        max_differences: Some(5),
        ..Settings::default()
    };
    let merger = Merger::new(&settings);
    // Twenty-five pairs that differ at two bases, three that agree
    // everywhere, and two that differ at six: too many to merge.
    let two = pair(&[(51, 7), (61, 30)]);
    let none = pair(&[]);
    let six = pair(&[(51, 7), (55, 7), (61, 30), (70, 7), (75, 7), (79, 7)]);
    let mut pairs: Vec<(String, &[Vec<u8>; 4])> = (0..25)
        .map(|number| (format!("two{number}"), &two))
        .collect();
    pairs.extend((0..3).map(|number| (format!("none{number}"), &none)));
    pairs.extend((0..2).map(|number| (format!("six{number}"), &six)));
    let summary_of = |pairs: &[(String, &[Vec<u8>; 4])]| {
        let mut summary = Summary::default();
        for (name, [forward, forward_quality, reverse, reverse_quality]) in pairs {
            let report = merger
                .clone()
                .merge(forward, forward_quality, reverse, reverse_quality);
            summary.add(&report);
            summary.add_by_differences(
                name,
                &report,
                &settings,
                merger.qualities(),
                (forward, forward_quality),
                (reverse, reverse_quality),
            );
        }
        summary
    };
    let summary = summary_of(&pairs);
    assert_eq!(summary.by_differences[0], (3, 0));
    assert_eq!(summary.by_differences[2], (25, 0));
    assert_eq!(summary.by_differences[6], (0, 2));
    let table = summary.differences_table().unwrap();
    let cell = |table: &Frame, name: &str, row: usize| table.column(name).unwrap().get(row).text();
    assert_eq!(table.nrows(), 3);
    assert_eq!(cell(&table, "differences", 2), "6");
    assert_eq!(cell(&table, "merged", 1), "25");
    assert_eq!(cell(&table, "not_merged_for_differences", 2), "2");

    // The merged pairs by the lowest quality of their merged read:
    // 20 where the reads agree everywhere (the bases only the
    // reverse read has), less where a difference stays unsure. A
    // pair that is left out for its differences has no merged read.
    assert_eq!(summary.by_lowest_quality[20], 3);
    assert_eq!(summary.by_lowest_quality.iter().sum::<usize>(), 28);
    let lowest = summary.lowest_qualities_table().unwrap();
    assert_eq!(lowest.nrows(), HIGHEST_MIN_QUALITY + 1);
    assert_eq!(cell(&lowest, "pairs", 0), "28");
    assert_eq!(cell(&lowest, "pairs", 20), "3");
    assert_eq!(cell(&lowest, "pairs", 21), "0");

    // Ten of the twenty-five, all of the others.
    let sampled = summary.sampled_table().unwrap();
    assert_eq!(sampled.nrows(), 3 + SAMPLED_PAIRS + 2);
    let names = |table: &Frame| -> Vec<String> {
        (0..table.nrows())
            .map(|row| cell(table, "read", row))
            .collect()
    };
    // The same pairs are kept when they come the other way round.
    pairs.reverse();
    let turned_round = summary_of(&pairs).sampled_table().unwrap();
    assert_eq!(names(&sampled), names(&turned_round));
    // The sample is not the first ten.
    let kept: Vec<String> = names(&sampled)
        .into_iter()
        .filter(|name| name.starts_with("two"))
        .collect();
    assert_eq!(kept.len(), SAMPLED_PAIRS);
    assert!(kept
        .iter()
        .any(|name| name[3..].parse::<usize>().unwrap() >= 10));

    // A row has the two reads as they lie on each other, the
    // reverse read turned around, and what they merge to.
    let row = 3;
    assert_eq!(cell(&sampled, "differences", row), "2");
    assert_eq!(cell(&sampled, "outcome", row), "merged");
    assert_eq!(cell(&sampled, "left_out_because", row), "");
    assert_eq!(cell(&sampled, "overlap", row), "40");
    assert_eq!(cell(&sampled, "forward_overlap_start", row), "41");
    assert_eq!(cell(&sampled, "reverse_overlap_start", row), "1");
    let text = |bytes: &[u8]| String::from_utf8(bytes.to_vec()).unwrap();
    assert_eq!(cell(&sampled, "forward_bases", row), text(&FRAGMENT[..80]));
    let reverse = cell(&sampled, "reverse_bases", row);
    assert_eq!(reverse.len(), 80);
    let differing: Vec<usize> = reverse
        .bytes()
        .zip(&FRAGMENT[40..])
        .enumerate()
        .filter(|(_, (got, wanted))| got != *wanted)
        .map(|(at, _)| at + 41)
        .collect();
    assert_eq!(differing, [51, 61]);
    // The forward base is the surer at both: the merged read is the
    // fragment.
    assert_eq!(cell(&sampled, "merged_bases", row), text(FRAGMENT));
    let numbers = |name: &str| -> Vec<u8> {
        cell(&sampled, name, row)
            .split(' ')
            .map(|number| number.parse().unwrap())
            .collect()
    };
    assert_eq!(numbers("forward_qualities"), [40; 80]);
    let reverse_qualities = numbers("reverse_qualities");
    assert_eq!(
        (
            reverse_qualities[0],
            reverse_qualities[10],
            reverse_qualities[20]
        ),
        (20, 7, 30)
    );
    let merged = numbers("merged_qualities");
    assert_eq!(merged.len(), 120);
    // One read alone, both agreeing, a settled and an unsure base.
    assert_eq!((merged[0], merged[119]), (40, 20));
    assert!(merged[45] > 40 && merged[50] >= 20 && merged[60] < 20);

    // A pair that is left out still shows what it would merge to.
    let last = sampled.nrows() - 1;
    assert_eq!(cell(&sampled, "differences", last), "6");
    assert_eq!(cell(&sampled, "outcome", last), "reads differ too much");
    // Which of the two limits leaves it out: six of forty bases
    // differ, one more than allowed and too large a share.
    assert_eq!(
        cell(&sampled, "left_out_because", last),
        "The reads differ at 6 bases of the overlap, and at most 5 are allowed. They agree on 85.0 % of it, and at least 90 % is asked for."
    );
    assert_eq!(cell(&sampled, "merged_bases", last), text(FRAGMENT));
}

/// The two reads of a pair are counted at the places of the merged
/// read, the reverse read turned around, and the bases on which they
/// differ with the qualities of both.
#[test]
fn the_two_reads_are_counted_by_their_own_cycle() {
    // The forward read covers bases 1 to 80 at quality 40; the
    // reverse read covers 41 to 120 at quality 20, with base 51 read
    // wrongly at quality 7 and base 61 at quality 30.
    let forward = FRAGMENT[..80].to_vec();
    let forward_quality = vec![quality::OFFSET + 40; 80];
    let mut turned = FRAGMENT[40..].to_vec();
    let mut turned_quality = [quality::OFFSET + 20; 80];
    for (place, quality) in [(50, 7), (60, 30)] {
        turned[place - 40] = if turned[place - 40] == b'A' {
            b'C'
        } else {
            b'A'
        };
        turned_quality[place - 40] = quality::OFFSET + quality;
    }
    let reverse: Vec<u8> = turned.iter().rev().map(|base| complement(*base)).collect();
    let reverse_quality: Vec<u8> = turned_quality.iter().rev().copied().collect();

    let settings = Settings::default();
    let mut summary = Summary::default();
    for _ in 0..3 {
        let report =
            Merger::new(&settings).merge(&forward, &forward_quality, &reverse, &reverse_quality);
        let placed = report.placed.expect("the reads overlap");
        assert_eq!(
            (
                placed.forward_start,
                placed.reverse_start,
                placed.overlap,
                placed.differences
            ),
            (40, 0, 40, 2)
        );
        summary.add(&report);
        summary.add_reads(
            &placed,
            &Qualities::new(settings.max_quality),
            (&forward, &forward_quality),
            (&reverse, &reverse_quality),
        );
    }
    // Both reads have eighty bases: eighty cycles.
    assert_eq!(summary.by_cycle.len(), 80);
    let counted = |of: &OfRead| -> (usize, usize, usize, usize) {
        (
            bases_in(&of.qualities),
            quantile_in(&of.qualities, 0.5),
            of.read_twice,
            of.differing,
        )
    };
    // The forward read is in the overlap from its cycle 41 on.
    assert_eq!(counted(&summary.by_cycle[0].forward), (3, 40, 0, 0));
    assert_eq!(counted(&summary.by_cycle[39].forward), (3, 40, 0, 0));
    assert_eq!(counted(&summary.by_cycle[40].forward), (3, 40, 3, 0));
    assert_eq!(counted(&summary.by_cycle[79].forward), (3, 40, 3, 0));
    // The reverse read covers bases 41 to 120 from its end: base 120
    // is its cycle 1, and it is in the overlap from its cycle 41 on.
    assert_eq!(counted(&summary.by_cycle[0].reverse), (3, 20, 0, 0));
    assert_eq!(counted(&summary.by_cycle[39].reverse), (3, 20, 0, 0));
    assert_eq!(counted(&summary.by_cycle[40].reverse), (3, 20, 3, 0));
    // Where the reads differ. Base 51 is cycle 51 of the forward
    // read and cycle 70 of the reverse read. The forward base is far
    // surer (40 against 7): it is kept, and the reverse read lost.
    let first = &summary.by_cycle[50].forward;
    assert_eq!(counted(first), (3, 40, 3, 3));
    assert_eq!(
        (first.kept, first.lost, first.differing_quality),
        (3, 0, 120)
    );
    let its_mate = &summary.by_cycle[69].reverse;
    assert_eq!(counted(its_mate), (3, 7, 3, 3));
    assert_eq!(
        (its_mate.kept, its_mate.lost, its_mate.differing_quality),
        (0, 3, 21)
    );
    // Base 61 is cycle 61 and cycle 60. The reverse base is nearly
    // as sure (30): the kept base stays unsure, for both reads.
    let second = &summary.by_cycle[60].forward;
    assert_eq!((second.differing, second.kept, second.lost), (3, 0, 0));
    let its_mate = &summary.by_cycle[59].reverse;
    assert_eq!(
        (its_mate.differing, its_mate.kept, its_mate.lost),
        (3, 0, 0)
    );
    assert_eq!(its_mate.differing_quality, 90);

    // As a table: nothing where there is nothing to take a mean of.
    let table = summary.reads_table().unwrap();
    let cell = |name: &str, row: usize| {
        let cell = table.column(name).unwrap().get(row);
        if cell.is_missing() {
            String::new()
        } else {
            cell.text()
        }
    };
    assert_eq!(cell("read_position", 50), "51");
    assert_eq!(cell("forward_quality_mean", 50), "40.0");
    assert_eq!(cell("forward_quality_p90", 0), "40");
    assert_eq!(cell("forward_differing_kept", 50), "3");
    assert_eq!(cell("forward_differing_quality_mean", 50), "40.0");
    assert_eq!(cell("forward_differing_quality_mean", 49), "");
    assert_eq!(cell("reverse_quality_median", 69), "7");
    assert_eq!(cell("reverse_differing_lost", 69), "3");
    assert_eq!(cell("reverse_differing_quality_mean", 69), "7.0");
    assert_eq!(cell("reverse_differing_kept", 59), "0");
    assert_eq!(cell("reverse_read_twice", 39), "0");
    assert_eq!(cell("reverse_read_twice", 40), "3");

    // The three pairs overlap by forty bases.
    let overlaps = summary.overlaps_table().unwrap();
    assert_eq!(overlaps.nrows(), 1);
    let of = |name: &str| overlaps.column(name).unwrap().get(0).text();
    assert_eq!(
        (of("overlap"), of("merged")),
        ("40".to_string(), "3".to_string())
    );

    // Two differences in forty bases: 95 % of the overlap agrees.
    assert_eq!(summary.by_identity.len(), 51);
    assert_eq!(summary.by_identity[..7], [0, 0, 0, 0, 0, 3, 3]);
    assert!(summary.by_identity[5..].iter().all(|pairs| *pairs == 3));
    let identities = summary.identities_table().unwrap();
    assert_eq!(identities.column("pairs").unwrap().get(5).text(), "3");
    assert_eq!(identities.column("share").unwrap().get(0).text(), "0.0");
}

/// A base that one read has not read is no base on which the reads
/// differ, in the table of the two reads as in the merged read.
#[test]
fn a_base_that_was_not_read_is_not_counted_as_differing() {
    let [forward, forward_quality, mut reverse, reverse_quality] = pair(&[(51, 7)]);
    // Base 61 of the fragment is base 59 of the reverse read as it
    // was read (its cycle 60).
    reverse[59] = b'N';
    let settings = Settings::default();
    let report =
        Merger::new(&settings).merge(&forward, &forward_quality, &reverse, &reverse_quality);
    let placed = report.placed.expect("the reads overlap");
    assert_eq!(
        (placed.overlap, placed.compared, placed.differences),
        (40, 39, 1)
    );
    let mut summary = Summary::default();
    summary.add(&report);
    summary.add_reads(
        &placed,
        &Qualities::new(settings.max_quality),
        (&forward, &forward_quality),
        (&reverse, &reverse_quality),
    );
    // Read twice, and differing at base 51 alone.
    assert_eq!(summary.by_cycle[60].forward.read_twice, 1);
    assert_eq!(summary.by_cycle[60].forward.differing, 0);
    assert_eq!(summary.by_cycle[59].reverse.differing, 0);
    assert_eq!(summary.by_cycle[50].forward.differing, 1);
    assert_eq!(summary.by_cycle[69].reverse.differing, 1);
    let differing: usize = summary
        .by_cycle
        .iter()
        .map(|at| at.forward.differing + at.reverse.differing)
        .sum();
    assert_eq!(differing, 2);
    // 38 of the 39 bases that both reads have read agree: 97 %.
    assert_eq!(summary.by_identity[..5], [0, 0, 0, 1, 1]);
}
