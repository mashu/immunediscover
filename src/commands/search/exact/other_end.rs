//! Alleles that were found where the gene ends at another base.
//!
//! A donor can have an allele that the database lacks and that is one of
//! the database with a base or more added at the end of the gene. The one
//! of the database then lies unchanged in every read of the donor, and is
//! counted, though the donor does not have it. The same happens with an
//! allele that has lost a base there, where the first base of the
//! recombination signal happens to be the lost one. Among the alleles of
//! the database there is nothing to decide by ([`super::beside`]), but the
//! signal shows it: it stands next to a gene, and here some bases farther
//! out, or farther in.
//!
//! Nothing is taken away: the entry of the database may as well be cut at
//! another base. The alleles are named, and what stands beside them is in
//! the table.

use std::collections::{BTreeMap, BTreeSet};

use super::beside::NEEDED;
use super::flanks::{Layout, Side, HEPTAMER_BASES};
use super::rows::CountRow;
use super::signal::{HEPTAMER_AFTER, HEPTAMER_BEFORE};
use crate::commands::search::some_of;
use crate::distance::agree;
use crate::logging::counted;
use crate::seq::GeneType;

/// Bases by which a sequence can be longer or shorter to be recognised.
/// Chosen: the more places are looked at, the more often a heptamer lies
/// at one of them by chance.
const BASES_APART: usize = 6;
/// Bases of the seven that agree with the usual heptamer where there is one
/// that no other donor shows, those that are needed among them. Chosen: 346
/// of the 361 heptamers beside human genes have as many, and seven bases
/// taken by chance are taken for one once in 250 times.
const AGREEING: usize = 5;
/// Bases of a heptamer that must be seen, where not all of it is reported.
const SEEN: usize = 4;

/// Where the signal stands, seen from the end of the allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Signal {
    /// So many bases lie between the allele and its signal.
    FartherOut(usize),
    /// So many bases of the allele belong to its signal.
    FartherIn(usize),
}

/// An allele whose signal does not stand next to it.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct OtherEnd<'a> {
    allele: &'a str,
    side: Side,
    signal: Signal,
}

impl OtherEnd<'_> {
    /// `IGHD6-6*01 in 2 donors (1 base farther out, before the allele)`.
    fn in_words(&self, donors: usize) -> String {
        let (bases, whereto) = match self.signal {
            Signal::FartherOut(bases) => (bases, "out"),
            Signal::FartherIn(bases) => (bases, "in"),
        };
        format!(
            "{} in {} ({} farther {whereto}, {} the allele)",
            self.allele,
            counted(donors, "donor", "donors"),
            counted(bases, "base", "bases"),
            self.side.as_str(),
        )
    }
}

/// `bases` read from the gene outwards on a side: as they stand after it,
/// turned round before it.
fn outwards(bases: &str, side: Side) -> String {
    match side {
        Side::After => bases.to_string(),
        Side::Before => bases.chars().rev().collect(),
    }
}

/// Where the signal of an allele stands, if not next to it. `allele` and
/// `flank`, what was read beside it, are given from the gene outwards, as
/// are the usual heptamer and those that reads of the gene `shown`
/// elsewhere.
fn elsewhere(allele: &str, flank: &str, usual: &str, shown: &BTreeSet<&str>) -> Option<Signal> {
    let needed = usual.get(..NEEDED)?;
    if flank.len() < NEEDED || flank.starts_with(needed) {
        return None;
    }
    let is_heptamer = |there: &str| {
        // As many bases agree as of a whole heptamer, or all that are seen.
        let pairs = there.bytes().zip(usual.bytes());
        let agreeing = pairs.filter(|&(a, b)| agree(a, b)).count();
        there.len() >= SEEN
            && (there.starts_with(needed) && agreeing >= AGREEING.min(there.len())
                || shown.iter().any(|heptamer| heptamer.starts_with(there)))
    };
    let bases = |of: &str, from: usize, length: usize| -> String {
        of.chars().skip(from).take(length).collect()
    };
    (1..=BASES_APART).find_map(|apart| {
        let out = bases(flank, apart, HEPTAMER_BASES);
        let inside = allele.len().checked_sub(apart)?;
        let of_both = bases(allele, inside, apart) + &bases(flank, 0, HEPTAMER_BASES - apart);
        if is_heptamer(&out) {
            Some(Signal::FartherOut(apart))
        } else if is_heptamer(&of_both) {
            Some(Signal::FartherIn(apart))
        } else {
            None
        }
    })
}

/// The alleles whose signal does not stand next to them, each with the
/// donors in whom it does not.
fn other_ends<'a>(
    rows: &'a [CountRow],
    layout: &Layout,
    gene: GeneType,
) -> BTreeMap<OtherEnd<'a>, BTreeSet<&'a str>> {
    // Of the versions of an allele in a donor, the one with most reads.
    let mut best: BTreeMap<(&str, &str), &CountRow> = BTreeMap::new();
    for row in rows {
        let of_allele = best.entry((&row.donor, &row.allele)).or_insert(row);
        if row.full_count > of_allele.full_count {
            *of_allele = row;
        }
    }
    let mut found: BTreeMap<OtherEnd, BTreeSet<&str>> = BTreeMap::new();
    for &side in Side::with_signal(gene) {
        let usual = match side {
            Side::Before => outwards(HEPTAMER_BEFORE, side),
            Side::After => outwards(HEPTAMER_AFTER, side),
        };
        let flanks: Vec<(&CountRow, String)> = (best.values())
            .map(|&row| (row, layout.outwards(&row.parts, side)))
            .collect();
        let mut shown: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
        for (row, flank) in &flanks {
            if let Some(heptamer) = flank.get(..HEPTAMER_BASES) {
                if heptamer.starts_with(&usual[..NEEDED]) {
                    shown.entry(&row.gene).or_default().insert(heptamer);
                }
            }
        }
        let none = BTreeSet::new();
        for (row, flank) in &flanks {
            let shown = shown.get(row.gene.as_str()).unwrap_or(&none);
            let allele = outwards(&row.sequence, side);
            if let Some(signal) = elsewhere(&allele, flank, &usual, shown) {
                let end = OtherEnd {
                    allele: &row.allele,
                    side,
                    signal,
                };
                found.entry(end).or_default().insert(&row.donor);
            }
        }
    }
    found
}

/// What is said of alleles whose signal does not stand next to them;
/// `None` where there are none.
pub(super) fn message(rows: &[CountRow], layout: &Layout, gene: GeneType) -> Option<String> {
    let found = other_ends(rows, layout, gene);
    if found.is_empty() {
        return None;
    }
    let alleles: BTreeSet<&str> = found.keys().map(|end| end.allele).collect();
    Some(format!(
        "{} counted in donors who may not have {}: the recombination signal, which stands next to a gene, does not stand next to the allele there: {}. Such a donor has a longer or a shorter allele that the database lacks, or the entry of the database is cut at another base. `discover alleles` reports the sequence that the donor has; once it is in the database, whether one donor has it or several, the reads are counted for it",
        if alleles.len() == 1 {
            "1 allele is".to_string()
        } else {
            format!("{} are", counted(alleles.len(), "allele", "alleles"))
        },
        if alleles.len() == 1 { "it" } else { "them" },
        some_of(found.iter().map(|(end, donors)| end.in_words(donors.len()))),
    ))
}

#[cfg(test)]
mod tests {
    use super::super::flanks::{FlankMode, GeneSides, RssElement, Spacer, Spacers};
    use super::super::rows::{Shown, Version};
    use super::*;

    /// The rows of donors with one allele each: the donor, the allele and
    /// its bases, and what stands before and after it in the reads.
    fn rows(
        layout: &Layout,
        donors: &[(&str, &str, &str, &str, &str)],
        sides: &GeneSides,
    ) -> Vec<CountRow> {
        (donors.iter())
            .map(|(donor, allele, before, bases, after)| {
                let read = format!("{before}{bases}{after}");
                let (start, end) = (before.len(), before.len() + bases.len());
                let shown = Shown {
                    well: donor.to_string(),
                    donor: donor.to_string(),
                    allele: allele.to_string(),
                    parts: layout.cut(&read, start, end, sides),
                };
                let version = Version {
                    shown,
                    full_count: 100,
                    read_errors: None,
                };
                CountRow::of(version, layout.sequence_at())
            })
            .collect()
    }

    fn twelve() -> GeneSides {
        GeneSides {
            spacers: Spacers {
                before: Some(Spacer::Twelve),
                after: Some(Spacer::Twelve),
            },
            bases: (0, 0),
        }
    }

    fn found(rows: &[CountRow], layout: &Layout, gene: GeneType) -> Vec<(String, Side, Signal)> {
        other_ends(rows, layout, gene)
            .into_keys()
            .map(|end| (end.allele.to_string(), end.side, end.signal))
            .collect()
    }

    const D6: &str = "GAGTATAGCAGCTCGTCC";
    const BEFORE: &str = "AGTTTCTGAAGGTGTCTGTGTCACAGTG";
    const AFTER: &str = "CACAGTGACACTCGCCAGGCCAGAAACC";

    #[test]
    fn a_signal_that_stands_farther_out_shows_a_longer_sequence() {
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 0);
        let longer = format!("{BEFORE}C");
        let behind = format!("TG{AFTER}");
        let rows = rows(
            &layout,
            &[
                ("D1", "D6*01", BEFORE, D6, AFTER),
                ("D2", "D6*01", &longer, D6, AFTER),
                ("D3", "D6*01", BEFORE, D6, &behind),
                ("D4", "D6*01", &longer, D6, AFTER),
            ],
            &twelve(),
        );
        assert_eq!(
            found(&rows, &layout, GeneType::D),
            [
                ("D6*01".to_string(), Side::Before, Signal::FartherOut(1)),
                ("D6*01".to_string(), Side::After, Signal::FartherOut(2))
            ]
        );
        let message = message(&rows, &layout, GeneType::D).unwrap();
        assert!(
            message.starts_with("1 allele is counted in donors who may not have it: "),
            "{message}"
        );
        assert!(
            message.contains("does not stand next to the allele there: D6*01 in 2 donors (1 base farther out, before the allele), D6*01 in 1 donor (2 bases farther out, after the allele). "),
            "{message}"
        );
        // No donor is named: the messages end up in the log.
        assert!(!message.contains("D2") && !message.contains("D4"));
    }

    #[test]
    fn a_heptamer_that_is_unusual_is_known_from_the_other_donors() {
        // IGHD5-24 has GGCCGTG before it: three bases of seven differ from
        // the usual one, so it is no heptamer by itself.
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 0);
        let before = "GGTTATTGTCAGGGGGTGCCAGGCCGTG";
        let longer = format!("{before}GCG");
        let bases = "GTAGAGATGGCTACAATTAC";
        let alone = [("D2", "D5*01", longer.as_str(), bases, AFTER)];
        let rows_alone = rows(&layout, &alone, &twelve());
        assert!(found(&rows_alone, &layout, GeneType::D).is_empty());
        let with_others = [("D1", "D5*01", before, bases, AFTER), alone[0]];
        let rows = rows(&layout, &with_others, &twelve());
        assert_eq!(
            found(&rows, &layout, GeneType::D),
            [("D5*01".to_string(), Side::Before, Signal::FartherOut(3))]
        );
    }

    /// IGHD1-26 begins with GG behind CACGGTG. An allele with one G fewer
    /// takes the last base of the heptamer for it.
    #[test]
    fn a_signal_that_reaches_into_the_allele_shows_a_shorter_one() {
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 0);
        let before = "GGTTTTGTGGGGTGCCCCGAGTCACGGTG";
        let (whole, shorter) = ("GGTATAGTGGGAGCTACTAC", "GTATAGTGGGAGCTACTAC");
        // The read of the shorter one, cut where the whole one lies in it.
        let read = format!("{before}{shorter}{AFTER}");
        let at = read.find(whole).unwrap();
        assert_eq!(at, before.len() - 1);
        let rows = rows(
            &layout,
            &[
                ("D1", "D1*01", before, whole, AFTER),
                ("D2", "D1*01", &read[..at], whole, AFTER),
            ],
            &twelve(),
        );
        assert_eq!(
            found(&rows, &layout, GeneType::D),
            [("D1*01".to_string(), Side::Before, Signal::FartherIn(1))]
        );
        let message = message(&rows, &layout, GeneType::D).unwrap();
        assert!(
            message.contains("D1*01 in 1 donor (1 base farther in, before the allele)"),
            "{message}"
        );
    }

    /// Where an allele has several versions of its neighbouring bases in a
    /// donor, the one with most reads says where the gene ends, wherever it
    /// stands in the table.
    #[test]
    fn a_few_reads_with_an_error_decide_nothing() {
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 0);
        let longer = format!("{BEFORE}C");
        let mut rows = rows(
            &layout,
            &[
                ("D1", "D6*01", BEFORE, D6, AFTER),
                ("D1", "D6*01", &longer, D6, AFTER),
            ],
            &twelve(),
        );
        for (first, second, signals) in [(100, 5, 0), (5, 100, 1), (100, 100, 0)] {
            (rows[0].full_count, rows[1].full_count) = (first, second);
            let found = found(&rows, &layout, GeneType::D);
            assert_eq!(found.len(), signals, "{first} and {second}: {found:?}");
        }
    }

    #[test]
    fn a_read_that_ends_in_the_signal_tells_as_much_as_it_shows() {
        let usual = "CACAGTG";
        let none = BTreeSet::new();
        // The first base of the signal is taken for the last of the allele.
        // Three bases behind it show four of the signal, two are too few.
        let inside = Some(Signal::FartherIn(1));
        assert_eq!(elsewhere("GGTTTC", "ACAGTG", usual, &none), inside);
        assert_eq!(elsewhere("GGTTTC", "ACA", usual, &none), inside);
        assert_eq!(elsewhere("GGTTTC", "AC", usual, &none), None);
        assert_eq!(elsewhere("GGTTCA", "CA", usual, &none), None);
        // A signal of which four bases agree is known from other donors,
        // and all its seven bases are held against theirs.
        let shown = BTreeSet::from(["CACGGCA"]);
        assert_eq!(elsewhere("GGTTTC", "ACGGCATTT", usual, &none), None);
        assert_eq!(elsewhere("GGTTTC", "ACGGCATTT", usual, &shown), inside);
        assert_eq!(elsewhere("GGTTTC", "ACGGCTTTT", usual, &shown), None);
    }

    #[test]
    fn a_heptamer_that_changed_where_it_stands_is_no_sign() {
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 0);
        let changed = AFTER.replacen("CAC", "CGC", 1);
        let rows = rows(
            &layout,
            &[
                ("D1", "D6*01", BEFORE, D6, AFTER),
                ("D2", "D6*01", BEFORE, D6, &changed),
            ],
            &twelve(),
        );
        assert!(message(&rows, &layout, GeneType::D).is_none());
    }

    #[test]
    fn it_is_seen_whatever_is_reported_of_the_signal() {
        // A V gene with its heptamer alone, or with a number of bases.
        let heptamer = FlankMode::Rss(vec![RssElement::Heptamer]);
        let bases = GeneSides {
            bases: (0, 10),
            ..twelve()
        };
        for (mode, sides) in [(heptamer, twelve()), (FlankMode::Extension(10), bases)] {
            let layout = Layout::of(GeneType::V, &mode, 3);
            let behind = format!("CA{AFTER}");
            let donors = [
                ("D1", "V1*01", "TTT", "TGTGCGAGAGA", AFTER),
                ("D2", "V1*01", "TTT", "TGTGCGAGAGA", &behind),
            ];
            let rows = rows(&layout, &donors, &sides);
            // CACACAGTG: the first three bases look like the signal, so
            // this one cannot be told.
            assert!(found(&rows, &layout, GeneType::V).is_empty(), "{mode:?}");
            let behind = format!("G{AFTER}");
            let donors = [("D2", "V1*01", "TTT", "TGTGCGAGAGA", behind.as_str())];
            let rows = self::rows(&layout, &donors, &sides);
            assert_eq!(
                found(&rows, &layout, GeneType::V),
                [("V1*01".to_string(), Side::After, Signal::FartherOut(1))],
                "{mode:?}"
            );
        }
        // With the nonamer alone there is nothing to see.
        let nonamer = FlankMode::Rss(vec![RssElement::Nonamer]);
        let layout = Layout::of(GeneType::V, &nonamer, 3);
        let behind = format!("G{AFTER}");
        let donors = [("D2", "V1*01", "TTT", "TGTGCGAGAGA", behind.as_str())];
        let rows = rows(&layout, &donors, &twelve());
        assert!(found(&rows, &layout, GeneType::V).is_empty());
    }
}
