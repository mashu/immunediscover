//! The spacer of a recombination signal: 12 or 23 bases, and how the
//! program knows which.
//!
//! A signal with a spacer of 12 bases recombines with one of 23 (the
//! 12/23 rule), so the length differs between the kinds of gene and
//! between loci: 23 bases after a V gene of the heavy chain and of the
//! lambda locus, 12 after a V gene of the kappa locus; 23 before a J
//! gene of the heavy chain and of the kappa locus, 12 before a J gene of
//! the lambda locus and of the T cell receptor loci; 12 on both sides of
//! a D gene of the heavy chain, 12 before and 23 after a D gene of the T
//! cell receptor beta and delta loci.
//!
//! The program has no table of this by gene name: databases name genes
//! in many ways, and a name is no evidence. The reads say it. Behind the
//! heptamer and the spacer lies the nonamer, and of the two places where
//! it can lie only one holds a sequence like a nonamer. For every gene
//! and side, over all reads that show an allele of the gene, the nine
//! bases behind a spacer of 12 and behind a spacer of 23 are compared
//! with the usual nonamer ([`Evidence`]), and the spacer is the length
//! whose place agrees well and clearly better than the other
//! ([`Evidence::spacer`]). Where neither does, the length is not known,
//! and nothing that depends on it is reported for the gene.

use std::collections::BTreeMap;
use std::str::FromStr;

use super::flanks::{Side, Spacer, Spacers, HEPTAMER_BASES, NONAMER_BASES};
use crate::distance::agree;
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::seq::slice::{after, before};
use crate::seq::GeneType;

/// How the spacers of the genes are known.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpacerRule {
    /// As the user gave them (`--spacer-bases`), for every gene.
    Given(Spacers),
    /// As the reads show them, gene by gene.
    FromReads,
}

/// The spacers as a user gives them (`--spacer-bases`): one length, or
/// two for the signals before and after a D gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GivenSpacers {
    first: Spacer,
    second: Option<Spacer>,
}

impl FromStr for GivenSpacers {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self> {
        let length = |part: &str| {
            part.trim()
                .parse::<usize>()
                .ok()
                .and_then(Spacer::of_bases)
                .ok_or_else(|| {
                    Error::invalid(format!(
                        "'{}' is no length of a spacer; a spacer has 12 or 23 bases. Give 12 or 23, or for D genes the lengths before and after the gene, as in 12,23",
                        part.trim()
                    ))
                })
        };
        let parts: Vec<&str> = text.split(',').collect();
        match parts.as_slice() {
            [one] => Ok(GivenSpacers {
                first: length(one)?,
                second: None,
            }),
            [before, after] => Ok(GivenSpacers {
                first: length(before)?,
                second: Some(length(after)?),
            }),
            _ => Err(Error::invalid(
                "give one length (12 or 23), or two for the signals before and after a D gene, as in 12,23",
            )),
        }
    }
}

impl GivenSpacers {
    /// The spacers of the signals of a gene of type `gene`. Two lengths
    /// are refused for a gene with one signal.
    pub fn for_gene(self, gene: GeneType) -> Result<Spacers> {
        let (before, after) = match (gene, self.second) {
            (GeneType::D, second) => (self.first, second.unwrap_or(self.first)),
            (_, None) => (self.first, self.first),
            (_, Some(_)) => {
                return Err(Error::invalid(format!(
                    "--spacer-bases gives two lengths, for the signal before and the signal after a D gene, but a {gene} gene has one signal. Give one length: 12 or 23"
                )))
            }
        };
        let with_signal = Side::with_signal(gene);
        let on = |side: Side, spacer: Spacer| with_signal.contains(&side).then_some(spacer);
        Ok(Spacers {
            before: on(Side::Before, before),
            after: on(Side::After, after),
        })
    }
}

/// The nonamer most genes have, as it stands in a read after a gene (the
/// consensus of the signals of immunoglobulin and T cell receptor genes),
/// and before a gene, where the signal lies in the other orientation.
pub const NONAMER_AFTER: &str = "ACAAAAACC";
pub const NONAMER_BEFORE: &str = "GGTTTTTGT";
/// The usual heptamer, likewise.
pub const HEPTAMER_AFTER: &str = "CACAGTG";
pub const HEPTAMER_BEFORE: &str = "CACTGTG";

/// Of the nine bases, at least this many agree with the usual nonamer on
/// average at the place of a nonamer. Nine bases taken by chance agree
/// in 2.25, and in five or more once in twenty times; the nonamers of
/// genes differ from the usual one in up to four bases.
const AGREEING: f64 = 5.0;
/// The place of the nonamer agrees in at least this many bases more than
/// the other place.
const APART: f64 = 2.0;

fn index(spacer: Spacer) -> usize {
    match spacer {
        Spacer::Twelve => 0,
        Spacer::TwentyThree => 1,
    }
}

/// What the reads of one gene show on one side of it: for either length
/// of the spacer, how many reads reach the place where the nonamer would
/// lie, and how many of their bases there agree with the usual nonamer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Evidence {
    /// Reads that show an allele of the gene.
    pub reads: usize,
    /// Reads that hold all nine bases of the place, by length of spacer.
    reaching: [usize; 2],
    /// Bases of those reads that agree with the usual nonamer.
    agreeing: [usize; 2],
}

impl Evidence {
    /// What one read shows, with an allele at `start..end`.
    pub fn of(read: &str, start: usize, end: usize, side: Side) -> Self {
        let mut evidence = Evidence {
            reads: 1,
            ..Evidence::default()
        };
        for spacer in Spacer::BOTH {
            let skip = HEPTAMER_BASES + spacer.bases();
            let (place, usual) = match side {
                Side::Before => (before(read, start, skip, NONAMER_BASES), NONAMER_BEFORE),
                Side::After => (after(read, end, skip, NONAMER_BASES), NONAMER_AFTER),
            };
            // A place the read does not hold whole says nothing.
            if place.len() == NONAMER_BASES {
                evidence.reaching[index(spacer)] = 1;
                evidence.agreeing[index(spacer)] = place
                    .bytes()
                    .zip(usual.bytes())
                    .filter(|&(seen, usual)| agree(seen, usual))
                    .count();
            }
        }
        evidence
    }

    pub fn add(&mut self, other: &Evidence) {
        self.reads += other.reads;
        for at in 0..2 {
            self.reaching[at] += other.reaching[at];
            self.agreeing[at] += other.agreeing[at];
        }
    }

    /// Reads that reach the place of the nonamer behind `spacer`.
    pub fn reaching(&self, spacer: Spacer) -> usize {
        self.reaching[index(spacer)]
    }

    /// How many of the nine bases behind `spacer` agree with the usual
    /// nonamer, on average over the reads that reach them. `None` when
    /// no read does.
    pub fn agreement(&self, spacer: Spacer) -> Option<f64> {
        let reads = self.reaching(spacer);
        (reads > 0).then(|| self.agreeing[index(spacer)] as f64 / reads as f64)
    }

    /// The length of the spacer the reads show: the one behind which a
    /// nonamer lies, and behind the other does not. `None` when the reads
    /// do not say.
    pub fn spacer(&self) -> Option<Spacer> {
        let shown = |spacer: Spacer, other: Spacer| {
            self.agreement(spacer).is_some_and(|here| {
                here >= AGREEING
                    && self
                        .agreement(other)
                        .is_none_or(|there| here - there >= APART)
            })
        };
        let twelve = shown(Spacer::Twelve, Spacer::TwentyThree);
        let twenty_three = shown(Spacer::TwentyThree, Spacer::Twelve);
        match (twelve, twenty_three) {
            (true, false) => Some(Spacer::Twelve),
            (false, true) => Some(Spacer::TwentyThree),
            _ => None,
        }
    }
}

/// The evidence for every gene and side, and what follows from it.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SpacerEvidence {
    by_gene: BTreeMap<(String, Side), Evidence>,
}

impl SpacerEvidence {
    pub fn add(&mut self, gene: &str, side: Side, evidence: &Evidence) {
        self.by_gene
            .entry((gene.to_string(), side))
            .or_default()
            .add(evidence);
    }

    /// The spacers of a gene, as far as the reads show them.
    pub fn spacers(&self, gene: &str) -> Spacers {
        let on = |side: Side| {
            self.by_gene
                .get(&(gene.to_string(), side))
                .and_then(Evidence::spacer)
        };
        Spacers {
            before: on(Side::Before),
            after: on(Side::After),
        }
    }

    /// Every gene and side with its evidence, in the order of the names.
    pub fn iter(&self) -> impl Iterator<Item = (&str, Side, &Evidence)> + '_ {
        self.by_gene
            .iter()
            .map(|((gene, side), evidence)| (gene.as_str(), *side, evidence))
    }

    /// The genes and sides whose spacer has `length` (`None`: not known).
    pub fn with(&self, length: Option<Spacer>) -> Vec<(&str, Side)> {
        self.iter()
            .filter(|(_, _, evidence)| evidence.spacer() == length)
            .map(|(gene, side, _)| (gene, side))
            .collect()
    }

    /// The evidence as a table: one row for every gene and side.
    pub fn table(&self) -> Result<Frame> {
        let rows: Vec<(&str, Side, &Evidence)> = self.iter().collect();
        let ints = |value: &dyn Fn(&Evidence) -> usize| {
            Column::from_ints(rows.iter().map(|(_, _, evidence)| value(evidence) as i64))
        };
        let agreement = |spacer: Spacer| {
            Column::Float(
                rows.iter()
                    .map(|(_, _, evidence)| {
                        evidence.agreement(spacer).map(|mean| round_digits(mean, 2))
                    })
                    .collect(),
            )
        };
        Frame::from_columns([
            (
                "gene",
                Column::from_strings(rows.iter().map(|(gene, _, _)| *gene)),
            ),
            (
                "side",
                Column::from_strings(rows.iter().map(|(_, side, _)| side.as_str())),
            ),
            ("reads", ints(&|evidence: &Evidence| evidence.reads)),
            (
                "reads_12",
                ints(&|evidence: &Evidence| evidence.reaching(Spacer::Twelve)),
            ),
            ("agreement_12", agreement(Spacer::Twelve)),
            (
                "reads_23",
                ints(&|evidence: &Evidence| evidence.reaching(Spacer::TwentyThree)),
            ),
            ("agreement_23", agreement(Spacer::TwentyThree)),
            (
                "spacer_bases",
                Column::Int(
                    rows.iter()
                        .map(|(_, _, evidence)| {
                            evidence.spacer().map(|spacer| spacer.bases() as i64)
                        })
                        .collect(),
                ),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A read with an allele (of G and C alone) and a signal on both
    /// sides of it: `before` and `after` are the spacers. What stands
    /// around the signals is made of letters the usual nonamer of that
    /// side does not hold (C before the gene, G and T after it). Gives
    /// the read and where the allele lies.
    fn read(before: Spacer, after: Spacer, nonamer: &str) -> (String, usize, usize) {
        let mirrored = crate::seq::dna::reverse_complement(nonamer).unwrap();
        let left = format!(
            "{}{mirrored}{}CACTGTG",
            "C".repeat(30),
            "C".repeat(before.bases())
        );
        let right = format!(
            "CACAGTG{}{nonamer}{}",
            "G".repeat(after.bases()),
            "T".repeat(30)
        );
        let start = left.len();
        (format!("{left}GGCCGGCCGGCC{right}"), start, start + 12)
    }

    fn seen(reads: &[(String, usize, usize)], side: Side) -> Evidence {
        let mut all = Evidence::default();
        for (read, start, end) in reads {
            all.add(&Evidence::of(read, *start, *end, side));
        }
        all
    }

    /// The four kinds of signal there are, each told by its reads: a
    /// kappa V gene (12 after), a heavy chain V gene (23 after), a
    /// lambda J gene (12 before), and a D gene of the T cell receptor
    /// beta locus (12 before, 23 after).
    #[test]
    fn the_reads_show_the_spacer_of_every_kind_of_locus() {
        use Spacer::{Twelve, TwentyThree};
        for (before, after) in [
            (Twelve, Twelve),
            (Twelve, TwentyThree),
            (TwentyThree, Twelve),
            (TwentyThree, TwentyThree),
        ] {
            let reads = [read(before, after, "ACAAAAACC")];
            let left = seen(&reads, Side::Before);
            let right = seen(&reads, Side::After);
            assert_eq!(left.spacer(), Some(before), "{before:?} {after:?}");
            assert_eq!(right.spacer(), Some(after), "{before:?} {after:?}");
            // All nine bases agree at the place of the nonamer.
            assert_eq!(left.agreement(before), Some(9.0));
            assert_eq!(right.agreement(after), Some(9.0));
        }
        // Behind 12 bases of a signal with 23 lie eleven bases of the
        // spacer: here they are G, of which the usual nonamer has none.
        let (text, start, end) = read(Twelve, TwentyThree, "ACAAAAACC");
        let right = Evidence::of(&text, start, end, Side::After);
        assert_eq!(right.agreement(Twelve), Some(0.0));
        assert_eq!(
            (right.reaching(Twelve), right.reaching(TwentyThree)),
            (1, 1)
        );
    }

    /// A nonamer need not be the usual one: two of nine bases differ in
    /// many genes. And reads with a wrong base do not change what the
    /// reads of a gene show together.
    #[test]
    fn a_nonamer_that_differs_from_the_usual_one_still_shows_the_spacer() {
        use Spacer::{Twelve, TwentyThree};
        // TCAGAAACC: two bases differ, seven agree.
        let reads = [read(TwentyThree, Twelve, "TCAGAAACC")];
        let right = seen(&reads, Side::After);
        assert_eq!(right.agreement(Twelve), Some(7.0));
        assert_eq!(right.spacer(), Some(Twelve));
        assert_eq!(seen(&reads, Side::Before).spacer(), Some(TwentyThree));
        // Three reads; in one the nonamer was read with three wrong
        // bases: (9 + 9 + 6) / 3 = 8 agree on average.
        let reads = [
            read(Twelve, TwentyThree, "ACAAAAACC"),
            read(Twelve, TwentyThree, "ACAAAAACC"),
            read(Twelve, TwentyThree, "ACGGGAACC"),
        ];
        let right = seen(&reads, Side::After);
        assert_eq!(right.reads, 3);
        assert_eq!(right.agreement(TwentyThree), Some(8.0));
        assert_eq!(right.spacer(), Some(TwentyThree));
        // TCGGTAACC: four bases differ, five agree, which is the least a
        // nonamer is taken for. With one more read whose nonamer was read
        // with a wrong base, the reads agree in fewer on average.
        let weak = read(Twelve, Twelve, "TCGGTAACC");
        assert_eq!(
            seen(std::slice::from_ref(&weak), Side::After).agreement(Twelve),
            Some(5.0)
        );
        assert_eq!(
            seen(std::slice::from_ref(&weak), Side::After).spacer(),
            Some(Twelve)
        );
        let misread = read(Twelve, Twelve, "TCGGTATCC");
        let both = seen(&[weak, misread], Side::After);
        assert_eq!(both.agreement(Twelve), Some(4.5));
        assert_eq!(both.spacer(), None);
    }

    /// Where the reads do not say, the length is not known: nothing like
    /// a nonamer at either place, something like one at both, or reads
    /// that end before either.
    #[test]
    fn a_spacer_the_reads_do_not_show_is_not_known() {
        use Spacer::{Twelve, TwentyThree};
        // No nonamer: the bases behind the spacer are G and T.
        let none = [read(Twelve, Twelve, "GGTGGTGGT")];
        assert_eq!(seen(&none, Side::After).spacer(), None);
        // A nonamer at both places: after the heptamer twelve bases, the
        // nonamer, two bases, and the nonamer again (12 + 9 + 2 = 23).
        let both = format!(
            "{}GGCCGGCCGGCCCACAGTG{}ACAAAAACCGGACAAAAACC{}",
            "T".repeat(10),
            "G".repeat(12),
            "T".repeat(10)
        );
        let evidence = Evidence::of(&both, 10, 22, Side::After);
        assert_eq!(evidence.agreement(Twelve), Some(9.0));
        assert_eq!(evidence.agreement(TwentyThree), Some(9.0));
        assert_eq!(evidence.spacer(), None);
        // The read ends with the heptamer: neither place is there.
        let short = "TTTTGGCCGGCCGGCCCACAGTG";
        let evidence = Evidence::of(short, 4, 16, Side::After);
        assert_eq!((evidence.reads, evidence.reaching(Twelve)), (1, 0));
        assert_eq!(evidence.agreement(Twelve), None);
        assert_eq!(evidence.spacer(), None);
        // A read that reaches the nonamer behind 12 bases and ends there
        // shows it: no read holds the other place against it.
        let (text, start, end) = read(Twelve, Twelve, "ACAAAAACC");
        let cut = &text[..end + 7 + 12 + 9];
        let evidence = Evidence::of(cut, start, end, Side::After);
        assert_eq!(evidence.reaching(TwentyThree), 0);
        assert_eq!(evidence.spacer(), Some(Twelve));
        // An N is no agreement: nine of them are no nonamer.
        let unread = format!("GGCCGGCCGGCCCACAGTG{}NNNNNNNNN", "G".repeat(12));
        assert_eq!(
            Evidence::of(&unread, 0, 12, Side::After).agreement(Twelve),
            Some(0.0)
        );
    }

    /// `--spacer-bases`: one length for the one signal of a V or J gene
    /// or for both signals of a D gene, two for the two signals of a D
    /// gene.
    #[test]
    fn the_spacers_a_user_gives_are_those_of_the_signals_the_gene_has() {
        use Spacer::{Twelve, TwentyThree};
        let given = |text: &str, gene| text.parse::<GivenSpacers>().unwrap().for_gene(gene);
        assert_eq!(
            given("12", GeneType::V).unwrap(),
            Spacers {
                before: None,
                after: Some(Twelve)
            }
        );
        assert_eq!(
            given("23", GeneType::J).unwrap(),
            Spacers {
                before: Some(TwentyThree),
                after: None
            }
        );
        assert_eq!(
            given("12", GeneType::D).unwrap(),
            Spacers {
                before: Some(Twelve),
                after: Some(Twelve)
            }
        );
        assert_eq!(
            given(" 12, 23", GeneType::D).unwrap(),
            Spacers {
                before: Some(Twelve),
                after: Some(TwentyThree)
            }
        );
        let said = given("12,23", GeneType::V).unwrap_err().to_string();
        assert!(said.contains("a V gene has one signal"), "{said}");
        for wrong in ["13", "", "twelve", "12,", "-12", "12.0"] {
            let said = wrong.parse::<GivenSpacers>().unwrap_err().to_string();
            assert!(said.contains("is no length of a spacer"), "{wrong}: {said}");
        }
        let said = "12,23,12".parse::<GivenSpacers>().unwrap_err().to_string();
        assert!(
            said.starts_with("give one length (12 or 23), or two"),
            "{said}"
        );
    }

    #[test]
    fn the_evidence_is_kept_by_gene_and_side() {
        use Spacer::{Twelve, TwentyThree};
        let mut all = SpacerEvidence::default();
        for _ in 0..3 {
            let (text, start, end) = read(Twelve, TwentyThree, "ACAAAAACC");
            for side in Side::BOTH {
                all.add("TRBD1", side, &Evidence::of(&text, start, end, side));
            }
        }
        let (text, start, end) = read(Twelve, Twelve, "GGTGGTGGT");
        all.add(
            "IGHD9",
            Side::After,
            &Evidence::of(&text, start, end, Side::After),
        );
        assert_eq!(
            all.spacers("TRBD1"),
            Spacers {
                before: Some(Twelve),
                after: Some(TwentyThree)
            }
        );
        assert_eq!(all.spacers("IGHD9"), Spacers::default());
        assert_eq!(all.spacers("a gene no read shows"), Spacers::default());
        assert_eq!(all.with(None), [("IGHD9", Side::After)]);
        assert_eq!(all.with(Some(Twelve)), [("TRBD1", Side::Before)]);
        let table = all.table().unwrap();
        let cells = |name: &str| -> Vec<String> {
            table
                .column(name)
                .unwrap()
                .iter()
                .map(|value| value.text())
                .collect()
        };
        assert_eq!(cells("gene"), ["IGHD9", "TRBD1", "TRBD1"]);
        assert_eq!(cells("side"), ["after", "before", "after"]);
        assert_eq!(cells("reads"), ["1", "3", "3"]);
        assert_eq!(cells("reads_23"), ["1", "3", "3"]);
        assert_eq!(cells("spacer_bases"), ["", "12", "23"]);
        assert_eq!(cells("agreement_12")[1..], ["9.0", "0.0"]);
    }
}
