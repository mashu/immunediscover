//! How long the two recombination signals of a D gene are.
//!
//! A signal is a heptamer, a spacer of 12 or 23 bases and a nonamer. The
//! D genes of the heavy chain have 12 bases on both sides, those of the
//! T cell receptor beta and delta loci 12 before and 23 after the gene.
//! Within a locus all D genes are alike, or they could not recombine with
//! the same V and J genes. So the model has one length on each side: the
//! one the reads show for most of the known genes, asked as `search
//! exact` asks them ([`SpacerEvidence`]).

use std::collections::BTreeSet;
use std::path::Path;

use super::numbered;
use crate::commands::search::exact::signal::{HEPTAMER_AFTER, NONAMER_AFTER};
use crate::commands::search::exact::{Side, Spacer, SpacerEvidence, Spacers};
use crate::logging::some_of;
use crate::{info, warn};

/// Bases of the nonamer and of the heptamer of a signal.
pub const NONAMER: usize = NONAMER_AFTER.len();
pub const HEPTAMER: usize = HEPTAMER_AFTER.len();

/// The spacers of the signals before and after the D genes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Signals {
    pub before: Spacer,
    pub after: Spacer,
}

/// Why the reads do not show the length of a spacer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotShown {
    /// No read holds the place of the nonamer behind 23 bases.
    ReadsEndBefore,
    /// No known gene has a nonamer behind either length.
    NoNonamer,
}

/// Bases beside a gene that a read must hold for the nonamer behind a
/// spacer of 23 bases to be seen.
const TOLD_FROM: usize = HEPTAMER + 23 + NONAMER;

impl NotShown {
    /// What is said of a spacer on `side` that the reads do not show.
    fn message(self, side: Side) -> String {
        let side = match side {
            Side::Before => "before",
            Side::After => "after",
        };
        let why = match self {
            NotShown::ReadsEndBefore => format!(
                "no read holds the {TOLD_FROM} bases {side} a known gene that end with the nonamer behind a spacer of 23 bases"
            ),
            NotShown::NoNonamer => {
                "no known gene has a nonamer behind 12 or behind 23 bases there".to_string()
            }
        };
        format!(
            "The reads do not show how long the spacer {side} the D genes is: {why}. 12 bases are taken, as beside the D genes of the heavy chain. If it has 23, as after the D genes of the T cell receptor beta and delta chains, the model learns bases of the spacer in place of the nonamer, and new genes can be missed"
        )
    }
}

impl Signals {
    /// Those most of the known genes show. Where as many show the one as
    /// the other, or no gene shows either by itself, it is the length
    /// behind which more bases agree with the usual nonamer in all genes
    /// together; and 12 bases, as in the heavy chain, if there are no
    /// more behind the one than behind the other.
    pub fn of_most(evidence: &SpacerEvidence) -> Signals {
        let on = |side: Side| {
            let speaks_for = |spacer: Spacer| {
                let shown = (evidence.iter()).filter(|(_, at, _)| *at == side);
                let (mut genes, mut agreeing) = (0usize, 0.0);
                for (_, _, shown) in shown {
                    genes += usize::from(shown.spacer() == Some(spacer));
                    agreeing += shown.agreement(spacer).unwrap_or(0.0);
                }
                (genes, agreeing)
            };
            match speaks_for(Spacer::TwentyThree) > speaks_for(Spacer::Twelve) {
                true => Spacer::TwentyThree,
                false => Spacer::Twelve,
            }
        };
        Signals {
            before: on(Side::Before),
            after: on(Side::After),
        }
    }

    fn on(self, side: Side) -> Spacer {
        match side {
            Side::Before => self.before,
            Side::After => self.after,
        }
    }

    /// Whether the reads show the length on `side`, and why not
    /// ([`NotShown`]). They do where a nonamer lies behind it in a known
    /// gene, and where reads reach the place of the nonamer behind both
    /// lengths and it is the better one.
    fn not_shown(self, evidence: &SpacerEvidence, side: Side) -> Option<NotShown> {
        let of_side = || (evidence.iter()).filter(|(_, at, _)| *at == side);
        let chosen = self.on(side);
        let told_apart = |spacer: Spacer| -> f64 {
            (of_side().filter_map(|(_, _, shown)| shown.agreement(spacer))).sum()
        };
        if of_side().any(|(_, _, shown)| shown.spacer() == Some(chosen)) {
            None
        } else if of_side().all(|(_, _, shown)| shown.reaching(Spacer::TwentyThree) == 0) {
            Some(NotShown::ReadsEndBefore)
        } else if told_apart(chosen) > told_apart(chosen.other()) {
            None
        } else {
            Some(NotShown::NoNonamer)
        }
    }

    /// The genes whose reads show another length on one side.
    pub fn unlike(self, evidence: &SpacerEvidence) -> BTreeSet<String> {
        evidence
            .iter()
            .filter(|(_, side, shown)| {
                shown
                    .spacer()
                    .is_some_and(|spacer| spacer != self.on(*side))
            })
            .map(|(gene, _, _)| gene.to_string())
            .collect()
    }

    /// Say which lengths the reads are searched with, whether the reads
    /// show them, and which known genes have others (`unlike`): the model
    /// does not learn from them, and does not find them.
    pub fn report(self, evidence: &SpacerEvidence, unlike: &BTreeSet<String>, fasta: &Path) {
        let not_shown = Side::BOTH.map(|side| self.not_shown(evidence, side));
        info!(
            "The recombination signals of the D genes are taken to have a spacer of {} bases before the gene and of {} after it{}",
            self.before.bases(),
            self.after.bases(),
            match not_shown {
                [None, None] => ", as the reads of most known genes show",
                _ => "",
            }
        );
        for (side, why) in Side::BOTH.into_iter().zip(not_shown) {
            if let Some(why) = why {
                warn!("{}", why.message(side));
            }
        }
        if !unlike.is_empty() {
            let names: Vec<&str> = unlike.iter().map(String::as_str).collect();
            warn!(
                "{} spacers of another length, are not learned from and are not found by the model: {}. The D genes of one locus have the same spacers: give those of another locus in a FASTA of their own ({} holds both)",
                numbered(unlike.len(), "known D gene has", "known D genes have"),
                some_of(&names, 8),
                fasta.display()
            );
        }
    }

    /// Whether the reads show these lengths for every known gene.
    pub fn are_shown_by_all(self, evidence: &SpacerEvidence) -> bool {
        evidence
            .iter()
            .all(|(_, side, shown)| shown.spacer() == Some(self.on(side)))
    }

    /// As the search of the known alleles is given them.
    pub fn spacers(self) -> Spacers {
        Spacers {
            before: Some(self.before),
            after: Some(self.after),
        }
    }

    /// The bases of the parts of the two signals, in the order in which
    /// they stand in a read: nonamer, spacer, heptamer before the gene,
    /// heptamer, spacer, nonamer after it.
    pub fn part_lengths(self) -> [usize; 6] {
        let (before, after) = (self.before.bases(), self.after.bases());
        [NONAMER, before, HEPTAMER, HEPTAMER, after, NONAMER]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::search::exact::Evidence;

    /// What the reads show of genes with these spacers and nonamers
    /// after the gene. Before all of them lies a signal with 12 bases.
    fn shown(after: &[(Spacer, &str)]) -> SpacerEvidence {
        let mut evidence = SpacerEvidence::default();
        for (number, (spacer, nonamer)) in after.iter().enumerate() {
            let bases = spacer.bases();
            let left = format!("GGTTTTTGT{}CACTGTG", "C".repeat(12));
            let read = format!(
                "{}{left}GGCCGGCC CACAGTG{}{nonamer}{}",
                "C".repeat(20),
                "G".repeat(bases),
                "T".repeat(30)
            )
            .replace(' ', "");
            let start = 20 + left.len();
            for side in Side::BOTH {
                let seen = Evidence::of(&read, start, start + 8, side);
                evidence.add(&format!("D{number}"), side, &seen);
            }
        }
        evidence
    }

    #[test]
    fn the_lengths_are_those_most_of_the_known_genes_show() {
        use Spacer::{Twelve, TwentyThree};
        const USUAL: &str = "ACAAAAACC";
        const NONE: &str = "GTGGGTGTG";
        let heavy = shown(&[(Twelve, USUAL), (Twelve, USUAL), (Twelve, NONE)]);
        let signals = Signals::of_most(&heavy);
        assert_eq!((signals.before, signals.after), (Twelve, Twelve));
        assert_eq!(signals.part_lengths(), [9, 12, 7, 7, 12, 9]);
        // The third gene shows nothing: the reads are cut once more, as
        // most genes say, and it is learned from too.
        assert!(!signals.are_shown_by_all(&heavy));
        assert!(signals.unlike(&heavy).is_empty());

        let beta = shown(&[(TwentyThree, USUAL), (TwentyThree, USUAL)]);
        let signals = Signals::of_most(&beta);
        assert_eq!((signals.before, signals.after), (Twelve, TwentyThree));
        assert_eq!(signals.part_lengths(), [9, 12, 7, 7, 23, 9]);
        assert!(signals.are_shown_by_all(&beta));

        // Genes of two loci: those of the smaller one have other signals.
        let both = shown(&[(TwentyThree, USUAL), (TwentyThree, USUAL), (Twelve, USUAL)]);
        let signals = Signals::of_most(&both);
        assert_eq!(signals.after, TwentyThree);
        assert_eq!(signals.unlike(&both), BTreeSet::from(["D2".to_string()]));

        // Two unusual nonamers, of which four bases agree each: neither
        // shows the length by itself, both together do.
        let weak = shown(&[(TwentyThree, "ACGGTTACT"), (TwentyThree, "TTGGAAACT")]);
        assert_eq!(weak.with(Some(TwentyThree)), []);
        assert_eq!(Signals::of_most(&weak).after, TwentyThree);

        assert_eq!(Signals::of_most(&weak).not_shown(&weak, Side::After), None);

        // Reads that show nothing: as in the heavy chain, and said.
        let nothing = shown(&[(Twelve, NONE)]);
        let signals = Signals::of_most(&nothing);
        assert_eq!((signals.before, signals.after), (Twelve, Twelve));
        assert_eq!(signals.not_shown(&nothing, Side::Before), None);
        assert_eq!(
            signals.not_shown(&nothing, Side::After),
            Some(NotShown::NoNonamer)
        );
        let empty = SpacerEvidence::default();
        assert_eq!(
            Signals::of_most(&empty).not_shown(&empty, Side::After),
            Some(NotShown::ReadsEndBefore)
        );
    }
}
