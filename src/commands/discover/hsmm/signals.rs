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

use crate::commands::search::exact::{Side, Spacer, SpacerEvidence, Spacers};

/// Bases of the nonamer and of the heptamer of a signal.
pub const NONAMER: usize = 9;
pub const HEPTAMER: usize = 7;

/// The spacers of the signals before and after the D genes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Signals {
    pub before: Spacer,
    pub after: Spacer,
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

        // Reads that show nothing: as in the heavy chain.
        let signals = Signals::of_most(&SpacerEvidence::default());
        assert_eq!((signals.before, signals.after), (Twelve, Twelve));
    }
}
