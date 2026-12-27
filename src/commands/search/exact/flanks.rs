//! What is reported next to an allele in a read: which columns there
//! are, and how they are cut from the read.
//!
//! The recombination signal of a gene is a heptamer next to the gene, a
//! spacer, and a nonamer. A V gene has it after its end, a J gene before
//! its start, a D gene on both sides. The spacer has 12 or 23 bases; which
//! of the two, differs between loci and between the two sides of a D
//! gene ([`super::signal`]), so the spacer and the nonamer of a gene are
//! cut only when the length of its spacer is known.
//!
//! The columns follow from the gene type and from what was asked for
//! ([`Layout`]), not from the reads: a table has the same columns
//! whatever is found. Places in a read are counted from 0, and an allele
//! lies at `start..end`. A part that lies partly outside the read is cut
//! short, one that lies wholly outside it is empty.

use std::str::FromStr;

use crate::error::{Error, Result};
use crate::seq::slice::{after, before};
use crate::seq::GeneType;

/// Bases of a heptamer.
pub const HEPTAMER_BASES: usize = 7;
/// Bases of a nonamer.
pub const NONAMER_BASES: usize = 9;

/// A recombination signal element selectable with `--rss`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RssElement {
    Heptamer,
    Spacer,
    Nonamer,
}

impl RssElement {
    /// The parts in their order from the gene outwards.
    pub const ALL: [RssElement; 3] = [
        RssElement::Heptamer,
        RssElement::Spacer,
        RssElement::Nonamer,
    ];

    pub fn column(self) -> &'static str {
        match self {
            RssElement::Heptamer => "heptamer",
            RssElement::Spacer => "spacer",
            RssElement::Nonamer => "nonamer",
        }
    }
}

impl FromStr for RssElement {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self> {
        match s {
            "heptamer" => Ok(RssElement::Heptamer),
            "spacer" => Ok(RssElement::Spacer),
            "nonamer" => Ok(RssElement::Nonamer),
            other => Err(Error::invalid(format!(
                "'{other}' is no part of the recombination signal; the parts are heptamer, spacer and nonamer, separated by commas"
            ))),
        }
    }
}

/// What to report next to an allele on the side of its signal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FlankMode {
    /// Parts of the recombination signal (the listed ones for V and J
    /// genes, all of them for D genes).
    Rss(Vec<RssElement>),
    /// A number of bases.
    Extension(usize),
}

impl FlankMode {
    pub fn all_rss() -> Self {
        FlankMode::Rss(RssElement::ALL.to_vec())
    }

    pub fn extension(&self) -> Option<usize> {
        match self {
            FlankMode::Extension(length) => Some(*length),
            FlankMode::Rss(_) => None,
        }
    }
}

/// The spacer of a recombination signal: 12 or 23 bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Spacer {
    Twelve,
    TwentyThree,
}

impl Spacer {
    pub const BOTH: [Spacer; 2] = [Spacer::Twelve, Spacer::TwentyThree];

    pub fn bases(self) -> usize {
        match self {
            Spacer::Twelve => 12,
            Spacer::TwentyThree => 23,
        }
    }

    pub fn other(self) -> Spacer {
        match self {
            Spacer::Twelve => Spacer::TwentyThree,
            Spacer::TwentyThree => Spacer::Twelve,
        }
    }

    pub fn of_bases(bases: usize) -> Option<Spacer> {
        Spacer::BOTH
            .into_iter()
            .find(|spacer| spacer.bases() == bases)
    }
}

/// A side of an allele in a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Side {
    Before,
    After,
}

impl Side {
    pub const BOTH: [Side; 2] = [Side::Before, Side::After];

    /// The sides on which a gene of this type has a recombination signal.
    pub fn with_signal(gene: GeneType) -> &'static [Side] {
        match gene {
            GeneType::V => &[Side::After],
            GeneType::J => &[Side::Before],
            GeneType::D => &Side::BOTH,
        }
    }

    /// As the side is written in a table and in a message.
    pub fn as_str(self) -> &'static str {
        match self {
            Side::Before => "before",
            Side::After => "after",
        }
    }
}

/// The spacers of the signals of one gene, before and after it. `None`
/// where the length is not known, and where the gene has no signal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Spacers {
    pub before: Option<Spacer>,
    pub after: Option<Spacer>,
}

impl Spacers {
    pub fn on(&self, side: Side) -> Option<Spacer> {
        match side {
            Side::Before => self.before,
            Side::After => self.after,
        }
    }
}

/// What is known of one gene for cutting what stands next to its
/// alleles: the spacers of its signals, and the number of bases reported
/// on the sides of its signals where a number was asked for
/// (`--rss-side-bases`, which may be shortened gene by gene).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct GeneSides {
    pub spacers: Spacers,
    /// Bases before and after the allele.
    pub bases: (usize, usize),
}

/// One column of what a read shows of an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    /// The allele itself.
    Sequence,
    /// The bases on a side without a signal (`--far-side-bases`).
    FarSide(Side),
    /// A part of the recombination signal on a side.
    Signal(Side, RssElement),
    /// A number of bases on a side with a signal (`--rss-side-bases`).
    Bases(Side),
}

/// The columns that describe an allele in a read, in the order of the
/// table, for one gene type and one way of reporting the signal side.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Layout {
    parts: Vec<(&'static str, Part)>,
    /// Bases reported on a side without a signal.
    far_side_bases: usize,
}

impl Layout {
    pub fn of(gene: GeneType, mode: &FlankMode, far_side_bases: usize) -> Self {
        use Part::{Bases, FarSide, Sequence, Signal};
        use RssElement::{Heptamer, Nonamer, Spacer};
        use Side::{After, Before};
        let sequence = ("sequence", Sequence);
        let parts = match (mode, gene) {
            (FlankMode::Rss(selected), GeneType::V | GeneType::J) => {
                let side = if gene == GeneType::V { After } else { Before };
                let signal = RssElement::ALL
                    .into_iter()
                    .filter(|element| selected.contains(element))
                    .map(|element| (element.column(), Signal(side, element)));
                let mut parts = match gene {
                    GeneType::V => vec![("prefix", FarSide(Before)), sequence],
                    _ => vec![sequence],
                };
                parts.extend(signal);
                if gene == GeneType::J {
                    parts.push(("suffix", FarSide(After)));
                }
                parts
            }
            // Of a D gene every part is reported, on both sides, in the
            // order they stand in a read.
            (FlankMode::Rss(_), GeneType::D) => vec![
                ("pre_nonamer", Signal(Before, Nonamer)),
                ("pre_spacer", Signal(Before, Spacer)),
                ("pre_heptamer", Signal(Before, Heptamer)),
                sequence,
                ("post_heptamer", Signal(After, Heptamer)),
                ("post_spacer", Signal(After, Spacer)),
                ("post_nonamer", Signal(After, Nonamer)),
            ],
            (FlankMode::Extension(_), _) => {
                let signal = Side::with_signal(gene);
                let on = |side: Side| {
                    if signal.contains(&side) {
                        Bases(side)
                    } else {
                        FarSide(side)
                    }
                };
                vec![("prefix", on(Before)), sequence, ("suffix", on(After))]
            }
        };
        Layout {
            parts,
            far_side_bases,
        }
    }

    /// The names of the columns, in their order.
    pub fn columns(&self) -> Vec<&'static str> {
        self.parts.iter().map(|(name, _)| *name).collect()
    }

    /// Where the allele itself stands among the columns. Every layout
    /// has it; were one without it, the first column would stand in.
    pub fn sequence_at(&self) -> usize {
        self.parts
            .iter()
            .position(|(_, part)| *part == Part::Sequence)
            .unwrap_or(0)
    }

    /// The columns whose number of bases is written beside them, with
    /// the name of that column: where a number of bases was asked for
    /// and a read, or a shortening for its gene, can give fewer.
    pub fn length_columns(&self) -> Vec<(usize, &'static str)> {
        if !self
            .parts
            .iter()
            .any(|(_, part)| matches!(part, Part::Bases(_)))
        {
            return Vec::new();
        }
        self.parts
            .iter()
            .enumerate()
            .filter_map(|(at, (name, _))| match *name {
                "prefix" => Some((at, "prefix_len")),
                "suffix" => Some((at, "suffix_len")),
                _ => None,
            })
            .collect()
    }

    /// What the parts tell of the bases next to the allele on a side of its
    /// signal, from the gene outwards: the heptamer and the spacer, or the
    /// bases that are reported. Empty where the bases next to the allele
    /// are not among them.
    pub fn outwards(&self, parts: &[String], side: Side) -> String {
        let nearest_first: [&[Part]; 2] = [
            &[Part::Signal(side, RssElement::Heptamer), Part::Bases(side)],
            &[Part::Signal(side, RssElement::Spacer)],
        ];
        let mut bases = String::new();
        for wanted in nearest_first {
            let place = self
                .parts
                .iter()
                .position(|(_, part)| wanted.contains(part));
            let Some(value) = place.and_then(|at| parts.get(at)) else {
                break;
            };
            match side {
                Side::After => bases.push_str(value),
                Side::Before => bases.extend(value.chars().rev()),
            }
        }
        bases
    }

    /// The sides on which a part is reported whose place depends on the
    /// length of the spacer: the spacer itself and the nonamer.
    pub fn sides_by_spacer(&self) -> Vec<Side> {
        Side::BOTH
            .into_iter()
            .filter(|side| {
                self.parts.iter().any(|(_, part)| {
                    matches!(part, Part::Signal(on, RssElement::Spacer | RssElement::Nonamer) if on == side)
                })
            })
            .collect()
    }

    /// How many bases next to an allele are reported on the sides of its
    /// signals, before and after it: as far as the outermost part that
    /// is reported reaches. This is what `--read-border` keeps clear.
    pub fn reach(&self, sides: &GeneSides) -> (usize, usize) {
        let on = |side: Side| {
            self.parts
                .iter()
                .map(|(_, part)| match *part {
                    Part::Signal(of, element) if of == side => {
                        signal_part(element, sides.spacers.on(side))
                            .map_or(0, |(skip, length)| skip + length)
                    }
                    Part::Bases(of) if of == side => match side {
                        Side::Before => sides.bases.0,
                        Side::After => sides.bases.1,
                    },
                    _ => 0,
                })
                .max()
                .unwrap_or(0)
        };
        (on(Side::Before), on(Side::After))
    }

    /// The values of the columns for the allele at `start..end` of
    /// `read`, in the order of [`Layout::columns`].
    pub fn cut(&self, read: &str, start: usize, end: usize, sides: &GeneSides) -> Vec<String> {
        let next_to = |side: Side, skip: usize, length: usize| match side {
            Side::Before => before(read, start, skip, length),
            Side::After => after(read, end, skip, length),
        };
        self.parts
            .iter()
            .map(|(_, part)| match *part {
                Part::Sequence => after(read, start, 0, end.saturating_sub(start)),
                Part::FarSide(side) => next_to(side, 0, self.far_side_bases),
                Part::Bases(Side::Before) => next_to(Side::Before, 0, sides.bases.0),
                Part::Bases(Side::After) => next_to(Side::After, 0, sides.bases.1),
                Part::Signal(side, element) => signal_part(element, sides.spacers.on(side))
                    .map_or("", |(skip, length)| next_to(side, skip, length)),
            })
            .map(str::to_string)
            .collect()
    }
}

/// Where a part of the signal lies, counted from the gene outwards: the
/// bases between it and the gene, and its own. `None` for a part whose
/// place is not known, because the spacer is not.
fn signal_part(element: RssElement, spacer: Option<Spacer>) -> Option<(usize, usize)> {
    match element {
        RssElement::Heptamer => Some((0, HEPTAMER_BASES)),
        RssElement::Spacer => spacer.map(|spacer| (HEPTAMER_BASES, spacer.bases())),
        RssElement::Nonamer => {
            spacer.map(|spacer| (HEPTAMER_BASES + spacer.bases(), NONAMER_BASES))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use RssElement::{Heptamer, Nonamer, Spacer as SpacerPart};

    /// A read in which every part can be told by its letters: 20 bases,
    /// a nonamer, a spacer and a heptamer before the gene, the gene, and
    /// the same mirrored after it, then 20 bases.
    fn read(before: Spacer, after: Spacer) -> (String, usize, usize) {
        let gene = "GGGGCCCCGGGG";
        let left = format!(
            "{}{}{}{}",
            "T".repeat(20),
            "GGTTTTTGT",
            "c".repeat(before.bases()),
            "CACTGTG"
        );
        let right = format!(
            "{}{}{}{}",
            "CACAGTG",
            "a".repeat(after.bases()),
            "ACAAAAACC",
            "T".repeat(20)
        );
        let start = left.len();
        (format!("{left}{gene}{right}"), start, start + gene.len())
    }

    fn known(before: Spacer, after: Spacer) -> GeneSides {
        GeneSides {
            spacers: Spacers {
                before: Some(before),
                after: Some(after),
            },
            bases: (0, 0),
        }
    }

    fn cut(
        gene: GeneType,
        mode: &FlankMode,
        spacers: (Spacer, Spacer),
        sides: &GeneSides,
    ) -> Vec<(&'static str, String)> {
        let (read, start, end) = read(spacers.0, spacers.1);
        let layout = Layout::of(gene, mode, 5);
        layout
            .columns()
            .into_iter()
            .zip(layout.cut(&read, start, end, sides))
            .collect()
    }

    fn pairs<'a>(found: &'a [(&'static str, String)]) -> Vec<(&'static str, &'a str)> {
        found
            .iter()
            .map(|(name, value)| (*name, value.as_str()))
            .collect()
    }

    /// The signal of every kind of locus is cut by its own spacer: the
    /// heptamer next to the gene, then the spacer, then the nonamer.
    #[test]
    fn the_signal_is_cut_by_the_spacer_of_the_gene() {
        use Spacer::{Twelve, TwentyThree};
        let all = FlankMode::all_rss();
        // A V gene of the heavy chain or the lambda locus: 23 bases.
        assert_eq!(
            pairs(&cut(
                GeneType::V,
                &all,
                (Twelve, TwentyThree),
                &known(Twelve, TwentyThree)
            )),
            [
                ("prefix", "CTGTG"),
                ("sequence", "GGGGCCCCGGGG"),
                ("heptamer", "CACAGTG"),
                ("spacer", "a".repeat(23).as_str()),
                ("nonamer", "ACAAAAACC"),
            ]
        );
        // A V gene of the kappa locus: 12 bases.
        assert_eq!(
            pairs(&cut(
                GeneType::V,
                &all,
                (Twelve, Twelve),
                &known(Twelve, Twelve)
            ))[2..],
            [
                ("heptamer", "CACAGTG"),
                ("spacer", "aaaaaaaaaaaa"),
                ("nonamer", "ACAAAAACC"),
            ]
        );
        // A J gene of the lambda locus or of a T cell receptor: 12 bases
        // before the gene; of the heavy chain and the kappa locus: 23.
        for spacer in Spacer::BOTH {
            assert_eq!(
                pairs(&cut(
                    GeneType::J,
                    &all,
                    (spacer, Twelve),
                    &known(spacer, Twelve)
                )),
                [
                    ("sequence", "GGGGCCCCGGGG"),
                    ("heptamer", "CACTGTG"),
                    ("spacer", "c".repeat(spacer.bases()).as_str()),
                    ("nonamer", "GGTTTTTGT"),
                    ("suffix", "CACAG"),
                ]
            );
        }
        // A D gene of the heavy chain has 12 bases on both sides; one of
        // the T cell receptor beta locus 12 before it and 23 after it.
        for after in Spacer::BOTH {
            assert_eq!(
                pairs(&cut(
                    GeneType::D,
                    &all,
                    (Twelve, after),
                    &known(Twelve, after)
                )),
                [
                    ("pre_nonamer", "GGTTTTTGT"),
                    ("pre_spacer", "cccccccccccc"),
                    ("pre_heptamer", "CACTGTG"),
                    ("sequence", "GGGGCCCCGGGG"),
                    ("post_heptamer", "CACAGTG"),
                    ("post_spacer", "a".repeat(after.bases()).as_str()),
                    ("post_nonamer", "ACAAAAACC"),
                ]
            );
        }
    }

    /// Without the length of the spacer nobody can say where the spacer
    /// ends and the nonamer lies: the two are left empty, and the
    /// heptamer, which lies next to the gene whatever follows, is cut.
    #[test]
    fn a_spacer_that_is_not_known_is_not_cut() {
        use Spacer::Twelve;
        let unknown = GeneSides::default();
        let found = cut(
            GeneType::V,
            &FlankMode::all_rss(),
            (Twelve, Twelve),
            &unknown,
        );
        assert_eq!(
            pairs(&found)[2..],
            [("heptamer", "CACAGTG"), ("spacer", ""), ("nonamer", "")]
        );
        let one_side = GeneSides {
            spacers: Spacers {
                before: Some(Twelve),
                after: None,
            },
            bases: (0, 0),
        };
        let found = cut(
            GeneType::D,
            &FlankMode::all_rss(),
            (Twelve, Twelve),
            &one_side,
        );
        let values: Vec<&str> = found.iter().map(|(_, value)| value.as_str()).collect();
        assert_eq!(
            values,
            [
                "GGTTTTTGT",
                "cccccccccccc",
                "CACTGTG",
                "GGGGCCCCGGGG",
                "CACAGTG",
                "",
                ""
            ]
        );
    }

    /// The columns are those of the gene type and of what was asked for,
    /// in one order, whatever order the parts were named in.
    #[test]
    fn the_columns_follow_from_the_gene_type_and_the_parts_asked_for() {
        let columns = |gene, selected: &[RssElement]| {
            Layout::of(gene, &FlankMode::Rss(selected.to_vec()), 13).columns()
        };
        assert_eq!(
            columns(GeneType::V, &[Heptamer]),
            ["prefix", "sequence", "heptamer"]
        );
        assert_eq!(
            columns(GeneType::V, &[SpacerPart]),
            ["prefix", "sequence", "spacer"]
        );
        assert_eq!(
            columns(GeneType::V, &[Nonamer, Heptamer, SpacerPart, Heptamer]),
            ["prefix", "sequence", "heptamer", "spacer", "nonamer"]
        );
        assert_eq!(
            columns(GeneType::J, &[Heptamer]),
            ["sequence", "heptamer", "suffix"]
        );
        assert_eq!(
            columns(GeneType::J, &[Nonamer, Heptamer, SpacerPart]),
            ["sequence", "heptamer", "spacer", "nonamer", "suffix"]
        );
        assert_eq!(columns(GeneType::D, &[Heptamer]).len(), 7);
        for gene in [GeneType::V, GeneType::D, GeneType::J] {
            let layout = Layout::of(gene, &FlankMode::Extension(10), 13);
            assert_eq!(layout.columns(), ["prefix", "sequence", "suffix"]);
            assert_eq!(
                layout.length_columns(),
                [(0, "prefix_len"), (2, "suffix_len")]
            );
            assert!(layout.sides_by_spacer().is_empty());
        }
        // Only where the spacer or the nonamer is reported does anything
        // depend on the length of the spacer.
        let by_spacer = |gene, selected: &[RssElement]| {
            Layout::of(gene, &FlankMode::Rss(selected.to_vec()), 13).sides_by_spacer()
        };
        assert!(by_spacer(GeneType::V, &[Heptamer]).is_empty());
        assert_eq!(by_spacer(GeneType::V, &[Nonamer]), [Side::After]);
        assert_eq!(by_spacer(GeneType::J, &[SpacerPart]), [Side::Before]);
        assert_eq!(by_spacer(GeneType::D, &[Heptamer]), Side::BOTH);
        assert!(Layout::of(GeneType::V, &FlankMode::all_rss(), 13)
            .length_columns()
            .is_empty());
    }

    /// A number of bases is reported on the sides with a signal, and the
    /// bases of `--far-side-bases` on the other.
    #[test]
    fn a_number_of_bases_is_cut_on_the_sides_of_the_signal() {
        use Spacer::Twelve;
        let sides = GeneSides {
            spacers: Spacers::default(),
            bases: (9, 7),
        };
        let lengths = |gene| -> (usize, usize) {
            let found = cut(gene, &FlankMode::Extension(9), (Twelve, Twelve), &sides);
            (found[0].1.len(), found[2].1.len())
        };
        // The far side has the 5 bases the layout was made with.
        assert_eq!(lengths(GeneType::V), (5, 7));
        assert_eq!(lengths(GeneType::J), (9, 5));
        assert_eq!(lengths(GeneType::D), (9, 7));
        let found = cut(
            GeneType::D,
            &FlankMode::Extension(9),
            (Twelve, Twelve),
            &sides,
        );
        assert_eq!(pairs(&found)[0], ("prefix", "ccCACTGTG"));
        assert_eq!(pairs(&found)[2], ("suffix", "CACAGTG"));
    }

    /// What lies outside the read is not there: a part is cut short, or
    /// empty, and no place of any read stops the cutting.
    #[test]
    fn parts_outside_the_read_are_cut_short_or_empty() {
        let read = "ACGTACGTAC".repeat(3);
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 13);
        let sides = known(Spacer::Twelve, Spacer::TwentyThree);
        // The allele at 2..6: two bases before it, 24 after it.
        assert_eq!(
            layout.cut(&read, 2, 6, &sides),
            ["", "", "AC", "GTAC", "GTACACG", "TACGTACACGTACGTAC", ""]
        );
        // At the very start, at the very end, and outside the read.
        assert_eq!(layout.cut(&read, 0, 4, &sides)[..4], ["", "", "", "ACGT"]);
        assert_eq!(layout.cut(&read, 26, 30, &sides)[3..], ["GTAC", "", "", ""]);
        assert!(layout
            .cut(&read, 40, 50, &sides)
            .iter()
            .enumerate()
            .all(|(at, value)| value.is_empty() || at < 3));
        assert_eq!(layout.cut("", 0, 0, &sides), [""; 7]);
        // Letters of more than one byte are never cut in two.
        let hostile = "ééACGTéé";
        let far = Layout::of(GeneType::V, &FlankMode::all_rss(), 3);
        let found = far.cut(hostile, 4, 8, &sides);
        assert_eq!(found[0], "é");
        assert_eq!(found[1], "ACGT");
        assert_eq!(found[2], "éé");
    }

    /// `--read-border` keeps clear what is reported, as far as it
    /// reaches from the gene on the sides of its signals.
    #[test]
    fn the_reach_is_the_end_of_the_outermost_part_that_is_reported() {
        use Spacer::{Twelve, TwentyThree};
        let reach = |gene, selected: &[RssElement], sides: &GeneSides| {
            Layout::of(gene, &FlankMode::Rss(selected.to_vec()), 13).reach(sides)
        };
        let heavy = known(TwentyThree, TwentyThree);
        assert_eq!(reach(GeneType::V, &[Heptamer], &heavy), (0, 7));
        assert_eq!(reach(GeneType::V, &[SpacerPart], &heavy), (0, 30));
        assert_eq!(reach(GeneType::J, &[Heptamer, Nonamer], &heavy), (39, 0));
        // The same parts of a signal with 12 bases end 11 bases earlier.
        let short = known(Twelve, Twelve);
        assert_eq!(reach(GeneType::V, &[SpacerPart], &short), (0, 19));
        assert_eq!(reach(GeneType::J, &[Heptamer, Nonamer], &short), (28, 0));
        assert_eq!(reach(GeneType::D, &[Heptamer], &short), (28, 28));
        assert_eq!(
            reach(GeneType::D, &[], &known(Twelve, TwentyThree)),
            (28, 39)
        );
        // What is not cut reaches nowhere: with a spacer that is not
        // known, the heptamer is all that is reported.
        assert_eq!(
            reach(GeneType::V, &[SpacerPart], &GeneSides::default()),
            (0, 0)
        );
        assert_eq!(reach(GeneType::D, &[], &GeneSides::default()), (7, 7));
        // A number of bases, each side with its own.
        let sides = GeneSides {
            spacers: Spacers::default(),
            bases: (4, 11),
        };
        let bases = |gene| Layout::of(gene, &FlankMode::Extension(11), 13).reach(&sides);
        assert_eq!(bases(GeneType::V), (0, 11));
        assert_eq!(bases(GeneType::J), (4, 0));
        assert_eq!(bases(GeneType::D), (4, 11));
        // The numbers are those of the columns: the bases that are cut.
        let (read, start, end) = read(Twelve, TwentyThree);
        let layout = Layout::of(GeneType::D, &FlankMode::all_rss(), 13);
        let sides = known(Twelve, TwentyThree);
        let found = layout.cut(&read, start, end, &sides);
        let length = |columns: std::ops::Range<usize>| -> usize {
            found[columns].iter().map(String::len).sum()
        };
        assert_eq!((length(0..3), length(4..7)), layout.reach(&sides));
    }

    #[test]
    fn the_parts_of_the_signal_are_named_as_the_columns_are() {
        assert_eq!("nonamer".parse::<RssElement>().unwrap(), Nonamer);
        assert_eq!(Nonamer.column(), "nonamer");
        let said = "banana".parse::<RssElement>().unwrap_err().to_string();
        assert!(
            said.contains("'banana' is no part of the recombination signal"),
            "{said}"
        );
        assert_eq!(Spacer::of_bases(12), Some(Spacer::Twelve));
        assert_eq!(Spacer::of_bases(23), Some(Spacer::TwentyThree));
        assert_eq!(Spacer::of_bases(13), None);
    }
}
