//! The flanks of the alleles: what the reads show before and after them.
//!
//! An allele is never looked for by itself. It is looked for together
//! with the bases the reads show around it, which says where it starts
//! and ends, and, for a short allele, that the place is its gene at all:
//! a D allele of sixteen bases lies somewhere in most reads by chance,
//! the same allele between its recombination signals does not.
//!
//! Every allele comes by its flanks in the first of these ways that
//! gives any:
//!
//! 1. **Its own reads.** The reads that hold the allele unchanged are
//!    sorted into versions of its flanks ([`versions`]).
//! 2. **Its gene.** The versions over the reads that hold any allele of
//!    its gene unchanged: an allele that no donor of the plate carries
//!    lies where the other alleles of its gene lie.
//! 3. **Reads that are near it.** A read that holds no allele unchanged
//!    counts for the allele nearest to it ([`locate`]), within
//!    [`ExtensionSettings::max_distance`] and within what chance allows
//!    for an allele of that length. Then, again, the reads near the
//!    other alleles of its gene.
//! 4. **Its nearest relative.** The flanks most reads show around the
//!    allele that is nearest in sequence, among the alleles the reads
//!    gave flanks, to the first allele of the gene that has none.
//!
//! Ways 2 and 4 lend an allele flanks that no read was seen to give it;
//! they can be switched off ([`ExtensionSettings::lend`]). An allele
//! without flanks is not searched.
//!
//! An entry that is a piece of a longer entry of its gene
//! ([`super::junction::pieces`]) is not among the alleles given here: what follows
//! it in a read is the gene, not a flank.
//!
//! Reads that hold an allele unchanged and go on with bases of its gene,
//! where the flank has not begun yet, are reads of a longer sequence.
//! They count in none of these ways ([`super::junction`]). In reads that
//! are near an allele the flank is taken from where the flanks of most
//! other genes begin, if that is within a few bases of its end.
//!
//! Reads that hold an allele unchanged but agree on no bases beside it
//! (reads cut to the gene, or reads in which every molecule has other
//! bases there) give it no flanks either. Such an allele is named
//! ([`Flanks::no_agreement`]): the flanks of another gene need not fit
//! its reads, and what helps is a run without flanks.
//!
//! **What guards the flanks.** A flank learned from reads that do not
//! show the allele is a flank of something else, so the reads that count
//! are limited by what chance can do ([`crate::align::chance`]):
//!
//! * A read near an allele counts only with one difference fewer than
//!   chance allows at the length of the allele. One sequencing error in
//!   a read of another sequence does then not bring it within reach.
//! * An allele so short that a single error can turn another sequence
//!   into it (chance allows it no difference) is *watched*: the reads
//!   that hold it unchanged in some flanks count only if they are not
//!   too few beside the reads that show, in the same flanks, a sequence
//!   one difference away: those are not more than [`ERROR_RATIO`] times
//!   as many, in the plate as a whole or in any one donor. Otherwise
//!   they are those reads with an error, and say nothing about where
//!   the allele lies.
//!
//! The result does not depend on the order of the reads.

pub mod contexts;
pub mod learn;
pub mod locate;
mod seen;
pub mod table;
pub mod versions;

pub use self::learn::learn_flanks;
#[cfg(test)]
use self::learn::nearest_relative;
pub use self::table::{load_subjects, save_subjects};
use self::versions::{Version, VersionSettings};
use super::junction::TwoEnds;
use super::said::Note;
use crate::seq::Allele;

/// A read near an allele counts, unless told otherwise, with one
/// difference in so many bases of the allele.
pub const BASES_PER_DIFFERENCE: usize = 20;

/// A read further from an allele than one difference in so many of its
/// bases is not looked for, whatever is asked for. The search cuts an
/// allele into one piece more than the differences allowed and looks for
/// the pieces unchanged ([`locate`]). Pieces shorter than this
/// lie in every read by chance, and every read then has to be laid
/// against every allele: on the example plate the search took 1 s with
/// one difference in 10 bases and 238 s with one in 7.
pub const FEWEST_BASES_PER_DIFFERENCE: usize = 10;

/// The most differences at which a read that holds no allele unchanged
/// counts for an allele of `length` bases: what was asked for (one
/// difference in [`BASES_PER_DIFFERENCE`] bases if nothing was), never
/// more than one difference in [`FEWEST_BASES_PER_DIFFERENCE`] bases,
/// and one fewer than chance allows at that length (`chance`; none
/// where chance allows nothing).
pub(super) fn tolerance_of(length: usize, asked: Option<usize>, chance: Option<usize>) -> usize {
    asked
        .unwrap_or(length / BASES_PER_DIFFERENCE)
        .min(length / FEWEST_BASES_PER_DIFFERENCE)
        .min(within_chance(chance))
}

/// One difference fewer than chance produces (`chance`); none where
/// chance allows nothing.
fn within_chance(chance: Option<usize>) -> usize {
    chance.map_or(0, |limit| limit.saturating_sub(1))
}

/// Whether reads near an allele of `length` bases are looked for with
/// fewer differences than were asked for because more is not looked for
/// ([`FEWEST_BASES_PER_DIFFERENCE`]), and not because chance allows no
/// more.
pub(super) fn held_back(length: usize, asked: Option<usize>, chance: Option<usize>) -> bool {
    asked.is_some_and(|asked| {
        asked.min(within_chance(chance)) > length / FEWEST_BASES_PER_DIFFERENCE
    })
}

/// Reads that hold a watched allele unchanged are taken for reads of
/// another sequence with an error when that sequence has more than this
/// many times their number, in the same flanks. Chosen: one given error
/// is seen in about one read of a thousand; a donor that carries both
/// sequences shows the rarer in far more than one read of fifty.
pub const ERROR_RATIO: u64 = 50;

/// How the flanks of the alleles are learned.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtensionSettings {
    /// Bases taken before an allele.
    pub forward: usize,
    /// Bases taken after an allele.
    pub reverse: usize,
    /// Largest number of differences at which a read that holds no allele
    /// unchanged still counts for the allele nearest to it. `None`: one
    /// difference in [`BASES_PER_DIFFERENCE`] bases of the allele. Never
    /// more than one difference in [`FEWEST_BASES_PER_DIFFERENCE`] bases,
    /// and never more than chance allows.
    pub max_distance: Option<usize>,
    /// How the reads of an allele are sorted into versions of its flanks.
    pub versions: VersionSettings,
    /// Give an allele that the reads gave no flanks those of its gene,
    /// or of its nearest relative.
    pub lend: bool,
}

/// How an allele came by its flanks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Source {
    /// Reads hold it unchanged.
    Reads,
    /// Reads hold another allele of its gene unchanged.
    Gene,
    /// Reads that hold no allele unchanged are nearest to it.
    NearReads,
    /// Such reads are nearest to another allele of its gene.
    GeneNearReads,
    /// Its nearest relative in another gene has flanks.
    Relative,
    /// The run records no flanks.
    NoFlanks,
}

impl Source {
    const ALL: [Source; 6] = [
        Source::Reads,
        Source::Gene,
        Source::NearReads,
        Source::GeneNearReads,
        Source::Relative,
        Source::NoFlanks,
    ];

    /// The word written to the table of flanks.
    pub fn word(self) -> &'static str {
        match self {
            Source::Reads => "reads",
            Source::Gene => "gene",
            Source::NearReads => "near reads",
            Source::GeneNearReads => "near reads of the gene",
            Source::Relative => "relative",
            Source::NoFlanks => "none",
        }
    }

    fn of_word(word: &str) -> Option<Source> {
        Source::ALL.into_iter().find(|source| source.word() == word)
    }
}

/// An allele in one version of its flanks: one sequence of the search
/// database.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Subject {
    /// The name in the search database: the name of the allele, `.f` and
    /// the number of the version.
    pub name: String,
    /// The name of the allele.
    pub allele: String,
    pub prefix: String,
    pub suffix: String,
    /// Number of reads that show these flanks (around the allele itself,
    /// its gene or its relative).
    pub reads: u32,
    pub source: Source,
}

impl Subject {
    fn new(allele: &Allele, number: usize, version: &Version, source: Source) -> Self {
        Subject {
            name: format!("{}.f{number}", allele.name),
            allele: allele.name.clone(),
            prefix: version.prefix.clone(),
            suffix: version.suffix.clone(),
            reads: version.reads,
            source,
        }
    }

    /// `prefix + allele + suffix`.
    pub fn sequence(&self, allele: &str) -> String {
        format!("{}{allele}{}", self.prefix, self.suffix)
    }
}

/// The alleles with their flanks, and what there is to say about how
/// they were found.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Flanks {
    /// In the order of the alleles; the versions of one allele follow
    /// one another, the one with most reads first.
    pub subjects: Vec<Subject>,
    /// Names of the alleles that are not searched: nothing gave them
    /// flanks.
    pub left_out: Vec<String>,
    /// Names of the watched alleles whose own reads were taken for reads
    /// of another sequence with an error.
    pub errors_of_others: Vec<String>,
    /// The alleles that at least [`versions::MIN_READS`] reads hold unchanged and
    /// that are nonetheless searched with the flanks of another gene, or
    /// not at all: the reads that hold one of them do not agree on the
    /// bases beside it. Each with the number of those reads. A read that
    /// holds an allele so short that it lies in reads by chance says
    /// nothing, so such alleles are not among them.
    pub no_agreement: Vec<(String, usize)>,
    /// The genes whose end the reads show in two places, and which of
    /// them was taken.
    pub two_ends: Vec<TwoEnds>,
    /// What there is to say about how the flanks were found, in the
    /// order in which it is said.
    pub notes: Vec<Note>,
}

/// The subjects of a run that records no flanks: every allele by itself.
pub fn without_flanks(db: &[Allele]) -> Flanks {
    let bare = Version {
        prefix: String::new(),
        suffix: String::new(),
        reads: 0,
    };
    Flanks {
        subjects: db
            .iter()
            .map(|allele| Subject::new(allele, 1, &bare, Source::NoFlanks))
            .collect(),
        notes: vec![Note::info(
            "No flanks asked for (--flank-before 0 --flank-after 0): the alleles are searched as they are",
        )],
        ..Flanks::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::discover::alleles::messages::flanks::no_agreement_message;
    use crate::commands::discover::alleles::plate::ReadBases;
    use crate::error::Result;
    use crate::seq::dna::reverse_complement;

    const RULES: VersionSettings = VersionSettings {
        max_variation: 0.15,
        min_share: 0.05,
    };

    fn settings(flank: usize) -> ExtensionSettings {
        ExtensionSettings {
            forward: flank,
            reverse: flank,
            max_distance: None,
            versions: RULES,
            lend: true,
        }
    }

    /// Two genes of forty bases; `A` has two alleles one base apart.
    fn db() -> Vec<Allele> {
        vec![
            Allele::new("A*01", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATGCA"),
            Allele::new("A*02", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATCCA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ]
    }

    const BEFORE_A: &str = "ACGTTGCAAG";
    const AFTER_A: &str = "TTGACCATGG";
    const BEFORE_B: &str = "CCTGAAGTCC";
    const AFTER_B: &str = "GGATACTTGA";

    fn read(before: &str, allele: &str, after: &str) -> String {
        format!("TT{before}{allele}{after}GG")
    }

    /// The flanks of the alleles, from reads held at once.
    fn learn_flanks(
        db: &[Allele],
        reads: &[String],
        settings: &ExtensionSettings,
    ) -> Result<Flanks> {
        learn_flanks_of_donors(db, &[reads], settings)
    }

    /// The flanks of the alleles, from the reads of several donors.
    fn learn_flanks_of_donors(
        db: &[Allele],
        donors: &[&[String]],
        settings: &ExtensionSettings,
    ) -> Result<Flanks> {
        let reads: Vec<ReadBases> = (0..)
            .zip(donors)
            .flat_map(|(donor, reads)| reads.iter().map(move |bases| ReadBases { donor, bases }))
            .collect();
        super::learn_flanks(db, &[], settings, |each| each(&reads))
    }

    fn flanks_of<'a>(flanks: &'a Flanks, allele: &str) -> Vec<(&'a str, &'a str, Source)> {
        flanks
            .subjects
            .iter()
            .filter(|s| s.allele == allele)
            .map(|s| (s.prefix.as_str(), s.suffix.as_str(), s.source))
            .collect()
    }

    #[test]
    fn an_allele_has_the_flanks_its_reads_show() {
        let db = db();
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 5];
        // On the other strand.
        reads.push(reverse_complement(&reads[0]).unwrap());
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_A, AFTER_A, Source::Reads)]
        );
        assert_eq!(
            flanks_of(&flanks, "B*01"),
            [(BEFORE_B, AFTER_B, Source::Reads)]
        );
        let first = &flanks.subjects[0];
        assert_eq!((first.name.as_str(), first.reads), ("A*01.f1", 6));
        assert_eq!(
            first.sequence(&db[0].sequence),
            format!("{BEFORE_A}{}{AFTER_A}", db[0].sequence)
        );
        // The result does not depend on the order of the reads.
        reads.reverse();
        assert_eq!(flanks, learn_flanks(&db, &reads, &settings(10)).unwrap());
    }

    #[test]
    fn an_allele_no_read_shows_takes_the_flanks_of_its_gene() {
        let db = db();
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 5];
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_A, AFTER_A, Source::Gene)]
        );
        assert!(flanks.left_out.is_empty());
        // Not when flanks are not lent.
        let own = ExtensionSettings {
            lend: false,
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &own).unwrap();
        assert_eq!(flanks_of(&flanks, "A*02"), []);
        assert_eq!(flanks.left_out, ["A*02"]);
    }

    #[test]
    fn a_gene_no_read_holds_unchanged_is_learned_from_the_reads_near_it() {
        let db = db();
        // The donors carry an allele of A that is one base from A*01 and
        // two from A*02.
        let carried = db[0].sequence.replacen("GTTAGC", "GTTTGC", 1);
        let mut reads = vec![read(BEFORE_A, &carried, AFTER_A); 5];
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        // Forty bases allow two differences by their length.
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_A, AFTER_A, Source::NearReads)]
        );
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_A, AFTER_A, Source::GeneNearReads)]
        );
        // With exact reads only, the gene takes the flanks of its nearest
        // relative.
        let exact = ExtensionSettings {
            max_distance: Some(0),
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &exact).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
    }

    #[test]
    fn reads_that_agree_on_no_flanks_give_none_and_the_allele_is_named() {
        let db = db();
        // Five reads hold A*01, every one of them between other bases.
        let other = [
            "AAAAAAAAAA",
            "CCCCCCCCCC",
            "GGGGGGGGGG",
            "TTTTTTTTTT",
            "ACACACACAC",
        ];
        let between = |reads: usize| -> Vec<String> {
            (0..reads)
                .map(|i| read(other[i], &db[0].sequence, other[(i + 2) % 5]))
                .collect()
        };
        let mut reads = between(5);
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        // The gene takes the flanks of its relative; that reads hold its
        // allele is known, and how many.
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert_eq!(flanks.no_agreement, [("A*01".to_string(), 5)]);
        // The order of the reads decides nothing.
        reads.reverse();
        assert_eq!(flanks, learn_flanks(&db, &reads, &settings(10)).unwrap());

        // Two reads may show anything: that they agree on nothing says
        // nothing.
        let mut reads = between(2);
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert!(flanks.no_agreement.is_empty());

        // Reads that were cut to the gene: no allele has flanks, none is
        // searched, and the reads that hold them are counted.
        let mut reads = vec![db[0].sequence.clone(); 4];
        reads.extend(vec![db[2].sequence.clone(); 3]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.subjects.is_empty());
        assert_eq!(flanks.left_out, ["A*01", "A*02", "B*01"]);
        assert_eq!(
            flanks.no_agreement,
            [("A*01".to_string(), 4), ("B*01".to_string(), 3)]
        );
        assert_eq!(
            no_agreement_message(&flanks.no_agreement),
            "Reads hold 2 alleles unchanged, but the reads that hold one of them do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: A*01 (4 reads), B*01 (3 reads)."
        );
        assert_eq!(
            no_agreement_message(&flanks.no_agreement[1..]),
            "Reads hold 1 allele unchanged, but the reads that hold it do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: B*01 (3 reads)."
        );
    }

    #[test]
    fn a_read_near_an_allele_counts_within_what_is_asked_for_and_what_can_be_looked_for() {
        // Nothing asked for: one difference in 20 bases.
        assert_eq!(tolerance_of(296, None, Some(97)), 14);
        assert_eq!(tolerance_of(40, None, Some(7)), 2);
        // What is asked for, to one difference in 10 bases at most.
        assert_eq!(tolerance_of(296, Some(3), Some(97)), 3);
        assert_eq!(tolerance_of(296, Some(29), Some(97)), 29);
        assert_eq!(tolerance_of(296, Some(40), Some(97)), 29);
        assert_eq!(tolerance_of(296, Some(0), Some(97)), 0);
        // And always one fewer than chance allows: a short allele
        // learns from unchanged reads only.
        assert_eq!(tolerance_of(21, Some(5), Some(1)), 0);
        assert_eq!(tolerance_of(24, Some(5), Some(2)), 1);
        assert_eq!(tolerance_of(16, Some(5), Some(0)), 0);
        assert_eq!(tolerance_of(12, Some(5), None), 0);

        // An allele is held back when more was asked for than is looked
        // for, and chance would have allowed it.
        assert!(held_back(296, Some(40), Some(97)));
        assert!(!held_back(296, Some(29), Some(97)));
        assert!(!held_back(296, None, Some(97)));
        // Where chance allows no more than is looked for, chance is the
        // reason and nothing is said.
        assert!(!held_back(24, Some(5), Some(2)));
        assert!(!held_back(12, Some(5), None));
        assert!(!held_back(9, Some(5), None));
    }

    #[test]
    fn the_nearest_relative_is_the_nearest_in_sequence() {
        let db = vec![
            Allele::new("A*01", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATGCA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
            // Three bases from A*01.
            Allele::new("C*01", "GATTACAGATTAGACCGTTAGGTAGGCTAACGGTGATGCA"),
            Allele::new("D*01", "GATTACAGATTAGACCGTTAGGTAGGCTAACGGTGATGCA"),
        ];
        assert_eq!(nearest_relative(&db, 0, &[1, 2, 3]), Some(2));
        assert_eq!(nearest_relative(&db, 0, &[1]), Some(1));
        assert_eq!(nearest_relative(&db, 0, &[]), None);
    }

    #[test]
    fn a_short_allele_does_not_learn_from_reads_near_it() {
        // Sixteen bases: chance allows no difference.
        let db = vec![
            Allele::new("D1*01", "GGTATAACTGGAACTA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ];
        let carried = "GGTATAACCGGAACTA";
        let mut reads = vec![read(BEFORE_A, carried, AFTER_A); 50];
        reads.extend(vec![read(BEFORE_B, &db[1].sequence, AFTER_B); 4]);
        let wide = ExtensionSettings {
            max_distance: Some(3),
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &wide).unwrap();
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
    }

    #[test]
    fn reads_of_another_sequence_with_an_error_give_a_short_allele_no_flanks() {
        let db = vec![
            Allele::new("D1*01", "GGTATAACTGGAACTA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ];
        // Somewhere else on the plate lies a sequence one base from the
        // allele, in many reads; a few of them show the allele itself.
        let elsewhere = "GGTATAACCGGAACTA";
        let mut reads = vec![read(BEFORE_A, elsewhere, AFTER_A); 400];
        reads.extend(vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 4]);
        reads.extend(vec![read(BEFORE_B, &db[1].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(flanks.errors_of_others, ["D1*01"]);
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        // Where the allele itself is what most reads show, its reads count.
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 400];
        reads.extend(vec![read(BEFORE_A, elsewhere, AFTER_A); 40]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.errors_of_others.is_empty());
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_A, AFTER_A, Source::Reads)]
        );
    }

    #[test]
    fn a_rare_short_allele_is_learned_from_the_donor_that_carries_it() {
        let db = vec![
            Allele::new("D1*01", "GGTATAACTGGAACTA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ];
        // Sixty donors carry a sequence one base from the allele, and
        // one of them the allele as well.
        let common = vec![read(BEFORE_A, "GGTATAACCGGAACTA", AFTER_A); 40];
        let rare = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 40];
        let both = [common.clone(), rare.clone()].concat();
        let mut donors: Vec<&[String]> = vec![&common; 59];
        donors.push(&both);
        let flanks = learn_flanks_of_donors(&db, &donors, &settings(10)).unwrap();
        assert!(flanks.errors_of_others.is_empty());
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_A, AFTER_A, Source::Reads)]
        );
        // One read of the allele in each of forty donors is what errors
        // look like: no donor shows the allele by itself, and together
        // they are one read in 60.
        let one_in_forty = [vec![common[0].clone(); 60], vec![rare[0].clone()]].concat();
        let donors: Vec<&[String]> = vec![&one_in_forty; 40];
        let flanks = learn_flanks_of_donors(&db, &donors, &settings(10)).unwrap();
        assert_eq!(flanks.errors_of_others, ["D1*01"]);
    }

    #[test]
    fn nothing_is_searched_by_itself() {
        let db = db();
        // No read shows anything of the database.
        let reads = vec!["ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_string(); 9];
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.subjects.is_empty());
        assert_eq!(flanks.left_out, ["A*01", "A*02", "B*01"]);
        // A run that records no flanks searches the alleles as they are.
        let bare = without_flanks(&db);
        assert_eq!(bare.subjects.len(), 3);
        assert_eq!(bare.subjects[1].name, "A*02.f1");
        assert_eq!(bare.subjects[1].sequence(&db[1].sequence), db[1].sequence);
    }
}
