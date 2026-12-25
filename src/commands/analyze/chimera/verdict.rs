//! The answer for a sequence: is it a chimera?
//!
//! What was found of it is held against the [`Rules`], one after the
//! other, and the first that decides is the [`Cause`] of the answer. The
//! same rules say what holds in a single well ([`Rules::in_well`]) and
//! what holds of the sequence, over all its donors ([`Rules::judge`]).
//! The sentence that says why is written from the cause.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use super::hmm::Mutation;
use super::join::{Join, Joined};
use super::words::{chance, donors, percent};
use crate::commands::analyze::wells::MUCH_MORE;
use crate::stats::descriptive::median;

/// The answer for a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Answer {
    Yes,
    No,
    Unclear,
}

impl Answer {
    pub fn label(self) -> &'static str {
        match self {
            Answer::Yes => "yes",
            Answer::No => "no",
            Answer::Unclear => "unclear",
        }
    }
}

/// What decides the answer for a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Cause {
    /// In no well is it built like a join of two sequences with more
    /// reads.
    NoJoin,
    /// It is in a well without two sequences it could be joined from.
    OnItsOwn,
    /// It has as many reads beside the rarer of its two as an allele.
    ReadsOfAnAllele,
    /// It has more reads beside the rarer of its two than a chimera
    /// usually has, and fewer than an allele.
    ReadsBetween,
    /// Copying errors explain its bases as well as a join does.
    BasesUndecided,
    /// It is in a well without two sequences it could be joined from,
    /// and whether its reads there are its own cannot be told.
    PerhapsOnItsOwn,
    /// Everything that is asked says chimera.
    AllAgree,
}

impl Cause {
    pub fn answer(self) -> Answer {
        match self {
            Cause::NoJoin | Cause::OnItsOwn | Cause::ReadsOfAnAllele => Answer::No,
            Cause::ReadsBetween | Cause::BasesUndecided | Cause::PerhapsOnItsOwn => Answer::Unclear,
            Cause::AllAgree => Answer::Yes,
        }
    }
}

/// What question 4 asks of the bases of a sequence that is built like a
/// chimera, in a well with its two.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bases {
    /// The least probability of a chimera that its bases must give
    /// (`--min-probability`). With 0 the bases are not asked.
    pub min_probability: f64,
    /// Whether a sequence a single base from one of the two is unclear
    /// whatever the probability. So it is with the mutation rates that
    /// CHMMera estimates from the sequence itself: under them the
    /// probability of such a sequence rises with the distance between
    /// its base of the one and its base of the other, and passes one
    /// half where the two lie about 150 bases apart, which tells nothing
    /// of how it was made. With the error rate of the plate a single
    /// base is weighed against how often the plate has a base wrong, and
    /// the probability decides.
    pub one_base_unclear: bool,
}

impl Bases {
    /// What the bases are asked with this least probability and these
    /// mutation rates.
    pub fn new(min_probability: f64, mutation: Mutation) -> Self {
        Bases {
            min_probability,
            one_base_unclear: min_probability > 0.0 && matches!(mutation, Mutation::Estimated(_)),
        }
    }

    /// Whether the bases leave unclear a sequence `apart` bases from the
    /// nearer of its two, to which the model gives `probability`.
    fn undecided(&self, apart: usize, probability: f64) -> bool {
        (self.one_base_unclear && apart <= 1) || probability < self.min_probability
    }
}

/// What a chimera has to be like.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rules {
    /// It has at most this share of the reads of the rarer of its two
    /// sequences. With twice the share or more it is an allele.
    pub max_ratio: f64,
    pub bases: Bases,
}

/// The donors of a sequence, by what each shows of it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Shown {
    /// Of every donor in which it could be a chimera, the join.
    pub joined: Vec<Joined>,
    /// The donors that have it in a well without two sequences it could
    /// be joined from, with reads that are its own.
    pub on_its_own: usize,
    /// The donors that have it only so, with so few reads that they can
    /// have come from another well,
    pub from_elsewhere: usize,
    /// and those of which it cannot be told whether they can.
    pub perhaps_from_elsewhere: usize,
    /// Whether one of those that have it on its own could have it as a
    /// chimera in another well.
    pub joined_beside: bool,
}

/// What the plate shows of one sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Verdict {
    pub cause: Cause,
    pub reason: String,
    /// The two sequences it could be joined from in most donors, by name.
    pub parents: Option<(String, String)>,
    /// The shared stretch of that pair, where it is longest.
    pub overlap: Option<usize>,
    /// The join in the donor where that stretch is longest.
    pub join: Option<Join>,
    /// Donors in which it could be a chimera of two sequences with more
    /// reads, and donors that have it without such two.
    pub donors: usize,
    pub other_donors: usize,
    /// Its reads beside those of the rarer of the two: the median over
    /// the donors in which it could be a chimera.
    pub parent_ratio: Option<f64>,
    /// How likely its bases are those of a chimera of sequences with more
    /// reads: the median over the same donors.
    pub probability: Option<f64>,
}

impl Rules {
    /// What decides for a sequence that is built like a chimera, with
    /// `ratio` of the reads of the rarer of its two, `apart` bases from
    /// the nearer of them, and `probability` of a chimera by its bases.
    fn weigh(&self, ratio: f64, apart: usize, probability: f64) -> Cause {
        if ratio >= 2.0 * self.max_ratio {
            Cause::ReadsOfAnAllele
        } else if ratio > self.max_ratio {
            Cause::ReadsBetween
        } else if self.bases.undecided(apart, probability) {
            Cause::BasesUndecided
        } else {
            Cause::AllAgree
        }
    }

    /// What holds for a sequence in one well, where `found` is the join
    /// it could be (`None` without two sequences it could be joined
    /// from).
    pub fn in_well(&self, found: Option<&Joined>) -> Answer {
        found
            .map_or(Cause::NoJoin, |found| {
                self.weigh(found.ratio, found.apart, found.probability)
            })
            .answer()
    }

    /// What holds of a sequence, from what its donors show of it.
    pub fn judge(&self, shown: &Shown) -> Verdict {
        let other_donors = shown.on_its_own + shown.from_elsewhere + shown.perhaps_from_elsewhere;
        let Some(pair) = Pair::of(&shown.joined) else {
            let cause = if shown.joined_beside {
                Cause::OnItsOwn
            } else {
                Cause::NoJoin
            };
            return Verdict {
                cause,
                reason: match cause {
                    Cause::OnItsOwn => alone_in_a_well(shown.on_its_own),
                    _ => NO_JOIN.to_string(),
                },
                parents: None,
                overlap: None,
                join: None,
                donors: 0,
                other_donors,
                parent_ratio: None,
                probability: None,
            };
        };
        let of_all = |value: fn(&Joined) -> f64| {
            median(&shown.joined.iter().map(value).collect::<Vec<f64>>())
        };
        let ratio = of_all(|found| found.ratio);
        let probability = of_all(|found| found.probability);
        let cause = if shown.on_its_own > 0 {
            Cause::OnItsOwn
        } else {
            match self.weigh(ratio, pair.nearest.apart, probability) {
                Cause::AllAgree if shown.perhaps_from_elsewhere > 0 => Cause::PerhapsOnItsOwn,
                cause => cause,
            }
        };
        Verdict {
            cause,
            reason: Reason {
                shown,
                pair: &pair,
                ratio,
                probability,
            }
            .of(cause),
            parents: Some((pair.start.to_string(), pair.end.to_string())),
            overlap: Some(pair.widest.overlap),
            join: Some(pair.widest.join.clone()),
            donors: shown.joined.len(),
            other_donors,
            parent_ratio: Some(ratio),
            probability: Some(probability),
        }
    }
}

/// The two sequences a sequence could be joined from in most donors.
struct Pair<'a> {
    start: &'a str,
    end: &'a str,
    /// The donor of the pair in which the shared stretch is longest.
    widest: &'a Joined,
    /// The donor of the pair in which the sequence is nearest to one of
    /// the two.
    nearest: &'a Joined,
}

impl<'a> Pair<'a> {
    /// The pair of most donors; of several, the first by name.
    fn of(joined: &'a [Joined]) -> Option<Self> {
        let mut pairs: BTreeMap<(&str, &str), Vec<&Joined>> = BTreeMap::new();
        for found in joined {
            pairs
                .entry((&found.start, &found.end))
                .or_default()
                .push(found);
        }
        let ((start, end), found) = pairs
            .into_iter()
            .min_by_key(|(names, found)| (Reverse(found.len()), *names))?;
        Some(Pair {
            start,
            end,
            widest: found.iter().min_by_key(|found| Reverse(found.overlap))?,
            nearest: found.iter().min_by_key(|found| found.apart)?,
        })
    }
}

/// What is said of a sequence that could be joined from two others in no
/// well.
const NO_JOIN: &str =
    "In no donor is it the start of one sequence with more reads joined to the end of another.";

/// The sentence that says why, from the numbers it names.
struct Reason<'a> {
    shown: &'a Shown,
    pair: &'a Pair<'a>,
    ratio: f64,
    probability: f64,
}

impl Reason<'_> {
    fn of(&self, cause: Cause) -> String {
        let two = format!("{} and {}", self.pair.start, self.pair.end);
        let ratio = percent(self.ratio);
        let because = match cause {
            Cause::NoJoin => NO_JOIN.to_string(),
            Cause::OnItsOwn => format!(
                "{} of its {} have it without two sequences with more reads that it could be joined from. A chimera is made from two sequences in the same well, so it exists on its own. In the other {} it could be joined from {two}; whether it is one there is in the column chimera_in_donor.",
                self.shown.on_its_own,
                donors(self.donors()),
                donors(self.shown.joined.len())
            ),
            Cause::ReadsOfAnAllele => format!(
                "It could be joined from {two}, which have more reads in {}, but it has {ratio} of the reads of the rarer of the two (the median). That is as much as an allele has, and more than a chimera reaches.",
                match self.donors() {
                    1 => "its donor".to_string(),
                    all => format!("all its {}", donors(all)),
                }
            ),
            Cause::ReadsBetween => format!(
                "It could be joined from {two}, which are in {} with more reads. It has {ratio} of the reads of the rarer of the two (the median): more than a chimera usually reaches, fewer than an allele usually has.",
                self.everywhere()
            ),
            Cause::BasesUndecided => format!(
                "{} But its bases do not decide. {}. From the bases alone the probability of a chimera is {}.",
                self.like_a_chimera(),
                self.how_near(),
                chance(self.probability)
            ),
            Cause::PerhapsOnItsOwn | Cause::AllAgree => format!(
                "{} Its bases agree: a join of two sequences of the donor explains them better than copying errors in one sequence do (probability of a chimera from the bases alone: {}).",
                self.like_a_chimera(),
                chance(self.probability)
            ),
        };
        because + &self.left_out()
    }

    /// The donors that count: all but those whose reads may be those of
    /// another well.
    fn donors(&self) -> usize {
        self.shown.joined.len() + self.shown.on_its_own
    }

    fn everywhere(&self) -> String {
        match self.donors() {
            1 => "its only donor".to_string(),
            all => format!("every one of its {}", donors(all)),
        }
    }

    fn like_a_chimera(&self) -> String {
        format!(
            "It starts like {} and ends like {}. Both are in {} with more reads, and it has {} of the reads of the rarer of the two (the median): the small share of a chimera.",
            self.pair.start,
            self.pair.end,
            self.everywhere(),
            percent(self.ratio)
        )
    }

    /// Why its bases do not say chimera: how close it is to one of the
    /// two.
    fn how_near(&self) -> String {
        let nearer = &self.pair.nearest.nearer;
        match self.pair.nearest.apart {
            1 => format!(
                "It differs from {nearer} at only 1 base: one copying error in {nearer} gives the same sequence, so its bases cannot tell a chimera from a copying error"
            ),
            apart @ (2 | 3) => format!(
                "It differs from {nearer} at only {apart} bases: {apart} copying errors in {nearer} give the same sequence, so its bases cannot tell a chimera from copying errors"
            ),
            _ => "Copying errors in one sequence with more reads explain its bases as well as a join of two does".to_string(),
        }
    }

    /// The donors that were left out of the count, and why.
    fn left_out(&self) -> String {
        let without = |count: usize| {
            format!(
                "{} more {} it without two such sequences, where another well has at least {MUCH_MORE} times its reads",
                donors(count),
                if count == 1 { "has" } else { "have" }
            )
        };
        let mut said = String::new();
        if self.shown.from_elsewhere > 0 {
            said += &format!(
                " {}, and they can have come from there (column plate_reads_could_come_from): this does not show that it exists on its own.",
                without(self.shown.from_elsewhere)
            );
        }
        if self.shown.perhaps_from_elsewhere > 0 {
            said += &format!(
                " {}. Whether they came from there or show that it exists on its own cannot be told without the indices of the wells (--indices).",
                without(self.shown.perhaps_from_elsewhere)
            );
        }
        said
    }
}

/// What is said of a sequence that no donor has with two sequences it
/// could be joined from in every well, but one has so in some well.
fn alone_in_a_well(alone: usize) -> String {
    format!(
        "{} it in a well without two sequences with more reads that it could be joined from. A chimera is made from two sequences in the same well, so it exists on its own. In another well of the same donor it could be joined from two; whether it is one there is in the column chimera_in_donor.",
        if alone == 1 {
            "Its donor has".to_string()
        } else {
            format!("Its {} have", donors(alone))
        }
    )
}

#[cfg(test)]
mod tests {
    use super::super::hmm::BASE_MUTATION;
    use super::*;

    /// What was found in every donor: a sequence that is four bases from
    /// the nearer of its two, unless `apart` says otherwise.
    fn joined_apart(found: &[(f64, f64)], apart: usize) -> Vec<Joined> {
        found
            .iter()
            .map(|&(ratio, probability)| Joined {
                start: "A*01".to_string(),
                end: "A*02".to_string(),
                overlap: 24,
                join: Join::default(),
                ratio,
                probability,
                nearer: "A*02".to_string(),
                apart,
            })
            .collect()
    }

    fn joined(found: &[(f64, f64)]) -> Vec<Joined> {
        joined_apart(found, 4)
    }

    /// The bases asked as by default, with the rates of CHMMera.
    const BASES: Bases = Bases {
        min_probability: 0.5,
        one_base_unclear: true,
    };

    fn rules(bases: Bases) -> Rules {
        Rules {
            max_ratio: 0.25,
            bases,
        }
    }

    /// The verdict on what was found in every donor, and donors that have
    /// it on its own.
    fn judged(joined: Vec<Joined>, on_its_own: usize, bases: Bases) -> Verdict {
        rules(bases).judge(&Shown {
            joined,
            on_its_own,
            ..Shown::default()
        })
    }

    #[test]
    fn one_answer_from_where_it_is_found_how_much_there_is_and_its_bases() {
        let judge = |found: &[(f64, f64)], alone| judged(joined(found), alone, BASES);
        // Everywhere with its two, a small share of them, and bases that
        // say chimera: a chimera.
        let chimera = judge(&[(0.03, 0.99), (0.05, 0.97), (0.04, 0.999)], 0);
        assert_eq!(chimera.cause.answer(), Answer::Yes);
        assert_eq!(
            chimera.parents,
            Some(("A*01".to_string(), "A*02".to_string()))
        );
        assert_eq!((chimera.donors, chimera.other_donors), (3, 0));
        assert_eq!(chimera.parent_ratio, Some(0.04));
        assert_eq!(chimera.probability, Some(0.99));
        assert!(
            chimera.reason.contains("every one of its 3 donors"),
            "{}",
            chimera.reason
        );
        // The same, but copying errors explain the bases as well.
        let close = judge(&[(0.03, 0.2), (0.05, 0.3)], 0);
        assert_eq!(close.cause.answer(), Answer::Unclear);
        assert!(
            close.reason.contains("Copying errors in one sequence")
                && close.reason.contains("25 %"),
            "{}",
            close.reason
        );
        // One base from one of the two: a single copying error gives the
        // same sequence, so with the rates of CHMMera it is unclear
        // whatever the model says.
        for probability in [0.2, 0.55, 0.99] {
            let one_base = judged(
                joined_apart(&[(0.03, probability), (0.05, probability)], 1),
                0,
                BASES,
            );
            assert_eq!(one_base.cause.answer(), Answer::Unclear, "{probability}");
            assert!(
                one_base.reason.contains(
                    "It differs from A*02 at only 1 base: one copying error in A*02 gives"
                ),
                "{}",
                one_base.reason
            );
        }
        // Two bases from it: the bases may decide.
        let two_bases = judged(joined_apart(&[(0.03, 0.99)], 2), 0, BASES);
        assert_eq!(two_bases.cause.answer(), Answer::Yes);
        // With the error rate of the plate the probability decides for a
        // single base too, and with no least probability the bases are
        // not asked.
        let one_base = joined_apart(&[(0.03, 0.99)], 1);
        let plate = Bases::new(0.5, Mutation::Given(0.005));
        assert_eq!(judged(one_base, 0, plate).cause.answer(), Answer::Yes);
        let low = joined_apart(&[(0.03, 0.2)], 1);
        assert_eq!(
            judged(low.clone(), 0, plate).cause.answer(),
            Answer::Unclear
        );
        let not_asked = Bases::new(0.0, Mutation::Estimated(BASE_MUTATION));
        assert_eq!(judged(low, 0, not_asked).cause.answer(), Answer::Yes);
        assert_eq!(Bases::new(0.5, Mutation::Estimated(BASE_MUTATION)), BASES);
        // One donor has it without the two: it exists on its own.
        let alone = judge(&[(0.03, 0.99), (0.05, 0.99)], 1);
        assert_eq!(alone.cause.answer(), Answer::No);
        assert!(
            alone.reason.starts_with("1 of its 3 donors"),
            "{}",
            alone.reason
        );
        // As many reads as the two: an allele beside two others, whatever
        // the bases say.
        assert_eq!(
            judge(&[(0.8, 0.99), (0.9, 0.99)], 0).cause.answer(),
            Answer::No
        );
        // Between the two amounts nothing is said.
        assert_eq!(
            judge(&[(0.3, 0.99), (0.4, 0.99)], 0).cause.answer(),
            Answer::Unclear
        );
        // Never a join: no chimera, and no two sequences to name.
        let never = judge(&[], 4);
        assert_eq!(never.cause.answer(), Answer::No);
        assert_eq!(
            (never.parents, never.parent_ratio, never.probability),
            (None, None, None)
        );
    }

    #[test]
    fn in_a_well_the_same_things_decide() {
        let one = |ratio, probability, apart| joined_apart(&[(ratio, probability)], apart);
        let in_well = |found: &[Joined]| rules(BASES).in_well(found.first());
        assert_eq!(in_well(&one(0.04, 0.9, 4)), Answer::Yes);
        assert_eq!(in_well(&one(0.04, 0.2, 4)), Answer::Unclear);
        assert_eq!(in_well(&one(0.04, 0.9, 1)), Answer::Unclear);
        assert_eq!(in_well(&one(0.3, 0.9, 4)), Answer::Unclear);
        assert_eq!(in_well(&one(0.6, 0.9, 4)), Answer::No);
        assert_eq!(in_well(&[]), Answer::No);
        let plate = Bases::new(0.5, Mutation::Given(0.005));
        assert_eq!(rules(plate).in_well(one(0.04, 0.9, 1).first()), Answer::Yes);
    }

    #[test]
    fn a_few_reads_from_another_well_do_not_show_that_it_exists_on_its_own() {
        let ten = [(0.06, 0.99); 10];
        let with = |on_its_own, from_elsewhere, perhaps_from_elsewhere, found: &[(f64, f64)]| {
            rules(BASES).judge(&Shown {
                joined: joined(found),
                on_its_own,
                from_elsewhere,
                perhaps_from_elsewhere,
                joined_beside: false,
            })
        };
        // They can have come from another well: the ten decide, and the
        // reason says who was left out.
        let one = with(0, 1, 0, &ten);
        assert_eq!(one.cause, Cause::AllAgree);
        assert_eq!((one.donors, one.other_donors), (10, 1));
        assert!(
            one.reason.contains("every one of its 10 donors")
                && one
                    .reason
                    .contains("1 donor more has it without two such sequences"),
            "{}",
            one.reason
        );
        // It cannot be told whether they can: nor can the answer be.
        let one = with(0, 0, 1, &ten);
        assert_eq!(one.cause.answer(), Answer::Unclear);
        assert!(one.reason.contains("(--indices)"), "{}", one.reason);
        // Where the ten say something else, that stands.
        assert_eq!(with(0, 0, 1, &[(0.9, 0.99)]).cause, Cause::ReadsOfAnAllele);
        assert_eq!(with(0, 1, 0, &[(0.04, 0.1)]).cause, Cause::BasesUndecided);
        // One donor with reads of its own is enough for a sequence that
        // exists on its own.
        assert_eq!(with(1, 1, 1, &ten).cause, Cause::OnItsOwn);
    }
}
