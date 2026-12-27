//! Among the sequences like this one, which share is expected to be artifacts?
//!
//! An artifact is a copy of something more abundant in the same well. Two
//! questions are asked of a sequence, and both are answered by the plate
//! itself.
//!
//! **Do errors of reads account for it?** Every read of a more abundant
//! sequence of the gene in the well (a *source*) can be miscopied into
//! this one, in a late cycle of the amplification or in the sequencer,
//! one read at a time. Such errors come in counts that fall as fast as a
//! Poisson count does: one read, sometimes two, and never a share of the
//! source. How often a read of a source turns into one particular other
//! sequence is measured on the plate, for every [`Kind`] of relation
//! ([`ReadErrors`]). The share of a sequence that errors of reads explain
//! is the number of the plate's error sequences expected to reach its
//! reads beside its source, at most 1. Every source examined is asked
//! (the more abundant sequences of the gene in the well, and the two of a
//! join), and the one that explains most counts.
//!
//! **How often do the other artifacts reach this dosage?** What errors of
//! reads do not explain is judged as a sequence in its own right: against
//! the artifacts of the plate that errors of reads do not explain either
//! (a chimera of a kind the relation does not show, a sequence of
//! another well, an error copied on from an early cycle).
//!
//! 1. Below [`ARTIFACT_ONLY`] of a copy the sequences of a plate are
//!    artifacts, a few exceptions aside. Those private to one donor are
//!    counted there in two windows of half a decade of dosage each, every
//!    one with the share that errors of reads do not explain.
//! 2. The decline from the lower window to the upper one is continued
//!    upwards as a power-law tail ([`ArtifactTail`]). It gives the number
//!    of artifacts expected in any range of dosage above the windows.
//!    Where errors of reads leave too few artifacts to measure a decline,
//!    it is measured on all artifacts of the windows ([`DeclineOf`]).
//! 3. The artifacts expected within half a decade around a dosage,
//!    divided by the sequences seen there, is the expected share of
//!    artifacts among them (a local false discovery rate). More copies
//!    are never weaker evidence: a sequence takes the best rate found at
//!    or below its dosage.
//!
//! The evidence of a sequence is `-log10(explained + (1 - explained) x
//! rate)`. A sequence that has as many reads as the one beside it, or
//! half as many, is not explained by its errors at all: the two alleles of
//! a donor are judged alike, whichever of them drew a few reads more, and
//! the relation of the one to the other does not enter. With its sources
//! fixed, more reads lower the share explained and raise the dosage, and
//! never weaken the evidence.
//!
//! Sporadic artifacts arise in one donor at a time, so the tail is learned
//! from sequences that no other donor carries and that most other donors
//! do not show at all, and a sequence private to its donor is compared
//! with the private sequences only. A sequence other donors carry is
//! compared with all, which bounds its rate from above. Sequences at the
//! same level in every donor are systematic, not sporadic: they are left
//! out of the counts and are told apart by `segregates`, not by this
//! evidence.

use super::kinds::Kind;
use super::plate::is_private;
use super::Observation;
use crate::stats::tails::poisson_upper_tail;

/// Reads one copy must be expected to give for an observation to be
/// assessed. Chosen: at twenty reads per copy the windows below
/// [`ARTIFACT_ONLY`] reach four reads, so that a stray read or three lies
/// in them and not above them, where it would pass for part of a copy.
pub const MIN_COPY_READS: f64 = 20.0;
/// Dosage below which the sequences of a plate are taken to be artifacts
/// when their tail is measured. Chosen: a fifth of a copy is below what an
/// allele gives that amplifies at a quarter of the efficiency of its gene
/// beside an allele that amplifies well.
pub const ARTIFACT_ONLY: f64 = 0.2;
/// Artifacts (summed shares) the two windows need for their decline to
/// be measured. Chosen: with twenty the ratio of the two counts is known
/// to within a factor of about two.
const MIN_TAIL_ROWS: f64 = 20.0;
/// Half a decade of dosage, the width of a window: the square root of ten.
const STEP: f64 = 3.162_277_660_168_379_5;
/// Bounds on a measured decline per window. Chosen: artifacts are taken
/// to thin out by at least half and at most twenty-fold per half decade;
/// beyond these bounds two counts of a few dozen sequences say more about
/// chance than about the plate.
const DECLINE: (f64, f64) = (0.05, 0.5);
/// The decline where the plate has too few artifacts to measure one.
/// Derived from how
/// copies are made: every cycle doubles the molecules, so an error made a
/// cycle later has twice as many places to arise and ends up with half
/// the share. The number of copies with at least a given share then falls
/// in proportion to that share, `1 / STEP` per window.
const DOUBLING_DECLINE: f64 = 1.0 / STEP;
/// Added to a count before it is used as a rate: half an event, the usual
/// allowance for a count that may be zero by chance.
const PSEUDO_COUNT: f64 = 0.5;
/// Evidence is not reported beyond this. Chosen: one in a billion is past
/// what any plate can measure.
pub const MAX_EVIDENCE: f64 = 9.0;

/// How reads of a source are miscopied on this plate, for one [`Kind`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReadErrors {
    /// Chance that a read of a source is miscopied into one particular
    /// other sequence of the kind.
    pub rate: f64,
    /// Error sequences of the plate the rate was measured on.
    pub rows: usize,
}

impl ReadErrors {
    /// Nothing measured: no count is explained by errors of reads.
    pub const NONE: ReadErrors = ReadErrors { rate: 0.0, rows: 0 };

    /// Share of the error sequences beside a source with `mean` expected
    /// error reads that have at least `reads` reads: a Poisson count,
    /// given that the sequence was seen at all.
    fn reaching(reads: u64, mean: f64) -> f64 {
        if reads <= 1 {
            return 1.0;
        }
        if mean <= 0.0 {
            return 0.0;
        }
        (poisson_upper_tail(reads, mean) / -(-mean).exp_m1()).min(1.0)
    }

    /// The rate under which as many of the error sequences are expected
    /// to have more than one read as do. `sample` holds the reads of
    /// every error sequence and of its source. Without a sequence of one
    /// read the table does not hold the errors of single reads (a table
    /// cut at a number of reads), and nothing is measured.
    pub fn fit(sample: &[(u64, u64)]) -> ReadErrors {
        let repeated = sample.iter().filter(|(reads, _)| *reads > 1).count();
        if repeated == sample.len() {
            return ReadErrors::NONE;
        }
        let target = repeated as f64 + PSEUDO_COUNT;
        let expected = |rate: f64| -> f64 {
            sample
                .iter()
                .map(|(_, source)| ReadErrors::reaching(2, rate * *source as f64))
                .sum()
        };
        // The expectation rises with the rate: halve the range that holds
        // the target until it is as narrow as numbers get.
        let (mut low, mut high) = (0.0, 1.0);
        for _ in 0..64 {
            let middle = (low + high) / 2.0;
            if expected(middle) < target {
                low = middle;
            } else {
                high = middle;
            }
        }
        ReadErrors {
            rate: high,
            rows: sample.len(),
        }
    }

    /// The number of the plate's error sequences expected to reach
    /// `reads` reads beside a source of `source` reads, at most 1: the
    /// share of such a sequence that errors of reads explain.
    pub fn explain(&self, reads: u64, source: u64) -> f64 {
        (self.rows as f64 * ReadErrors::reaching(reads, self.rate * source as f64)).min(1.0)
    }
}

/// Decline per window, from the lower window to the upper one.
fn decline(windows: [f64; 2]) -> f64 {
    let [lower, upper] = windows.map(|n| n + PSEUDO_COUNT);
    (upper / lower).clamp(DECLINE.0, DECLINE.1)
}

/// Where the decline of the tail comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeclineOf {
    /// The artifacts that errors of reads do not explain.
    Unexplained,
    /// All artifacts of the windows, explained or not: too few are left
    /// unexplained to measure their own, and the plate's artifacts as a
    /// whole say how fast artifacts thin out there.
    AllArtifacts,
    /// Too few artifacts on the plate: [`DOUBLING_DECLINE`].
    Doubling,
}

/// The artifacts below [`ARTIFACT_ONLY`] that errors of reads do not
/// explain, and their tail above.
#[derive(Debug, Clone)]
pub struct ArtifactTail {
    /// Artifacts in the two windows below [`ARTIFACT_ONLY`], lower first:
    /// the shares of the sequences there that errors of reads do not
    /// explain, summed.
    pub windows: [f64; 2],
    /// Factor by which artifacts thin out per half decade of dosage.
    pub decline: f64,
    pub decline_of: DeclineOf,
}

impl ArtifactTail {
    /// The tail of the `unexplained` artifacts of the windows; `all`
    /// holds every artifact of the windows, explained or not.
    fn of(unexplained: [f64; 2], all: [f64; 2]) -> Self {
        let measured = |windows: [f64; 2]| windows.iter().sum::<f64>() >= MIN_TAIL_ROWS;
        let (decline, decline_of) = if measured(unexplained) {
            (decline(unexplained), DeclineOf::Unexplained)
        } else if measured(all) {
            (decline(all), DeclineOf::AllArtifacts)
        } else {
            (DOUBLING_DECLINE, DeclineOf::Doubling)
        };
        ArtifactTail {
            windows: unexplained,
            decline,
            decline_of,
        }
    }

    /// Artifacts expected on the plate with at least `dosage`.
    pub fn expected(&self, dosage: f64) -> f64 {
        let exponent = -self.decline.ln() / STEP.ln();
        // Above the upper window every further window holds `decline`
        // times the one before.
        (self.windows[1] + PSEUDO_COUNT) * self.decline / (1.0 - self.decline)
            * (dosage / ARTIFACT_ONLY).max(1.0).powf(-exponent)
    }
}

/// Reach of the neighbourhood of a dosage, in decades: half a decade to
/// either side, where a sequence counts less the further it lies (a
/// triangle). It weighs as much as a window of half a decade, and has no
/// edge at which a sequence that comes into it would make the rate jump.
const REACH: f64 = 0.5;
/// Steps, in decades, at which the lowest rate at or below a dosage is
/// sought. Chosen: a hundredth of a decade is 2.3 % of dosage, finer
/// than a read where a copy gives forty.
const GRID: f64 = 0.01;

/// Weight of a sequence `apart` decades from a dosage.
fn weight(apart: f64) -> f64 {
    (1.0 - apart.abs() / REACH).max(0.0)
}

impl ArtifactTail {
    /// Artifacts expected around a dosage given as its log10, each
    /// weighed as a sequence there is ([`weight`]): the tail's density
    /// over log dosage, `-dN/du = N(u) k` with `k = ln(10) x exponent`,
    /// integrated against the triangle. Nothing lies below
    /// [`ARTIFACT_ONLY`].
    fn expected_around(&self, at: f64) -> f64 {
        let k = -self.decline.ln() / STEP.ln() * std::f64::consts::LN_10;
        let first = ARTIFACT_ONLY.log10();
        // N(at + t) = N(at) e^(-k t) above ARTIFACT_ONLY.
        let here = self.expected(10f64.powf(at.max(first))) * (-k * (at - first).min(0.0)).exp();
        // Antiderivatives of (1 + t / REACH) e^(-k t) and (1 - t / REACH)
        // e^(-k t).
        let rising = |t: f64| -(-k * t).exp() * ((1.0 + t / REACH) / k + 1.0 / (k * k * REACH));
        let falling = |t: f64| (-k * t).exp() * (-(1.0 - t / REACH) / k + 1.0 / (k * k * REACH));
        let from = (first - at).max(-REACH);
        let left = if from < 0.0 {
            rising(0.0) - rising(from)
        } else {
            0.0
        };
        let right_from = from.clamp(0.0, REACH);
        let right = falling(REACH) - falling(right_from);
        here * k * (left + right)
    }
}

/// The sequences above [`ARTIFACT_ONLY`], and the lowest expected share
/// of artifacts at or below every dosage.
#[derive(Debug, Clone, Default)]
struct Candidates {
    /// log10 of the dosage, ascending.
    at: Vec<f64>,
    /// The share of each that errors of reads do not explain.
    shares: Vec<f64>,
    /// The grid of log10 dosages, from [`ARTIFACT_ONLY`] up past the
    /// last candidate, and the lowest rate at or below each.
    grid: Vec<(f64, f64)>,
}

impl Candidates {
    /// `held`: dosage and unexplained share of every candidate.
    fn new(mut held: Vec<(f64, f64)>, tail: &ArtifactTail) -> Self {
        held.retain(|(_, share)| *share > 0.0);
        held.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut candidates = Candidates {
            at: held.iter().map(|(dosage, _)| dosage.log10()).collect(),
            shares: held.iter().map(|(_, share)| *share).collect(),
            grid: Vec::new(),
        };
        let first = ARTIFACT_ONLY.log10();
        let last = candidates.at.last().copied().unwrap_or(first) + REACH;
        // Steps on multiples of GRID, so that whole numbers of copies
        // fall on one.
        let steps = (first / GRID).floor() as i64 + 1..=(last / GRID).ceil() as i64;
        let points = std::iter::once(first).chain(steps.map(|i| i as f64 * GRID));
        let mut lowest = 1.0f64;
        for at in points {
            lowest = lowest.min(candidates.local_rate(at, tail));
            candidates.grid.push((at, lowest));
        }
        candidates
    }

    /// The candidates, as summed shares.
    fn total(&self) -> f64 {
        self.shares.iter().sum()
    }

    /// The candidates seen around a dosage given as its log10, each by
    /// its weight.
    fn seen(&self, at: f64) -> f64 {
        let from = self.at.partition_point(|a| *a <= at - REACH);
        let to = self.at.partition_point(|a| *a < at + REACH);
        (from..to)
            .map(|i| self.shares[i] * weight(self.at[i] - at))
            .sum()
    }

    /// Artifacts expected around a dosage over the candidates seen there.
    /// A sequence not among the candidates counts as one, and so do
    /// candidates that add up to less than one.
    fn local_rate(&self, at: f64, tail: &ArtifactTail) -> f64 {
        (tail.expected_around(at) / self.seen(at).max(1.0)).min(1.0)
    }

    /// The lowest rate at or below a dosage: on the grid, between its
    /// steps on the straight line, and above it as around the dosage
    /// itself, where no candidate is near and the rate only falls.
    fn rate(&self, dosage: f64, tail: &ArtifactTail) -> f64 {
        let at = dosage.log10();
        let above = self.grid.partition_point(|(point, _)| *point <= at);
        match (
            above.checked_sub(1).map(|i| self.grid[i]),
            self.grid.get(above),
        ) {
            (Some((low, low_rate)), Some((high, high_rate))) => {
                low_rate + (high_rate - low_rate) * (at - low) / (high - low)
            }
            (Some((_, low_rate)), None) => low_rate.min(self.local_rate(at, tail)),
            (None, _) => 1.0,
        }
    }
}

/// The fitted errors of reads, the tail and the candidates of a plate.
#[derive(Debug, Clone)]
pub struct ArtifactRate {
    /// By [`Kind::index`].
    errors: Vec<ReadErrors>,
    tail: ArtifactTail,
    private: Candidates,
    all: Candidates,
}

/// Dosage of an observation, if the donor is deep enough for the gene.
fn assessed_dosage(o: &Observation) -> Option<f64> {
    o.evidence
        .per_copy_reads
        .filter(|reads| *reads >= MIN_COPY_READS)
        .and(o.evidence.dosage)
}

/// The share of an observation that errors of reads of one of its
/// sources explain: that of the source that explains most.
fn explained(o: &Observation, errors: &[ReadErrors]) -> f64 {
    o.evidence
        .sources
        .iter()
        .map(|source| errors[source.kind.index()].explain(o.count, source.reads))
        .fold(0.0, f64::max)
}

/// Seen in one donor, where artifacts are alone, and not in most others:
/// a sporadic artifact.
fn is_sporadic(o: &Observation, dosage: f64) -> bool {
    is_private(o) && !o.evidence.recurs() && dosage < ARTIFACT_ONLY
}

impl ArtifactRate {
    pub fn fit(observations: &[Observation]) -> Self {
        // Sequences that could be sporadic artifacts or unknown alleles.
        let open: Vec<(&Observation, f64)> = observations
            .iter()
            .filter(|o| !o.is_database_allele() && !o.evidence.ubiquitous)
            .filter_map(|o| Some((o, assessed_dosage(o)?)))
            .collect();
        // Errors of reads, measured on the sporadic artifacts of every
        // kind beside the source their relation names.
        let errors: Vec<ReadErrors> = Kind::ALL
            .iter()
            .map(|kind| {
                let sample: Vec<(u64, u64)> = open
                    .iter()
                    .filter(|(o, dosage)| is_sporadic(o, *dosage))
                    .filter_map(|(o, _)| {
                        let source = o.evidence.source().filter(|s| s.kind == *kind)?;
                        Some((o.count, source.reads))
                    })
                    .collect();
                ReadErrors::fit(&sample)
            })
            .collect();
        // Every sequence with the share that errors of reads do not explain.
        let unexplained: Vec<(&Observation, f64, f64)> = open
            .iter()
            .map(|(o, dosage)| (*o, *dosage, 1.0 - explained(o, &errors)))
            .collect();
        let windows = |share: &dyn Fn(f64) -> f64| {
            [2, 1].map(|i| {
                let range = ARTIFACT_ONLY / STEP.powi(i)..ARTIFACT_ONLY / STEP.powi(i - 1);
                unexplained
                    .iter()
                    .filter(|(o, dosage, _)| is_sporadic(o, *dosage) && range.contains(dosage))
                    .map(|(_, _, unexplained)| share(*unexplained))
                    .sum()
            })
        };
        let tail = ArtifactTail::of(windows(&|unexplained| unexplained), windows(&|_| 1.0));
        let candidates = |only_private: bool| {
            let held = unexplained
                .iter()
                .filter(|(o, dosage, _)| {
                    *dosage >= ARTIFACT_ONLY && (is_private(o) || !only_private)
                })
                .map(|(_, dosage, share)| (*dosage, *share))
                .collect();
            Candidates::new(held, &tail)
        };
        ArtifactRate {
            private: candidates(true),
            all: candidates(false),
            errors,
            tail,
        }
    }

    /// The tail of the artifacts that errors of reads do not explain.
    pub fn tail(&self) -> &ArtifactTail {
        &self.tail
    }

    /// The errors of reads measured for a kind.
    pub fn errors(&self, kind: Kind) -> &ReadErrors {
        &self.errors[kind.index()]
    }

    /// Candidates above [`ARTIFACT_ONLY`], as summed shares that errors
    /// of reads do not explain: private to their donor, and all.
    pub fn candidates(&self) -> (f64, f64) {
        (self.private.total(), self.all.total())
    }

    /// The share of an observation that errors of reads explain.
    pub fn explained(&self, o: &Observation) -> f64 {
        explained(o, &self.errors)
    }

    /// Expected share of artifacts among the sequences that errors of
    /// reads do not explain (and, for a private one, private like it)
    /// around this dosage.
    pub fn rate(&self, private: bool, dosage: f64) -> f64 {
        if dosage < ARTIFACT_ONLY {
            return 1.0;
        }
        let candidates = if private { &self.private } else { &self.all };
        candidates.rate(dosage, &self.tail)
    }

    /// Evidence of a sequence that errors of reads do not explain at all:
    /// -log10 of [`ArtifactRate::rate`].
    pub fn evidence(&self, private: bool, dosage: f64) -> f64 {
        evidence_of(self.rate(private, dosage))
    }

    /// Evidence of a sequence of which errors of reads explain the share
    /// `explained`.
    pub fn evidence_explained(&self, explained: f64, private: bool, dosage: f64) -> f64 {
        evidence_of(explained + (1.0 - explained) * self.rate(private, dosage))
    }

    /// Fill in `score` for every observation deep enough to be assessed.
    pub fn set_scores(&self, observations: &mut [Observation]) {
        for o in observations.iter_mut() {
            let (explained, private) = (self.explained(o), is_private(o));
            o.evidence.score =
                assessed_dosage(o).map(|d| self.evidence_explained(explained, private, d));
        }
    }
}

/// The evidence of a share of artifacts: its -log10, from 0 to
/// [`MAX_EVIDENCE`].
fn evidence_of(rate: f64) -> f64 {
    // Adding zero turns the -0.0 of a rate of one into 0.0.
    (-rate.log10()).clamp(0.0, MAX_EVIDENCE) + 0.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::{bases, changed, observation, Dice, Reads};
    use crate::evidence::{assess, Source, Wells};

    /// A sequence one difference from a more abundant one, at 100 reads
    /// per copy: no sequence of one read below a fifth of a copy, so that
    /// the table holds no errors of single reads and none is explained.
    fn variant(dosage: f64, carriers_elsewhere: usize) -> Observation {
        let mut o = observation(0, "A", "variant", (dosage * 100.0).round() as u64);
        o.db_distance = 1;
        o.evidence.per_copy_reads = Some(100.0);
        o.evidence.dosage = Some(dosage);
        o.evidence.parent = Some((0, 1));
        o.evidence.sources = vec![Source {
            kind: Kind::OneDifference,
            reads: 200,
        }];
        o.evidence.carriers = carriers_elsewhere + usize::from(dosage >= 0.25);
        o.evidence.other_carriers = carriers_elsewhere;
        o
    }

    /// 1000 and 100 artifacts in the two windows below a fifth of a copy;
    /// three private artifacts just above it; five private candidates and
    /// fifty shared ones at one copy.
    fn plate() -> Vec<Observation> {
        let mut observations = Vec::new();
        observations.extend((0..1000).map(|_| variant(0.03, 0)));
        observations.extend((0..100).map(|_| variant(0.1, 0)));
        observations.extend((0..3).map(|_| variant(0.22, 0)));
        observations.extend((0..5).map(|_| variant(1.0, 0)));
        observations.extend((0..50).map(|_| variant(1.0, 3)));
        observations
    }

    /// The rate is the one under which half an error more than were seen
    /// twice is expected to be: where none was, errors are rare and not
    /// impossible.
    #[test]
    fn half_an_error_is_added_to_those_that_were_seen_twice() {
        for repeated in [0, 3, 9] {
            let sample: Vec<(u64, u64)> = (0..20)
                .map(|row| (1 + u64::from(row < repeated), 100))
                .collect();
            let errors = ReadErrors::fit(&sample);
            let mean = errors.rate * 100.0;
            // Two reads or more, of those seen at all.
            let twice = 1.0 - (-mean).exp() * (1.0 + mean);
            let expected = 20.0 * twice / (1.0 - (-mean).exp());
            let target = repeated as f64 + 0.5;
            assert!((expected - target).abs() < 1e-6, "{repeated}: {expected}");
        }
    }

    #[test]
    fn tail_continues_the_decline_between_the_windows() {
        let model = ArtifactRate::fit(&plate());
        assert_eq!(*model.errors(Kind::OneDifference), ReadErrors::NONE);
        let tail = model.tail();
        assert_eq!(tail.windows, [1000.0, 100.0]);
        assert_eq!(tail.decline_of, DeclineOf::Unexplained);
        let decline = 100.5 / 1000.5;
        assert!((tail.decline - decline).abs() < 1e-12);
        // Above the windows: the next half decade holds `decline` times the
        // upper one, the one after it `decline` squared, and so on.
        let beyond = 100.5 * decline / (1.0 - decline);
        assert!((tail.expected(ARTIFACT_ONLY) - beyond).abs() < 1e-9);
        assert!((tail.expected(ARTIFACT_ONLY * STEP) - beyond * decline).abs() < 1e-9);
        assert_eq!(model.candidates(), (8.0, 58.0));
    }

    /// The artifacts expected around a dosage, summed plainly: the tail
    /// cut into thin slices of log dosage, each weighed by the triangle
    /// at its middle.
    fn summed_around(tail: &ArtifactTail, at: f64) -> f64 {
        let slices = 20_000;
        let width = 2.0 * REACH / slices as f64;
        (0..slices)
            .map(|i| {
                let low = at - REACH + i as f64 * width;
                let (from, to) = (10f64.powf(low), 10f64.powf(low + width));
                if to <= ARTIFACT_ONLY {
                    return 0.0;
                }
                let within = tail.expected(from.max(ARTIFACT_ONLY)) - tail.expected(to);
                within * weight(low + width / 2.0 - at)
            })
            .sum()
    }

    #[test]
    fn artifacts_around_a_dosage_weigh_as_sequences_there_do() {
        let model = ArtifactRate::fit(&plate());
        let tail = model.tail();
        for dosage in [0.15, 0.2, 0.3, 1.0, 4.0] {
            let at = f64::log10(dosage);
            let (formula, summed) = (tail.expected_around(at), summed_around(tail, at));
            assert!(
                (formula / summed - 1.0).abs() < 1e-6,
                "{dosage}: {formula} {summed}"
            );
        }
    }

    #[test]
    fn rate_is_expected_artifacts_over_candidates_seen_around_a_dosage() {
        let mut observations = plate();
        let model = ArtifactRate::fit(&observations);
        let tail = model.tail();
        // Just above the windows ten artifacts are expected and three
        // sequences seen: nothing can be said for them.
        assert_eq!(model.rate(true, 0.22), 1.0);
        assert_eq!(model.evidence(true, 0.22), 0.0);
        // Around one copy: private candidates are compared with each other,
        // shared ones with all candidates. Nothing lies below them, and
        // the rate is lowest at them.
        let around = summed_around(tail, 0.0);
        assert!((model.rate(true, 1.0) / (around / 5.0) - 1.0).abs() < 1e-6);
        assert!((model.rate(false, 1.0) / (around / 55.0) - 1.0).abs() < 1e-6);
        // Inside the windows everything counts as an artifact.
        assert_eq!(model.rate(false, 0.19), 1.0);
        // More copies are never weaker evidence, also where no candidate is.
        assert!(model.rate(true, 5.0) < model.rate(true, 1.0));
        assert!(model.rate(true, 0.5) > model.rate(true, 1.0));
        model.set_scores(&mut observations);
        let shared = observations.last().unwrap().evidence.score.unwrap();
        assert!((shared - -(around / 55.0).log10()).abs() < 1e-6);
        assert_eq!(observations[0].evidence.score, Some(0.0));
    }

    #[test]
    fn half_a_copy_is_judged_by_the_artifacts_at_half_a_copy() {
        // No artifact anywhere near: a lone sequence at half a copy stands.
        let mut observations: Vec<Observation> = (0..300).map(|_| variant(0.03, 0)).collect();
        observations.push(variant(0.5, 0));
        let clean = ArtifactRate::fit(&observations);
        assert!(clean.evidence(true, 0.5) > 1.5);
        // Many artifacts right below it: it does not.
        observations.extend((0..150).map(|_| variant(0.15, 0)));
        let noisy = ArtifactRate::fit(&observations);
        assert_eq!(noisy.evidence(true, 0.5), 0.0);
    }

    #[test]
    fn decline_stays_within_bounds() {
        assert_eq!(decline([10.0, 10.0]), 0.5);
        assert_eq!(decline([100_000.0, 3.0]), 0.05);
        assert!((decline([1000.0, 100.0]) - 100.5 / 1000.5).abs() < 1e-12);
    }

    #[test]
    fn shallow_cells_are_skipped() {
        let mut observations = plate();
        // Two reads where a copy gives four.
        let mut shallow = variant(0.5, 0);
        shallow.evidence.per_copy_reads = Some(4.0);
        observations.push(shallow);
        let model = ArtifactRate::fit(&observations);
        model.set_scores(&mut observations);
        assert_eq!(observations.last().unwrap().evidence.score, None);
    }

    #[test]
    fn systematic_and_recurrent_sequences_are_left_out_of_the_tail() {
        let mut observations = plate();
        let mut systematic: Vec<Observation> = (0..500).map(|_| variant(0.1, 40)).collect();
        for o in &mut systematic {
            o.evidence.ubiquitous = true;
        }
        observations.extend(systematic);
        // An unusually strong copy of a variant most donors show faintly.
        let mut recurrent = variant(0.1, 0);
        recurrent.evidence.recurrent_ratio = Some(0.02);
        observations.push(recurrent);
        let model = ArtifactRate::fit(&observations);
        assert_eq!(model.tail().windows, [1000.0, 100.0]);
    }

    /// The Poisson probability of exactly `k` reads, term by term.
    fn poisson(k: u64, mean: f64) -> f64 {
        (1..=k).fold((-mean).exp(), |p, i| p * mean / i as f64)
    }

    #[test]
    fn errors_of_reads_explain_a_stray_read_and_nothing_of_a_copy() {
        // One read in a thousand turned into this sequence, a hundred error
        // sequences measured, a source of 100 reads: 0.1 error reads
        // expected.
        let errors = ReadErrors {
            rate: 0.001,
            rows: 100,
        };
        let seen = 1.0 - poisson(0, 0.1);
        // One read is what every error sequence has.
        assert_eq!(errors.explain(1, 100), 1.0);
        // Two reads: 4.9 of the hundred are expected to reach them.
        let two = 1.0 - poisson(0, 0.1) - poisson(1, 0.1);
        assert!(100.0 * two / seen > 1.0);
        assert_eq!(errors.explain(2, 100), 1.0);
        // Three reads: 0.16 of them.
        let three = two - poisson(2, 0.1);
        assert!((errors.explain(3, 100) - 100.0 * three / seen).abs() < 1e-12);
        assert!((0.15..0.17).contains(&errors.explain(3, 100)));
        // Thirty reads, a third of the source: nothing.
        assert!(errors.explain(30, 100) < 1e-30);
        // Nothing measured, nothing explained.
        assert_eq!(ReadErrors::NONE.explain(1, 100), 0.0);
    }

    #[test]
    fn the_rate_of_errors_of_reads_is_found_from_how_many_repeat() {
        // Two hundred sources of 40 to 400 reads, each with 180 sequences
        // one difference away, into each of which one read in 500 is
        // miscopied. A table holds the error sequences that drew a read.
        let mut dice = Dice::new(7);
        let truth = 0.002;
        let mut sample = Vec::new();
        for source in 0..200u64 {
            let reads = 40 + 2 * (source % 181);
            for _ in 0..180 {
                let count = dice.poisson(truth * reads as f64);
                if count > 0 {
                    sample.push((count, reads));
                }
            }
        }
        let fitted = ReadErrors::fit(&sample);
        assert_eq!(fitted.rows, sample.len());
        assert!((fitted.rate / truth - 1.0).abs() < 0.15, "{fitted:?}");
        // A table without single reads says nothing about them.
        let cut: Vec<(u64, u64)> = sample.into_iter().filter(|(n, _)| *n > 1).collect();
        assert_eq!(ReadErrors::fit(&cut), ReadErrors::NONE);
    }

    #[test]
    fn errors_of_reads_are_left_out_of_the_tail_and_lend_it_their_decline() {
        // A table that holds single reads: 1000 error sequences of one
        // read and 50 of two, at 50 reads per copy beside a source of 100.
        let error = |reads: u64| {
            let mut o = variant(reads as f64 / 50.0, 0);
            o.count = reads;
            o.evidence.per_copy_reads = Some(50.0);
            o.evidence.sources[0].reads = 100;
            o
        };
        let mut observations: Vec<Observation> = (0..1000).map(|_| error(1)).collect();
        observations.extend((0..50).map(|_| error(2)));
        observations.push(variant(1.0, 0));
        let model = ArtifactRate::fit(&observations);
        // Errors of reads explain all of them: nothing is left in the
        // windows, and the decline is that of all artifacts there, from
        // the lower window (one and two reads, 0.02 and 0.04 copies) to
        // the upper one (empty).
        let tail = model.tail();
        assert!(tail.windows.iter().all(|w| *w < 1e-6), "{tail:?}");
        assert_eq!(tail.decline_of, DeclineOf::AllArtifacts);
        assert_eq!(tail.decline, DECLINE.0);
        // Ten artifacts are too few for a decline of their own.
        let few: Vec<Observation> = observations[1040..].to_vec();
        assert_eq!(
            ArtifactRate::fit(&few).tail().decline_of,
            DeclineOf::Doubling
        );
        assert_eq!(ArtifactRate::fit(&few).tail().decline, DOUBLING_DECLINE);
    }

    // -----------------------------------------------------------------
    // A plate whose reads are copied with errors
    // -----------------------------------------------------------------

    const WELLS: usize = 24;
    const LENGTH: usize = 60;
    /// Per base: 38 % of the reads of 60 bases carry an error.
    const ERROR_RATE: f64 = 0.008;
    /// The shallow end of where evidence is given.
    const PER_COPY: f64 = 40.0;

    /// Six genes in 24 donors at 40 reads per copy. Gene 0 has two
    /// database alleles one base apart, K1 and K2: donors 0 to 11 hold
    /// one copy of each, the others K1 twice. Gene 1 has an allele the
    /// database lacks, one base from its database allele, beside which
    /// donors 0 to 3 hold it. Everything else is errors of reads.
    #[derive(Clone)]
    struct Simulated {
        reads: Reads,
        database: Vec<String>,
        k1: String,
        k2: String,
        new: String,
        known: String,
        /// The alleles of genes 2 to 5.
        others: Vec<String>,
    }

    fn simulated(seed: u64) -> Simulated {
        let mut dice = Dice::new(seed);
        let first: Vec<String> = (0..6).map(|_| bases(&mut dice, LENGTH)).collect();
        let (k1, k2) = (first[0].clone(), changed(&first[0], 30));
        let (known, new) = (first[1].clone(), changed(&first[1], 20));
        let mut reads = Reads::default();
        for well in 0..WELLS {
            let mut add = |gene: usize, sequence: &str, copies: f64| {
                let name = format!("G{gene}");
                reads.add(
                    &mut dice,
                    (well, &name),
                    sequence,
                    PER_COPY * copies,
                    ERROR_RATE,
                );
            };
            if well < 12 {
                add(0, &k1, 1.0);
                add(0, &k2, 1.0);
            } else {
                add(0, &k1, 2.0);
            }
            if well < 4 {
                add(1, &known, 1.0);
                add(1, &new, 1.0);
            } else {
                add(1, &known, 2.0);
            }
            for (gene, sequence) in first.iter().enumerate().skip(2) {
                add(gene, sequence, 2.0);
            }
        }
        let mut database = first.clone();
        database.push(k2.clone());
        Simulated {
            reads,
            database,
            k1,
            k2,
            new,
            known,
            others: first[2..].to_vec(),
        }
    }

    impl Simulated {
        fn assessed(&self) -> Vec<Observation> {
            let mut observations = self.reads.observations(&self.database);
            assess(&mut observations, &Wells::one_per_donor(WELLS));
            observations
        }

        /// The reads of a sequence of gene 0 in well 0 set to `count`.
        fn with(&self, sequence: &str, count: u64) -> Simulated {
            let mut changed = self.clone();
            changed
                .reads
                .0
                .insert((0, "G0".to_string(), sequence.to_string()), count);
            changed
        }
    }

    fn find<'a>(observations: &'a [Observation], well: usize, sequence: &str) -> &'a Observation {
        observations
            .iter()
            .find(|o| o.well == well && o.sequence == sequence)
            .unwrap()
    }

    /// The alleles of a donor, real sequences of its DNA.
    fn alleles_of(plate: &Simulated, well: usize) -> Vec<&str> {
        let mut alleles = vec![plate.k1.as_str(), plate.known.as_str()];
        alleles.extend(plate.others.iter().map(|allele| allele.as_str()));
        if well < 12 {
            alleles.push(&plate.k2);
        }
        if well < 4 {
            alleles.push(&plate.new);
        }
        alleles
    }

    /// Two alleles one base apart, about one copy each: the one that drew
    /// fewer reads is judged as the one that drew more. (Where any
    /// sequence with more reads could be what a sequence is a copy of,
    /// the one with fewer reads at 40 reads per copy had evidence of
    /// about 1 and the other of about 3, turned round by a read.)
    #[test]
    fn of_two_alleles_one_base_apart_the_one_with_fewer_reads_is_judged_alike() {
        for seed in 1..=3 {
            let plate = simulated(seed);
            let observations = plate.assessed();
            // Every row of a real allele at the same copies as another
            // gets about the same evidence, whatever their relations.
            let rows: Vec<(f64, f64, &str)> = (0..WELLS)
                .flat_map(|well| {
                    alleles_of(&plate, well)
                        .into_iter()
                        .map(move |sequence| (well, sequence))
                })
                .map(|(well, sequence)| find(&observations, well, sequence))
                .filter(|o| o.evidence.score.is_some())
                .map(|o| {
                    let relation = Kind::of(o).label();
                    (
                        o.evidence.dosage.unwrap(),
                        o.evidence.score.unwrap(),
                        relation,
                    )
                })
                .collect();
            let relations: Vec<&str> = rows.iter().map(|row| row.2).collect();
            assert!(relations.contains(&"1 difference") && relations.contains(&"top of gene"));
            for a in &rows {
                for b in &rows {
                    if (a.0 / b.0 - 1.0).abs() < 0.05 {
                        assert!((a.1 - b.1).abs() < 0.25, "seed {seed}: {a:?} and {b:?}");
                    }
                }
            }
        }
    }

    /// Reads moved one by one from K1 to K2 in a donor that holds one
    /// copy of each: neither value moves by more than a small fraction
    /// of a unit per read, also where K2 overtakes K1 and its relation
    /// turns from "1 difference" into "top of gene"; more reads never give
    /// weaker evidence.
    #[test]
    fn a_read_more_or_less_moves_the_evidence_a_little_and_in_its_direction() {
        let plate = simulated(1);
        let observations = plate.assessed();
        let total =
            find(&observations, 0, &plate.k1).count + find(&observations, 0, &plate.k2).count;
        let mut before: Option<(f64, f64)> = None;
        let mut relations = Vec::new();
        for k2 in total / 2 - 6..=total / 2 + 6 {
            let moved = plate.with(&plate.k1, total - k2).with(&plate.k2, k2);
            let observations = moved.assessed();
            let (one, two) = (
                find(&observations, 0, &moved.k1),
                find(&observations, 0, &moved.k2),
            );
            relations.push(Kind::of(two));
            let now = (one.evidence.score.unwrap(), two.evidence.score.unwrap());
            if let Some(before) = before {
                assert!(now.0 <= before.0 + 1e-9 && now.1 >= before.1 - 1e-9, "{k2}");
                assert!((now.0 - before.0).abs() < 0.12, "{k2}: {before:?} {now:?}");
                assert!((now.1 - before.1).abs() < 0.12, "{k2}: {before:?} {now:?}");
            }
            before = Some(now);
        }
        assert!(relations.contains(&Kind::OneDifference) && relations.contains(&Kind::NoParent));
    }

    /// One allele of a donor at forty reads, the other from two reads to
    /// three times as many: its evidence never falls as its copies rise,
    /// and has no step where it overtakes the first. It rises no faster
    /// than its copies: by at most four units a decade, more than the
    /// steepest tail (artifacts twenty times fewer every half decade, 2.6
    /// units a decade) and the change in the sequences seen around it
    /// give.
    #[test]
    fn more_copies_never_give_weaker_evidence() {
        let plate = simulated(2);
        let plate = plate.with(&plate.k1, 40);
        let mut seen: Vec<(f64, f64)> = Vec::new();
        let mut before: Option<(f64, f64)> = None;
        for k2 in 2..=120 {
            let observations = plate.with(&plate.k2, k2).assessed();
            let o = find(&observations, 0, &plate.k2);
            let (dosage, now) = (o.evidence.dosage.unwrap(), o.evidence.score.unwrap());
            if let Some((was, before)) = before.filter(|_| dosage >= 0.3) {
                let limit = 4.0 * (dosage / was).log10().abs() + 0.01;
                assert!(
                    (now - before).abs() < limit,
                    "{k2} reads: {now} after {before}"
                );
            }
            seen.push((dosage, now));
            before = Some((dosage, now));
        }
        seen.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in seen.windows(2) {
            assert!(pair[1].1 >= pair[0].1 - 1e-9, "{pair:?}");
        }
    }

    /// The errors of the reads keep weak evidence: they are what the
    /// plate's own rate of errors predicts beside the alleles they were
    /// copied from.
    #[test]
    fn errors_of_reads_keep_weak_evidence() {
        for seed in 1..=3 {
            let plate = simulated(seed);
            let observations = plate.assessed();
            let errors: Vec<&Observation> = observations
                .iter()
                .filter(|o| !alleles_of(&plate, o.well).contains(&o.sequence.as_str()))
                .collect();
            assert!(errors.iter().filter(|o| o.count >= 2).count() > 20);
            for o in errors {
                let evidence = o.evidence.score.unwrap();
                assert!(evidence < 1.0, "seed {seed}: {o:?}");
            }
        }
    }
}
