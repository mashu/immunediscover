//! Is this donor's amount of a recurrent artifact out of the ordinary?
//!
//! Some artifacts are not sporadic: the same variant of the same parent
//! turns up in most donors, at a low and fairly steady ratio to that
//! parent. Such a sequence is not judged against the sporadic artifacts of
//! the plate but against itself: the reads expected here are the parent's
//! reads times the usual ratio in the other donors, and the question is
//! whether this donor holds so much more that an ordinary fluctuation does
//! not explain it. A real allele whose sequence is also such an artifact
//! does: its carriers hold a hundred times the usual ratio.
//!
//! How much the ratio varies between donors is measured on the plate (a
//! robust spread of the log ratio, so that carriers of real alleles do not
//! widen it). The reads of a donor are a Poisson count around its ratio
//! times the parent's reads, which matters where few reads are expected:
//! seventeen reads where half a read is expected are no fluctuation,
//! whatever the spread. The evidence is -log10 of the number of recurrent
//! artifacts on the plate expected to reach this far above their usual
//! ratio.
//!
//! Which sequences are recurrent artifacts is measured on the plate as
//! well. The usual ratios of the variants that recur lie close together
//! (a fraction of a percent of the parent on the plates seen so far); a
//! sequence that most donors show at a ratio more than three spreads
//! above their middle, or above [`MAX_ARTIFACT_RATIO`], is not one of
//! them. It may be an allele that amplifies poorly, or a sequence of
//! another locus; it keeps the evidence its dosage gives it, and its
//! usual ratio is reported.

use super::artifact_rate::MAX_EVIDENCE;
use super::Observation;
use crate::stats::median;
use crate::stats::robust::mad;
use crate::stats::tails::poisson_lognormal_upper_tail;

/// Share of the parent above which a sequence that most donors show is
/// not treated as a recurrent artifact. Chosen: an allele beside its
/// parent gives a quarter of the parent's reads or more (one copy beside
/// two, of an allele that amplifies half as well); a tenth of the parent
/// is well below that.
pub const MAX_ARTIFACT_RATIO: f64 = 0.1;
/// Reads a recurrent artifact must be expected to give for its ratio to
/// say something about the spread between donors. Chosen: from five
/// expected reads on, the chance spread of the count itself (45 % at
/// five reads) is no longer several times the spread between donors.
const MIN_EXPECTED_READS: f64 = 5.0;
/// Recurrent artifacts needed for the spread to be measured. Chosen:
/// thirty values give a robust spread to within about a fifth of itself
/// (one standard error).
const MIN_ROWS: usize = 30;
/// Spread (SD of the log ratio between donors) taken where the plate has
/// too few recurrent artifacts to measure it. Chosen on the wide side, a
/// factor of 1.6 either way: a plate that cannot measure its own spread
/// then errs towards calling more reads than usual a fluctuation.
const DEFAULT_SPREAD: f64 = 0.5;
/// Smallest spread taken from a measurement. Chosen: a factor of 1.2
/// either way; less than that between donors is the luck of one plate.
const MIN_SPREAD: f64 = 0.2;
/// Spreads above the middle usual ratio up to which a recurring sequence
/// is a recurrent artifact. Chosen: three standard deviations leave out
/// about one artifact in a thousand.
const USUAL_RATIO_SPREADS: f64 = 3.0;

/// The variation of recurrent artifacts around their usual ratio.
#[derive(Debug, Clone)]
pub struct Recurrence {
    /// SD of the log ratio between donors.
    pub spread: f64,
    /// Highest usual ratio to the parent of a recurrent artifact.
    pub highest_ratio: f64,
    /// Recurrent artifacts on the plate (sequence-in-donor rows).
    pub rows: usize,
}

/// Usual ratio to the parent of a sequence most donors show, if it is low
/// enough for an artifact at all.
fn usual_ratio(o: &Observation) -> Option<f64> {
    o.evidence
        .recurrent_ratio
        .filter(|ratio| o.evidence.recurs() && *ratio <= MAX_ARTIFACT_RATIO)
}

/// Reads expected from the usual ratio, for a recurrent artifact.
fn expected_reads(observations: &[Observation], o: &Observation, highest: f64) -> Option<f64> {
    let (parent, _) = o.evidence.parent?;
    let ratio = usual_ratio(o).filter(|r| *r <= highest)?;
    Some(observations[parent].count as f64 * ratio)
}

/// The usual ratio up to which a recurring sequence is a recurrent
/// artifact: three spreads above the middle of the usual ratios.
fn highest_usual_ratio(observations: &[Observation]) -> f64 {
    let logs: Vec<f64> = observations
        .iter()
        .filter(|o| !o.is_database_allele() && o.evidence.parent.is_some())
        .filter_map(usual_ratio)
        .map(f64::ln)
        .collect();
    if logs.len() < MIN_ROWS {
        return MAX_ARTIFACT_RATIO;
    }
    let spread = mad(&logs).max(MIN_SPREAD);
    (median(&logs) + USUAL_RATIO_SPREADS * spread)
        .exp()
        .min(MAX_ARTIFACT_RATIO)
}

impl Recurrence {
    pub fn fit(observations: &[Observation]) -> Self {
        let highest_ratio = highest_usual_ratio(observations);
        let expected: Vec<(f64, f64)> = observations
            .iter()
            .filter(|o| !o.is_database_allele())
            .filter_map(|o| {
                let expected = expected_reads(observations, o, highest_ratio)?;
                Some((o.count as f64, expected))
            })
            .collect();
        let log_ratios: Vec<f64> = expected
            .iter()
            .filter(|(_, mean)| *mean >= MIN_EXPECTED_READS)
            .map(|(count, mean)| (count / mean).ln())
            .collect();
        let spread = if log_ratios.len() >= MIN_ROWS {
            mad(&log_ratios).max(MIN_SPREAD)
        } else {
            DEFAULT_SPREAD
        };
        Recurrence {
            spread,
            highest_ratio,
            rows: expected.len(),
        }
    }

    /// Evidence that `count` reads are more than a fluctuation around
    /// `expected` reads: -log10 of the number of the plate's recurrent
    /// artifacts expected to reach them. The ratio varies between donors
    /// by the spread (log-normal), and the reads are a Poisson count
    /// around it, which matters where few are expected.
    pub fn evidence(&self, count: u64, expected: f64) -> f64 {
        if count as f64 <= expected {
            return 0.0;
        }
        let tail = poisson_lognormal_upper_tail(count, expected, self.spread);
        let log10_expected_rows = (self.rows.max(1) as f64).log10() + tail.log10();
        (-log10_expected_rows).clamp(0.0, MAX_EVIDENCE) + 0.0
    }

    /// Lower `score` where a recurrent artifact explains the observation.
    pub fn limit_scores(&self, observations: &mut [Observation]) {
        let limits: Vec<Option<f64>> = observations
            .iter()
            .map(|o| {
                let expected = expected_reads(observations, o, self.highest_ratio)?;
                Some(self.evidence(o.count, expected))
            })
            .collect();
        for (o, limit) in observations.iter_mut().zip(limits) {
            if let (Some(score), Some(limit)) = (o.evidence.score, limit) {
                o.evidence.score = Some(score.min(limit));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;

    /// 40 donors with 1000 reads of a parent and a variant at about 5 % of
    /// it; in the last donor the variant has `last` reads.
    fn plate(last: u64) -> Vec<Observation> {
        let mut observations = Vec::new();
        for donor in 0..40 {
            observations.push(observation(donor, "A", "AAAA", 1000));
            let count = if donor == 39 {
                last
            } else {
                40 + (donor as u64 % 5) * 5
            };
            let mut variant = observation(donor, "A", "AAAT", count);
            variant.db_distance = 1;
            variant.evidence.parent = Some((2 * donor, 1));
            variant.evidence.recurrent_ratio = Some(0.05);
            variant.evidence.score = Some(3.0);
            observations.push(variant);
        }
        observations
    }

    #[test]
    fn a_fluctuation_is_no_evidence_and_a_carrier_is() {
        let mut observations = plate(150);
        let model = Recurrence::fit(&observations);
        assert_eq!(model.rows, 40);
        // Counts of 40 to 60 around 50.
        assert_eq!(model.spread, MIN_SPREAD);
        // Three times the usual ratio happens among 40 rows.
        assert!(model.evidence(150, 50.0) > 2.0);
        assert_eq!(model.evidence(70, 50.0), 0.0);
        assert_eq!(model.evidence(30, 50.0), 0.0);
        // A carrier holds as much as the parent: twenty times the usual.
        assert_eq!(model.evidence(1000, 50.0), MAX_EVIDENCE);
        model.limit_scores(&mut observations);
        // Ordinary rows lose their score, the parent rows are untouched.
        assert_eq!(observations[1].evidence.score, Some(0.0));
        assert_eq!(observations[0].evidence.score, None);
        assert_eq!(observations[79].evidence.score, Some(3.0));
    }

    #[test]
    fn few_reads_are_noisy() {
        let model = Recurrence {
            spread: 0.3,
            highest_ratio: 0.1,
            rows: 2000,
        };
        // Three times the usual ratio where three reads are expected is
        // nothing among 2000 rows: nine reads or more come by chance in
        // one count of 260 of a Poisson count around three alone, and in
        // one of 70 with the spread.
        assert_eq!(model.evidence(9, 3.0), 0.0);
        // With thirty reads expected the count says more, but three
        // times the usual is 3.7 spreads of 0.3: about one row in
        // several thousand gets there, and of 2000 rows some may.
        assert!(model.evidence(90, 30.0) < 0.5);
        // Ten times is evidence, and more so where the counts are not
        // small: thirty reads where three are expected need the ratio of
        // the donor six spreads above the usual one, or a count far out.
        let (few, many) = (model.evidence(30, 3.0), model.evidence(300, 30.0));
        assert!(few > 3.0, "{few}");
        assert!(many > few, "{many} {few}");
        // Seventeen reads where half a read is expected are no fluctuation.
        assert_eq!(model.evidence(17, 0.55), MAX_EVIDENCE);
    }

    #[test]
    fn a_sequence_recurring_far_above_the_artifacts_is_not_one_of_them() {
        // 40 variants recurring at 0.2 to 0.5 % of their parent, and one
        // that most donors show at 6 % of it, here at 30 %.
        let mut observations = vec![observation(0, "A", "AAAA", 1000)];
        for i in 0..40 {
            let mut artifact = observation(0, "A", &format!("artifact{i}"), 3);
            artifact.db_distance = 1;
            artifact.evidence.parent = Some((0, 1));
            artifact.evidence.recurrent_ratio = Some(0.002 + 0.003 * (i % 4) as f64 / 3.0);
            artifact.evidence.score = Some(1.0);
            observations.push(artifact);
        }
        let mut weak_allele = observation(0, "A", "AAAT", 300);
        weak_allele.db_distance = 1;
        weak_allele.evidence.parent = Some((0, 1));
        weak_allele.evidence.recurrent_ratio = Some(0.06);
        weak_allele.evidence.score = Some(1.5);
        observations.push(weak_allele);
        let model = Recurrence::fit(&observations);
        assert!(model.highest_ratio > 0.005 && model.highest_ratio < 0.03);
        assert_eq!(model.rows, 40);
        model.limit_scores(&mut observations);
        assert_eq!(observations.last().unwrap().evidence.score, Some(1.5));
        assert_eq!(observations[1].evidence.score, Some(0.0));
    }

    #[test]
    fn a_sequence_most_donors_hold_in_a_larger_amount_is_not_treated() {
        let mut observations = plate(50);
        for o in observations.iter_mut() {
            if o.evidence.recurrent_ratio.is_some() {
                o.evidence.recurrent_ratio = Some(0.45);
            }
        }
        let model = Recurrence::fit(&observations);
        assert_eq!(model.rows, 0);
        model.limit_scores(&mut observations);
        assert_eq!(observations[1].evidence.score, Some(3.0));
    }
}
