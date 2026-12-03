//! A sequence that could be two sequences joined: does the donor hold the
//! reads a join would give, or those of an allele of its own?
//!
//! [`parents`](super::parents) says which sequences are, base for base,
//! the beginning of one more abundant sequence joined to the end of
//! another. That is what such a join looks like, and also what a real
//! allele can look like. The amount tells them apart:
//!
//! * A join is made while the fragments are amplified, from the two
//!   sequences that are there. The more reads both have, the more joins;
//!   with little of either there is little to join, so the reads of the
//!   two allow `a x b / (a + b)` of them. Of all places at which two
//!   sequences can be joined only those between the last base that tells
//!   for the one and the first that tells for the other give this
//!   sequence: a share of `stretch / length`. The rate at which the
//!   plate makes joins out of what is allowed is learned from the plate.
//! * An allele holds what one or two copies of the gene give in the
//!   donor, whatever else is there.
//!
//! The log-odds compare how well the two explain the reads seen. They do
//! not change the evidence or the relation; they are said beside them.

use std::collections::HashMap;

use super::plate::COPY_LIKE;
use super::Observation;
use crate::stats::median;
use crate::stats::tails::{log10_poisson_lognormal, log10_poisson_lognormal_upper_tail};

/// The rate used where the plate shows too few joins to learn it from:
/// a tenth of what the two sequences allow.
pub const USUAL_RATE: f64 = 0.1;
/// The spread (SD of the natural log) used with it: a factor of e.
const USUAL_NOISE: f64 = 1.0;
/// The learned spread is not taken to be smaller than this.
const LEAST_NOISE: f64 = 0.5;
/// Sequences needed to learn the rate from.
pub const MIN_SEQUENCES: usize = 5;
/// A sequence tells of the rate once the donors with its two sequences
/// allow this many joins: below it, having been seen at all says more
/// about chance than about the rate.
const MIN_ALLOWED: f64 = 50.0;
/// The log-odds are not given beyond this, either way.
pub const MOST: f64 = 9.0;
/// A join explains the reads as long as it gives this many or more with
/// at least this probability (log10): one time in a thousand.
pub const EXPLAINS: f64 = -3.0;
/// What a join may be called likelier by, for every factor of ten of that
/// probability above [`EXPLAINS`]: a join that gives so many reads one
/// time in a hundred is at most this much likelier than an allele.
pub const PER_DECADE: f64 = 3.0;

/// How the plate makes joins.
#[derive(Debug, Clone, PartialEq)]
pub struct Joins {
    /// Reads of a join per read the two sequences allow.
    pub rate: f64,
    /// Spread of that rate between sequences (SD of the natural log).
    pub noise: f64,
    /// Sequences the rate was learned from; 0 where [`USUAL_RATE`] is used.
    pub learned_from: usize,
}

/// What two sequences with `a` and `b` reads allow of a join that has to
/// fall within `stretch` of `length` bases.
pub fn allowed(a: u64, b: u64, stretch: usize, length: usize) -> f64 {
    let (a, b) = (a as f64, b as f64);
    if a + b <= 0.0 || length == 0 {
        return 0.0;
    }
    stretch as f64 / length as f64 * a * b / (a + b)
}

/// What the two sequences of a joined observation allow in its donor.
fn allowed_here(observations: &[Observation], o: &Observation) -> Option<f64> {
    let join = o.evidence.join?;
    Some(allowed(
        observations[join.head].count,
        observations[join.tail].count,
        join.first_of_tail - join.last_of_head,
        o.sequence.len(),
    ))
}

impl Joins {
    /// Learn the rate from the sequences of the plate that could be
    /// joins and hold far less than a copy. For each of them all donors
    /// with its two sequences are counted, also those in which it was
    /// not seen: reads of it over what those donors allow.
    pub fn fit(observations: &[Observation]) -> Self {
        // sequence => donor => (reads, dosage)
        let mut seen: HashMap<&str, HashMap<usize, (u64, Option<f64>)>> = HashMap::new();
        for o in observations {
            seen.entry(o.sequence.as_str())
                .or_default()
                .insert(o.donor, (o.count, o.evidence.dosage));
        }
        // Every sequence with the two it could be joined from, once.
        let mut joined: HashMap<(&str, &str, &str), (usize, usize)> = HashMap::new();
        for o in observations {
            if let Some(join) = o.evidence.join {
                joined
                    .entry((
                        o.sequence.as_str(),
                        observations[join.head].sequence.as_str(),
                        observations[join.tail].sequence.as_str(),
                    ))
                    .or_insert((join.first_of_tail - join.last_of_head, o.sequence.len()));
            }
        }
        let mut rates = Vec::new();
        for ((sequence, head, tail), (stretch, length)) in joined {
            let (own, heads, tails) = (&seen[sequence], &seen[head], &seen[tail]);
            let (mut reads, mut could) = (0.0, 0.0);
            for (donor, (a, _)) in heads {
                let Some((b, _)) = tails.get(donor) else {
                    continue;
                };
                let (count, dosage) = own.get(donor).copied().unwrap_or((0, None));
                // Where it holds a copy-like amount it is not a join, or
                // not only one; and a join has fewer reads than its two.
                if dosage.is_some_and(|d| d >= COPY_LIKE) || count >= *a.min(b) {
                    continue;
                }
                reads += count as f64;
                could += allowed(*a, *b, stretch, length);
            }
            if could >= MIN_ALLOWED {
                rates.push(reads / could);
            }
        }
        if rates.len() < MIN_SEQUENCES {
            return Joins {
                rate: USUAL_RATE,
                noise: USUAL_NOISE,
                learned_from: 0,
            };
        }
        let rate = median(&rates).max(1e-4);
        let spread: Vec<f64> = rates
            .iter()
            .filter(|r| **r > 0.0)
            .map(|r| (r / rate).ln().abs())
            .collect();
        // The median of |x| for a normal x is 0.6745 standard deviations.
        let noise = if spread.is_empty() {
            USUAL_NOISE
        } else {
            (median(&spread) / 0.6745).max(LEAST_NOISE)
        };
        Joins {
            rate,
            noise,
            learned_from: rates.len(),
        }
    }

    /// Reads a join of the two is expected to give where they allow `could`.
    pub fn expected(&self, could: f64) -> f64 {
        self.rate * could
    }

    /// log10 of how many times likelier `count` reads are for a join
    /// expected to give `expected` than for an allele of its own, where
    /// one copy gives `per_copy` reads with a spread of `allele_noise`.
    /// The allele is given the better of one copy and two. Positive: the
    /// reads are those of a join.
    ///
    /// A join is only said to be likelier as far as it explains the reads
    /// itself. With more reads than a join of the two would give (as
    /// when there is little of one of them) and fewer than an allele
    /// holds, neither explains them, and comparing two poor explanations
    /// gives a large number that means nothing. The log-odds of a join
    /// are therefore at most [`PER_DECADE`] for every factor of ten by
    /// which the probability of a join giving this many reads or more
    /// lies above [`EXPLAINS`], and 0 below it.
    pub fn log_odds(&self, count: u64, expected: f64, per_copy: f64, allele_noise: f64) -> f64 {
        let join = log10_poisson_lognormal(count, expected, self.noise);
        let allele = log10_poisson_lognormal(count, per_copy, allele_noise)
            .max(log10_poisson_lognormal(count, 2.0 * per_copy, allele_noise));
        if join == f64::NEG_INFINITY && allele == f64::NEG_INFINITY {
            return 0.0;
        }
        let odds = (join - allele).clamp(-MOST, MOST);
        if odds <= 0.0 {
            return odds;
        }
        let reached = log10_poisson_lognormal_upper_tail(count, expected, self.noise);
        odds.min((PER_DECADE * (reached - EXPLAINS)).max(0.0))
    }

    /// Fill in `join_expected`, `join_log_odds` and `carriers_not_joined`.
    /// Needs dosage, parents and the spread of alleles around a copy.
    pub fn set(&self, observations: &mut [Observation], allele_noise: f64) {
        // Donors that hold a copy-like amount of a sequence without the
        // two it could be joined from being there with more reads.
        let mut standing: HashMap<String, usize> = HashMap::new();
        for o in observations.iter() {
            if !o.evidence.join_of_two && o.evidence.dosage.is_some_and(|d| d >= COPY_LIKE) {
                *standing.entry(o.sequence.clone()).or_default() += 1;
            }
        }
        let found: Vec<(Option<f64>, Option<f64>)> = observations
            .iter()
            .map(|o| {
                let expected = allowed_here(observations, o).map(|could| self.expected(could));
                let log_odds = expected
                    .zip(o.evidence.per_copy_reads)
                    .map(|(e, per_copy)| self.log_odds(o.count, e, per_copy, allele_noise));
                (expected, log_odds)
            })
            .collect();
        for (o, (expected, log_odds)) in observations.iter_mut().zip(found) {
            o.evidence.join_expected = expected;
            o.evidence.join_log_odds = log_odds;
            o.evidence.carriers_not_joined =
                standing.get(o.sequence.as_str()).copied().unwrap_or(0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;
    use crate::evidence::{parents, Join};

    #[test]
    fn two_sequences_allow_as_many_joins_as_the_rarer_lets_them() {
        // Equal amounts: a quarter of the reads of the two together.
        assert_eq!(allowed(400, 400, 100, 100), 200.0);
        // With little of one there is little to join, however much of
        // the other there is.
        assert!(allowed(4000, 4, 100, 100) < 4.0);
        assert_eq!(allowed(400, 0, 100, 100), 0.0);
        // Only a join within the stretch gives this sequence.
        assert_eq!(allowed(400, 400, 25, 100), 50.0);
    }

    /// A plate of `donors` donors with two alleles of one gene, 400 reads
    /// each, and `joined` reads of their join in every donor.
    fn plate(donors: usize, joined: impl Fn(usize) -> u64) -> Vec<Observation> {
        let mut observations = Vec::new();
        for donor in 0..donors {
            observations.push(observation(donor, "A", "AAAAAAAAAAAAAAAAAAAA", 400));
            observations.push(observation(donor, "A", "CAAAAAAAAAAAAAAAAAAC", 400));
            let reads = joined(donor);
            if reads > 0 {
                observations.push(observation(donor, "A", "AAAAAAAAAAAAAAAAAAAC", reads));
            }
        }
        for o in observations.iter_mut() {
            o.evidence.per_copy_reads = Some(400.0);
            o.evidence.dosage = Some(o.count as f64 / 400.0);
        }
        parents::assign(&mut observations);
        observations
    }

    #[test]
    fn the_rate_is_learned_with_the_donors_that_show_no_join() {
        // Half the donors show 18 reads of the join, half none.
        let observations = plate(12, |donor| if donor % 2 == 0 { 18 } else { 0 });
        // One sequence is too few to learn from.
        assert_eq!(Joins::fit(&observations).learned_from, 0);
        assert_eq!(Joins::fit(&observations).rate, USUAL_RATE);
        // Six such genes. The join can lie at 19 of 22 bases, so two
        // times 400 reads allow 19/22 x 200 joins in a donor; 18 reads in
        // half the donors is 9 a donor.
        let mut more = Vec::new();
        for gene in 0..6 {
            let prefix = ["GG", "GT", "TG", "TT", "GA", "TA"][gene];
            for mut o in plate(12, |donor| if donor % 2 == 0 { 18 } else { 0 }) {
                o.gene = format!("G{gene}");
                o.sequence = format!("{prefix}{}", o.sequence);
                o.evidence.parent = None;
                o.evidence.join = None;
                o.evidence.join_of_two = false;
                more.push(o);
            }
        }
        parents::assign(&mut more);
        let joins = Joins::fit(&more);
        assert_eq!(joins.learned_from, 6);
        let allowed_in_a_donor = allowed(400, 400, 19, 22);
        assert!(
            (joins.rate - 9.0 / allowed_in_a_donor).abs() < 1e-9,
            "{}",
            joins.rate
        );
    }

    #[test]
    fn few_reads_are_those_of_a_join_and_a_copy_is_an_allele() {
        let joins = Joins {
            rate: 0.05,
            noise: 0.7,
            learned_from: 10,
        };
        // 180 joins allowed: 9 reads expected of a join, 400 of an allele.
        let expected = joins.expected(180.0);
        assert_eq!(expected, 9.0);
        let few = joins.log_odds(11, expected, 400.0, 0.3);
        let copy = joins.log_odds(380, expected, 400.0, 0.3);
        assert!(few > 3.0, "{few}");
        assert!(copy < -3.0, "{copy}");
        // With little of one of the two there is next to nothing to
        // join: 11 reads are then far more than a join gives and far
        // fewer than an allele holds. Neither explains them.
        assert_eq!(joins.log_odds(11, joins.expected(4.0), 400.0, 0.3), 0.0);
        // Where an allele is the better of two poor answers, that is
        // still said.
        assert!(joins.log_odds(150, joins.expected(8.0), 400.0, 0.3) < -3.0);
        // Somewhat more than a join usually gives, and far fewer than an
        // allele holds: a join is called likelier only as far as it
        // explains the reads itself.
        let more = joins.log_odds(60, expected, 400.0, 0.3);
        assert!(more > 0.0 && more < 3.0, "{more}");
        assert_eq!(joins.log_odds(100, expected, 400.0, 0.3), 0.0);
        // Never beyond the most that is said.
        assert!(joins.log_odds(1, expected, 400_000.0, 0.1) <= MOST);
        assert_eq!(joins.log_odds(400_000, expected, 400_000.0, 0.1), -MOST);
    }

    #[test]
    fn the_columns_of_an_observation_are_filled() {
        let mut observations = plate(12, |donor| if donor == 0 { 9 } else { 0 });
        // In the last donor the joined sequence stands as an allele, one
        // of the two being absent there.
        observations.retain(|o| !(o.donor == 11 && o.sequence.starts_with('C')));
        let mut alone = observation(11, "A", "AAAAAAAAAAAAAAAAAAAC", 390);
        alone.evidence.per_copy_reads = Some(400.0);
        alone.evidence.dosage = Some(390.0 / 400.0);
        observations.push(alone);
        for o in observations.iter_mut() {
            o.evidence.parent = None;
            o.evidence.join = None;
            o.evidence.join_of_two = false;
        }
        parents::assign(&mut observations);
        let joins = Joins {
            rate: 0.05,
            noise: 0.7,
            learned_from: 10,
        };
        joins.set(&mut observations, 0.3);
        let joined = observations
            .iter()
            .find(|o| o.donor == 0 && o.count == 9)
            .unwrap();
        assert!(matches!(joined.evidence.join, Some(Join { .. })));
        // The join can lie at 19 of 20 bases: 190 allowed, 9.5 expected.
        assert_eq!(joined.evidence.join_expected, Some(9.5));
        assert!(joined.evidence.join_log_odds.unwrap() > 3.0);
        // One donor holds it as an allele, without the two.
        assert_eq!(joined.evidence.carriers_not_joined, 1);
        // A sequence that is no join has nothing to say here.
        let allele = &observations[0];
        assert_eq!(allele.evidence.join_expected, None);
        assert_eq!(allele.evidence.join_log_odds, None);
    }
}
