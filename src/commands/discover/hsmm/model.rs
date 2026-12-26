//! Model components of the D-gene hidden semi-Markov model.
//!
//! The model describes a D gene embedded in its two recombination signals:
//!
//! ```text
//! nonamer(9) spacer heptamer(7)  D gene (variable)  heptamer(7) spacer nonamer(9)
//! ```
//!
//! A spacer has 12 or 23 bases, on either side the same in all D genes of
//! a locus ([`super::signals`]).
//!
//! Signal elements are fixed-length states with position-specific emission
//! probabilities; the gene is a variable-duration state with i.i.d. base
//! emissions and an explicit length distribution.

use crate::error::{Error, Result};
use crate::seq::dna::base_index;

/// Position-specific log-probabilities of a fixed-length motif.
#[derive(Debug, Clone, PartialEq)]
pub struct Pwm {
    log_p: Vec<[f64; 4]>,
}

impl Pwm {
    /// Estimate from example motifs of `length` bases, each with the
    /// weight it counts with, with additive smoothing. Characters other
    /// than A, C, G, T contribute no count.
    pub fn fit(motifs: &[(&str, f64)], length: usize, pseudocount: f64) -> Result<Self> {
        if motifs.is_empty() {
            return Err(Error::invalid("Cannot fit a motif model without examples"));
        }
        let mut counts = vec![[pseudocount; 4]; length];
        for (motif, weight) in motifs {
            let motif = motif.as_bytes();
            if motif.len() != length {
                return Err(Error::invalid(format!(
                    "Training motif '{}' is {} nt long, expected {length}; \
                     the known D match it came from lies too close to a read end",
                    String::from_utf8_lossy(motif),
                    motif.len()
                )));
            }
            for (position, &base) in motif.iter().enumerate() {
                if let Some(index) = base_index(base) {
                    counts[position][index] += weight;
                }
            }
        }
        let log_p = (counts.into_iter())
            .map(|row| {
                let inverse = 1.0 / row.iter().sum::<f64>();
                row.map(|count| (count * inverse).ln())
            })
            .collect();
        Ok(Pwm { log_p })
    }

    /// The bases of the motif.
    pub fn length(&self) -> usize {
        self.log_p.len()
    }

    /// Log-probability of the window of `observations` starting at `start`
    /// (0-based); negative infinity if it contains an unknown base.
    #[inline]
    pub fn score(&self, observations: &[Option<u8>], start: usize) -> f64 {
        let mut total = 0.0;
        let window = &observations[start..start + self.length()];
        for (row, observation) in self.log_p.iter().zip(window) {
            match *observation {
                Some(base) => total += row[base as usize],
                None => return f64::NEG_INFINITY,
            }
        }
        total
    }

    /// Probabilities of A, C, G and T at every position of the motif.
    pub fn probabilities(&self) -> Vec<[f64; 4]> {
        self.log_p.iter().map(|row| row.map(f64::exp)).collect()
    }

    /// Log-probability of a motif given as text.
    pub fn log_prob(&self, motif: &str) -> f64 {
        debug_assert_eq!(motif.len(), self.length());
        let observations = encode(motif);
        self.score(&observations, 0)
    }
}

/// Position-independent base log-probabilities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IidEmission {
    pub log_p: [f64; 4],
}

impl IidEmission {
    /// Estimate base frequencies over all example sequences, each with
    /// the weight it counts with.
    pub fn fit(sequences: &[(&str, f64)], pseudocount: f64) -> Self {
        let mut counts = [pseudocount; 4];
        for (sequence, weight) in sequences {
            for &base in sequence.as_bytes() {
                if let Some(index) = base_index(base) {
                    counts[index] += weight;
                }
            }
        }
        let inverse = 1.0 / counts.iter().sum::<f64>();
        IidEmission {
            log_p: counts.map(|c| (c * inverse).ln()),
        }
    }
}

/// The length distribution of the gene state: smoothed and empirical,
/// on `min_len..=max_len`.
#[derive(Debug, Clone, PartialEq)]
pub struct EmpiricalDuration {
    min_len: usize,
    max_len: usize,
    log_p: Vec<f64>,
}

impl EmpiricalDuration {
    /// Estimate from example sequences, each with the weight it counts
    /// with, with additive smoothing.
    pub fn fit(
        sequences: &[(&str, f64)],
        min_len: usize,
        max_len: usize,
        pseudocount: f64,
    ) -> Result<Self> {
        if min_len > max_len {
            return Err(Error::invalid(format!(
                "Minimum gene length {min_len} exceeds maximum gene length {max_len}"
            )));
        }
        let mut counts = vec![pseudocount; max_len - min_len + 1];
        for (sequence, weight) in sequences {
            let len = sequence.len();
            if (min_len..=max_len).contains(&len) {
                counts[len - min_len] += weight;
            }
        }
        let inverse = 1.0 / counts.iter().sum::<f64>();
        Ok(EmpiricalDuration {
            min_len,
            max_len,
            log_p: counts.into_iter().map(|c| (c * inverse).ln()).collect(),
        })
    }

    pub fn min_len(&self) -> usize {
        self.min_len
    }

    pub fn max_len(&self) -> usize {
        self.max_len
    }

    /// Log-probability of duration `len` (`min_len <= len <= max_len`).
    #[inline]
    pub fn log_pmf(&self, len: usize) -> f64 {
        self.log_p[len - self.min_len]
    }
}

/// Encode a read as base indices; `None` for anything but A, C, G, T.
pub fn encode(sequence: &str) -> Vec<Option<u8>> {
    sequence
        .bytes()
        .map(|b| base_index(b).map(|i| i as u8))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encoding_marks_unknown_bases() {
        assert_eq!(encode("ACGT"), vec![Some(0), Some(1), Some(2), Some(3)]);
        assert_eq!(encode("N"), vec![None]);
    }

    #[test]
    fn pwm_rows_are_normalised_and_score_unknown_as_impossible() {
        let pwm = Pwm::fit(&[("ACG", 1.0), ("ACT", 1.0), ("AAG", 1.0)], 3, 0.01).unwrap();
        for row in &pwm.log_p {
            let total: f64 = row.iter().map(|l| l.exp()).sum();
            assert!((total - 1.0).abs() < 1e-12);
        }
        assert!(pwm.log_prob("ACG") > pwm.log_prob("TTT"));
        assert_eq!(pwm.log_prob("ANG"), f64::NEG_INFINITY);
        assert!(Pwm::fit(&[("AC", 1.0)], 3, 0.01).is_err());
    }

    #[test]
    fn iid_emission_with_uniform_counts() {
        let e = IidEmission::fit(&[("ACGT", 1.0)], 0.0);
        for l in e.log_p {
            assert!((l - 0.25f64.ln()).abs() < 1e-15);
        }
    }

    #[test]
    fn empirical_duration_prefers_observed_lengths() {
        let d = EmpiricalDuration::fit(&[("AAAA", 2.0), ("AAAAAA", 1.0)], 3, 8, 0.01).unwrap();
        assert!(d.log_pmf(4) > d.log_pmf(6));
        assert!(d.log_pmf(6) > d.log_pmf(5));
        let total: f64 = (3..=8).map(|l| d.log_pmf(l).exp()).sum();
        assert!((total - 1.0).abs() < 1e-12);
    }
}
