//! Fitting the D-gene model and scanning reads with it.

use super::model::{encode, EmpiricalDuration, IidEmission, Pwm};
use crate::error::Result;

/// What is added to every count behind the model, of a base at a place,
/// of a base inside a gene, and of a length of a gene, where one known
/// gene counts one: what no known gene has is rare, not impossible.
/// Chosen: of simulated genes that are not known, with signals that vary
/// as those of the human D genes do, as many were found at their place as
/// with a third or three times of it (88 to 89 in 100, learned from 23
/// genes); with ten times and with a tenth it were fewer (86 and 87). More
/// finds more genes with unusual signals, but blurs the three bases of a
/// heptamer that never vary and say where a gene begins.
const PSEUDOCOUNT: f64 = 0.01;

const NONAMER: usize = 9;
const SPACER: usize = 12;
const HEPTAMER: usize = 7;
/// Length of one complete recombination signal.
const SIGNAL: usize = NONAMER + SPACER + HEPTAMER;

/// One training example: a known D allele with its two signals.
#[derive(Debug, Clone, PartialEq)]
pub struct TrainingExample {
    pub pre_nonamer: String,
    pub pre_spacer: String,
    pub pre_heptamer: String,
    pub gene: String,
    pub post_heptamer: String,
    pub post_spacer: String,
    pub post_nonamer: String,
    /// How much it counts: one for a gene by itself.
    pub weight: f64,
}

/// The D gene with flanking recombination signals.
#[derive(Debug, Clone, PartialEq)]
pub struct DGeneRssHsmm {
    pub pre_nonamer: Pwm<NONAMER>,
    pub pre_spacer: Pwm<SPACER>,
    pub pre_heptamer: Pwm<HEPTAMER>,
    pub gene: IidEmission,
    pub duration: EmpiricalDuration,
    pub post_heptamer: Pwm<HEPTAMER>,
    pub post_spacer: Pwm<SPACER>,
    pub post_nonamer: Pwm<NONAMER>,
}

impl DGeneRssHsmm {
    /// Fit all components from training examples; gene lengths outside
    /// `min_gene..=max_gene` do not inform the duration model.
    pub fn fit(examples: &[TrainingExample], min_gene: usize, max_gene: usize) -> Result<Self> {
        let column = |pick: fn(&TrainingExample) -> &String| -> Vec<(&str, f64)> {
            examples
                .iter()
                .map(|example| (pick(example).as_str(), example.weight))
                .collect()
        };
        let genes = column(|e| &e.gene);
        let duration = EmpiricalDuration::fit(&genes, min_gene, max_gene, PSEUDOCOUNT)?;
        Ok(DGeneRssHsmm {
            pre_nonamer: Pwm::fit(&column(|e| &e.pre_nonamer), PSEUDOCOUNT)?,
            pre_spacer: Pwm::fit(&column(|e| &e.pre_spacer), PSEUDOCOUNT)?,
            pre_heptamer: Pwm::fit(&column(|e| &e.pre_heptamer), PSEUDOCOUNT)?,
            gene: IidEmission::fit(&genes, PSEUDOCOUNT),
            duration,
            post_heptamer: Pwm::fit(&column(|e| &e.post_heptamer), PSEUDOCOUNT)?,
            post_spacer: Pwm::fit(&column(|e| &e.post_spacer), PSEUDOCOUNT)?,
            post_nonamer: Pwm::fit(&column(|e| &e.post_nonamer), PSEUDOCOUNT)?,
        })
    }
}

/// The most probable placement of the model on a read.
///
/// All positions are 1-based and inclusive.
#[derive(Debug, Clone, PartialEq)]
pub struct Detection {
    pub prefix_start: usize,
    pub prefix_end: usize,
    pub gene_start: usize,
    pub gene_end: usize,
    pub suffix_start: usize,
    pub suffix_end: usize,
    /// Log-probability of the best placement.
    pub log_path_prob: f64,
    /// Log of the summed probability of all placements.
    pub log_total_prob: f64,
    /// Share of the total probability that falls on the other placements:
    /// how much speaks for the gene and its signals lying elsewhere in
    /// the read. Summed from those placements themselves, not taken as
    /// one minus the share of the best, which is 1 to the last digit a
    /// number holds for most reads.
    pub placement_doubt: f64,
    /// How many times better the read fits the recombination signals of a
    /// D gene, placed anywhere in it, than bases drawn at random: the
    /// logarithm to base 10 of that ratio ([`DGeneRssHsmm::scan`]).
    pub signal_log_odds: f64,
}

/// Log of the chance of one base drawn at random, taken from the score
/// of a signal for each of its bases: ln 4 is added.
const RANDOM_BASE: f64 = std::f64::consts::LN_2 * 2.0;
/// A term this far below a sum, in logs, does not change the sum: its
/// share is less than a number holds digits for.
const BELOW_NOTICE: f64 = 37.0;
/// Bases of the heptamer and the nonamer of one signal.
const SIGNAL_BASES: f64 = (HEPTAMER + NONAMER) as f64;

/// `log(exp(a) + exp(b))` without overflow.
#[inline]
fn log_add_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let max = a.max(b);
    max + (a.min(b) - max).exp().ln_1p()
}

impl DGeneRssHsmm {
    /// Log-probability of the gene state emitting `duration` bases from `start` (0-based).
    #[inline]
    fn score_gene(&self, observations: &[Option<u8>], start: usize, duration: usize) -> f64 {
        let mut total = self.duration.log_pmf(duration);
        for observation in &observations[start..start + duration] {
            match observation {
                Some(base) => total += self.gene.log_p[*base as usize],
                None => return f64::NEG_INFINITY,
            }
        }
        total
    }

    /// Evaluate every placement of the model on `sequence`; return the best
    /// one together with the total probability, or `None` if nothing fits.
    ///
    /// Two things are said about the read beside the placement. How sure
    /// the placement is: the share of the total probability on the other
    /// placements (`placement_doubt`). And whether the signals of a D
    /// gene are there at all (`signal_log_odds`): the two heptamers and
    /// the two nonamers of the model, twelve bases apart and a gene
    /// apart, at any place of the read and with any gene length with
    /// equal chance, against the same bases drawn at random, each with a
    /// chance of a quarter.
    ///
    /// Only the heptamers and nonamers count for this, but a signal that
    /// holds a base that was not read, in its spacer too, is not found,
    /// on either side of the gene, and has no odds. The spacers and
    /// the gene are what differs from one D gene to the next: the model
    /// knows them from the known genes of the plate alone, and a gene
    /// that is not among those would be held against it. (With them, the
    /// one new D gene of the example plate fits worse than random bases;
    /// by its heptamers and nonamers it fits ten million million times
    /// better.)
    pub fn scan(&self, sequence: &str) -> Option<Detection> {
        let observations = encode(sequence);
        let len = observations.len();
        let (min_gene, max_gene) = (self.duration.min_len(), self.duration.max_len());
        let shortest = SIGNAL + min_gene + SIGNAL;
        if len < shortest {
            return None;
        }

        // The signal after the gene is scored once for every place it can
        // start at, not once for every gene that ends there.
        // Beside it, how much better its heptamer and nonamer fit than
        // random bases at every place: for the log-odds. A signal with a
        // base that was not read, in its spacer too, is not found there,
        // and has no odds, on this side as on the other.
        let mut downstream_at = Vec::with_capacity(len - SIGNAL + 1);
        let mut odds_at = Vec::with_capacity(len - SIGNAL + 1);
        for start in 0..=len - SIGNAL {
            let heptamer = self.post_heptamer.score(&observations, start);
            let nonamer = self
                .post_nonamer
                .score(&observations, start + HEPTAMER + SPACER);
            let downstream =
                heptamer + self.post_spacer.score(&observations, start + HEPTAMER) + nonamer;
            downstream_at.push(downstream);
            odds_at.push(if downstream == f64::NEG_INFINITY {
                0.0
            } else {
                (heptamer + nonamer + SIGNAL_BASES * RANDOM_BASE).exp()
            });
        }
        let mut best_log = f64::NEG_INFINITY;
        let mut total_log = f64::NEG_INFINITY;
        // All placements but the best.
        let mut rest_log = f64::NEG_INFINITY;
        // The signals of all placements against random bases.
        let mut odds = 0.0f64;
        // (signal start, gene start, gene length), 0-based.
        let mut best: Option<(usize, usize, usize)> = None;

        for signal_start in 0..=(len - shortest) {
            let nonamer = self.pre_nonamer.score(&observations, signal_start);
            let heptamer = self
                .pre_heptamer
                .score(&observations, signal_start + NONAMER + SPACER);
            let mut upstream = nonamer;
            upstream += self.pre_spacer.score(&observations, signal_start + NONAMER);
            upstream += heptamer;
            if upstream == f64::NEG_INFINITY {
                continue;
            }
            let gene_start = signal_start + SIGNAL;
            // The signal after the gene may start wherever a gene of a
            // length that is tried ends and the read has room for it.
            // The odds of these places are added up anew for every start,
            // not taken as the difference of two running sums, in which
            // the places after a strong signal would be lost.
            let first = gene_start + min_gene;
            let last = (gene_start + max_gene).min(len - SIGNAL);
            if first <= last {
                let before = (nonamer + heptamer + SIGNAL_BASES * RANDOM_BASE).exp();
                odds += before * odds_at[first..=last].iter().sum::<f64>();
            }
            for duration in min_gene..=max_gene {
                let downstream_start = gene_start + duration;
                if downstream_start + SIGNAL > len {
                    break;
                }
                let downstream = downstream_at[downstream_start];
                if downstream == f64::NEG_INFINITY {
                    continue;
                }
                let gene = self.score_gene(&observations, gene_start, duration);
                if gene == f64::NEG_INFINITY {
                    continue;
                }
                let total = upstream + gene + downstream;
                total_log = log_add_exp(total_log, total);
                // Whichever of the two is not the best goes to the rest,
                // unless it is too small to change that sum at all.
                let other = if total > best_log {
                    best = Some((signal_start, gene_start, duration));
                    std::mem::replace(&mut best_log, total)
                } else {
                    total
                };
                if other > rest_log - BELOW_NOTICE {
                    rest_log = log_add_exp(rest_log, other);
                }
            }
        }

        let (signal_start, gene_start, duration) = best?;
        // Without knowing more, the signal starts at any place that
        // leaves room for the shortest gene, and the gene has any of the
        // lengths tried, each as likely as the other.
        let starts = (len - shortest + 1) as f64;
        let lengths = (max_gene - min_gene + 1) as f64;
        let signal_log_odds = (odds / (starts * lengths)).log10();
        Some(Detection {
            prefix_start: signal_start + 1,
            prefix_end: signal_start + SIGNAL,
            gene_start: gene_start + 1,
            gene_end: gene_start + duration,
            suffix_start: gene_start + duration + 1,
            suffix_end: gene_start + duration + SIGNAL,
            log_path_prob: best_log,
            log_total_prob: total_log,
            placement_doubt: (rest_log - total_log).exp(),
            signal_log_odds,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PRE_NONAMER: &str = "GGTTTTTGT";
    const PRE_SPACER: &str = "ACTGATCGATCA";
    const PRE_HEPTAMER: &str = "CACTGTG";
    const POST_HEPTAMER: &str = "CACAGTG";
    const POST_SPACER: &str = "TTGACCGATGAC";
    const POST_NONAMER: &str = "ACAAAAACC";

    fn example(gene: &str) -> TrainingExample {
        TrainingExample {
            pre_nonamer: PRE_NONAMER.into(),
            pre_spacer: PRE_SPACER.into(),
            pre_heptamer: PRE_HEPTAMER.into(),
            gene: gene.into(),
            post_heptamer: POST_HEPTAMER.into(),
            post_spacer: POST_SPACER.into(),
            post_nonamer: POST_NONAMER.into(),
            weight: 1.0,
        }
    }

    fn read(gene: &str) -> String {
        format!(
            "TTTTTTCCCCCCGGGGGG{PRE_NONAMER}{PRE_SPACER}{PRE_HEPTAMER}{gene}{POST_HEPTAMER}{POST_SPACER}{POST_NONAMER}AAACCCGGGTTTAAA"
        )
    }

    #[test]
    fn locates_a_d_gene_between_its_signals() {
        let genes = [
            "GGTATAGTGGGAGCTAC",
            "AGGATATTGTAGTGGTGGTAGC",
            "GTATTACTATGGTTCGGGGAGTTATTATAAC",
        ];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        let novel = "GGTATAGTGGGAGGTAC";
        let sequence = read(novel);
        let detection = model.scan(&sequence).unwrap();
        assert_eq!(
            &sequence[detection.gene_start - 1..detection.gene_end],
            novel
        );
        assert_eq!(
            &sequence[detection.prefix_start - 1..detection.prefix_end].len(),
            &28
        );
        assert_eq!(detection.suffix_end - detection.suffix_start + 1, 28);
        assert!(detection.placement_doubt < 0.1);
        assert!(
            detection.signal_log_odds > 3.0,
            "{}",
            detection.signal_log_odds
        );
        assert!(detection.log_total_prob >= detection.log_path_prob);
    }

    #[test]
    fn a_base_changed_in_a_heptamer_leaves_the_gene_where_it_is() {
        let genes = [
            "GGTATAGTGGGAGCTAC",
            "AGGATATTGTAGTGGTGGTAGC",
            "GTATTACTATGGTTCGGGGAGTTATTATAAC",
        ];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        for gene in genes {
            let usual = read(gene);
            let before = usual.find(PRE_HEPTAMER).unwrap();
            let after = before + PRE_HEPTAMER.len() + gene.len();
            for start in [before, after] {
                for at in start..start + 7 {
                    for base in ["A", "C", "G", "T"] {
                        if &usual[at..at + 1] == base {
                            continue;
                        }
                        let mut changed = usual.clone();
                        changed.replace_range(at..at + 1, base);
                        let detection = model.scan(&changed).unwrap();
                        // The gene is cut out at the same two places, so
                        // a known gene stays known; and the signals still
                        // fit better than random bases.
                        assert_eq!(
                            &changed[detection.gene_start - 1..detection.gene_end],
                            gene,
                            "{base} at {at}"
                        );
                        assert!(
                            detection.signal_log_odds > 0.0,
                            "{base} at {at}: {}",
                            detection.signal_log_odds
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn the_doubt_about_a_placement_is_summed_from_the_other_placements() {
        let genes = ["GGTATAGTGGGAGCTAC", "AGGATATTGTAGTGGTGGTAGC"];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        let detection = model.scan(&read(genes[0])).unwrap();
        // Far too small to be told from the share of the best placement,
        // which is 1 to the last digit; and not nothing.
        assert!(detection.placement_doubt > 0.0);
        assert!(
            detection.placement_doubt < 1e-9,
            "{}",
            detection.placement_doubt
        );
        assert_eq!(
            (detection.log_path_prob - detection.log_total_prob).exp(),
            1.0
        );
        // The two shares make up the whole.
        let ambiguous = model
            .scan(&format!("{}{}", read(genes[0]), read(genes[1])))
            .unwrap();
        let best = (ambiguous.log_path_prob - ambiguous.log_total_prob).exp();
        assert!((best + ambiguous.placement_doubt - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_read_without_a_d_gene_fits_random_bases_better_than_the_model() {
        let genes = ["GGTATAGTGGGAGCTAC", "AGGATATTGTAGTGGTGGTAGC"];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        let with = model.scan(&read(genes[1])).unwrap();
        assert!(with.signal_log_odds > 10.0, "{}", with.signal_log_odds);
        // The model still places a gene in it, and is sure where: the
        // doubt about the placement says nothing about whether a gene is
        // there.
        let without = model
            .scan("CAGGTGCAGCTGGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTCTCCTGCAAGGCTTCTGGATACACCTTCACCGGCTACTATATGCACTGGGTGCGACAGGCCCCTGGACAAGGGCTTGAGTGGATGGGA")
            .unwrap();
        assert!(without.signal_log_odds < 0.0, "{}", without.signal_log_odds);
    }

    #[test]
    fn a_signal_with_an_unread_base_is_not_found_on_either_side_of_the_gene() {
        let genes = ["GGTATAGTGGGAGCTAC", "AGGATATTGTAGTGGTGGTAGC"];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        let usual = read(genes[0]);
        let whole = model.scan(&usual).unwrap().signal_log_odds;
        let unread_at = |at: usize| {
            let mut unread = usual.clone();
            unread.replace_range(at..at + 1, "N");
            unread
        };
        // An N in the spacer before the gene and one in the spacer after
        // it: either signal is lost, and with it the odds of the gene
        // between them. Before, the N after the gene took nothing away.
        for spacer in [PRE_SPACER, POST_SPACER] {
            let unread = unread_at(usual.find(spacer).unwrap() + 5);
            let odds = model.scan(&unread).unwrap().signal_log_odds;
            assert!(odds < whole - 5.0, "N in {spacer}: {odds} {whole}");
            let expected = odds_one_by_one(&model, &unread);
            assert!(
                ((odds - expected) / expected).abs() < 1e-9,
                "N in {spacer}: {odds} {expected}"
            );
        }
    }

    /// The log-odds of the signals of `sequence`, added up placement by
    /// placement, as [`DGeneRssHsmm::scan`] describes it.
    fn odds_one_by_one(model: &DGeneRssHsmm, sequence: &str) -> f64 {
        let observations = encode(sequence);
        let len = observations.len();
        let (min_gene, max_gene) = (model.duration.min_len(), model.duration.max_len());
        let random = 16.0 * 4f64.ln();
        let mut odds = 0.0;
        for signal_start in 0..=len - (SIGNAL + min_gene + SIGNAL) {
            if model
                .pre_spacer
                .score(&observations, signal_start + NONAMER)
                == f64::NEG_INFINITY
            {
                continue;
            }
            let before = model.pre_nonamer.score(&observations, signal_start)
                + model
                    .pre_heptamer
                    .score(&observations, signal_start + NONAMER + SPACER)
                + random;
            for gene in min_gene..=max_gene {
                let start = signal_start + SIGNAL + gene;
                if start + SIGNAL > len {
                    break;
                }
                if model.post_spacer.score(&observations, start + HEPTAMER) == f64::NEG_INFINITY {
                    continue;
                }
                let after = model.post_heptamer.score(&observations, start)
                    + model
                        .post_nonamer
                        .score(&observations, start + HEPTAMER + SPACER)
                    + random;
                odds += (before + after).exp();
            }
        }
        let starts = (len - (SIGNAL + min_gene + SIGNAL) + 1) as f64;
        let lengths = (max_gene - min_gene + 1) as f64;
        (odds / (starts * lengths)).log10()
    }

    #[test]
    fn the_odds_of_the_places_after_a_strong_signal_are_not_lost() {
        let genes = ["GGTATAGTGGGAGCTAC", "AGGATATTGTAGTGGTGGTAGC"];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, 10, 40).unwrap();
        // A signal after a gene at the head of the read, where no gene can
        // end, and no D gene after it: every place that counts lies after
        // the strong one. Before, its odds were taken from a running sum
        // that held the strong one too, and were lost in its last digits.
        let sequence = format!(
            "{POST_HEPTAMER}{POST_SPACER}{POST_NONAMER}CAGGTGCAGCTGGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTCTCCTGCAAGGCTTCTGGATACACCTTCACCGGCTACTATATGCACTGGGTGCGACAGG"
        );
        let found = model.scan(&sequence).unwrap().signal_log_odds;
        let expected = odds_one_by_one(&model, &sequence);
        assert!(
            ((found - expected) / expected).abs() < 1e-9,
            "{found} {expected}"
        );
        // The same holds of a read with a D gene.
        let with = read(genes[1]);
        let found = model.scan(&with).unwrap().signal_log_odds;
        let expected = odds_one_by_one(&model, &with);
        assert!(
            ((found - expected) / expected).abs() < 1e-9,
            "{found} {expected}"
        );
    }

    #[test]
    fn short_or_ambiguous_reads_yield_nothing() {
        let model = DGeneRssHsmm::fit(&[example("GGTATAGTGGGAGCTAC")], 10, 40).unwrap();
        assert!(model.scan("ACGT").is_none());
        assert!(model.scan(&"N".repeat(200)).is_none());
    }

    #[test]
    fn log_add_exp_handles_infinities() {
        assert_eq!(log_add_exp(f64::NEG_INFINITY, -3.0), -3.0);
        assert_eq!(log_add_exp(-3.0, f64::NEG_INFINITY), -3.0);
        assert!((log_add_exp(0.0, 0.0) - 2f64.ln()).abs() < 1e-15);
    }
}
