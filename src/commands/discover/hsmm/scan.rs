//! Fitting the D-gene model and scanning reads with it.
//!
//! A placement of the model takes some bases of a read for signals and
//! gene and leaves the others. The bases left are taken for bases drawn
//! at random, each of the four with a chance of a quarter, so that every
//! placement accounts for the whole read and two placements can be held
//! against each other. It is the same to divide the probability of every
//! base that a placement does take by a quarter ([`RANDOM_BASE`]). Were
//! the bases left not counted at all, a placement would lose about three
//! quarters of its probability with every base it takes more, and long
//! genes would be cut short wherever something like a signal lies in
//! them.

use super::model::{encode, EmpiricalDuration, IidEmission, Pwm};
use super::signals::{Signals, HEPTAMER, NONAMER};
use crate::commands::search::exact::signal::{
    HEPTAMER_AFTER, HEPTAMER_BEFORE, NONAMER_AFTER, NONAMER_BEFORE,
};
use crate::error::Result;

/// What is added to every count behind the model, of a base at a place,
/// of a base inside a gene, and of a length of a gene, where the known
/// genes of one origin count one ([`super::training`]): what no known
/// gene has is rare, not impossible. Chosen, with [`USUAL_COUNTS`],
/// [`SPACER_PSEUDOCOUNT`] and the least log-odds, on the D genes of the
/// human heavy chain with the signals they have in the genome, left out
/// of the database one by one, by family, and all but six
/// (`tests/dgenes_genome.rs`); held to those of the mouse, which had no
/// part in the choice. With three times of it reads of other places are
/// taken for D genes.
pub(super) const PSEUDOCOUNT: f64 = 0.1;

/// The same for a base of a spacer. The spacers of genes of different
/// origin have little in common: what the known genes have there speaks
/// for a new gene of one of their families, and hardly against another.
/// Counted like the bases of the heptamers, twelve bases that no known
/// gene has outweigh a heptamer and a nonamer, and the gene is placed
/// elsewhere. Chosen: from one to no use of the spacers at all, as many
/// genes are found, within 1 in 100.
pub(super) const SPACER_PSEUDOCOUNT: f64 = 3.0;

/// The heptamer and the nonamer most genes have count like those of the
/// known genes of one origin more. They are the same in all loci and all
/// jawed vertebrates, as one enzyme cuts there: a model that has seen
/// two or three genes need not learn them anew. Beside many known genes
/// they weigh little.
pub(super) const USUAL_COUNTS: f64 = 1.0;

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
    /// How much it counts: one for the genes of one origin together.
    pub weight: f64,
}

/// The D gene with flanking recombination signals.
#[derive(Debug, Clone, PartialEq)]
pub struct DGeneRssHsmm {
    pub pre_nonamer: Pwm,
    pub pre_spacer: Pwm,
    pub pre_heptamer: Pwm,
    pub gene: IidEmission,
    pub duration: EmpiricalDuration,
    pub post_heptamer: Pwm,
    pub post_spacer: Pwm,
    pub post_nonamer: Pwm,
}

impl DGeneRssHsmm {
    /// Fit all components from training examples with signals of the
    /// lengths of `signals`; gene lengths outside `min_gene..=max_gene`
    /// do not inform the duration model.
    pub fn fit(
        examples: &[TrainingExample],
        signals: Signals,
        min_gene: usize,
        max_gene: usize,
    ) -> Result<Self> {
        let column = |pick: fn(&TrainingExample) -> &String| -> Vec<(&str, f64)> {
            examples
                .iter()
                .map(|example| (pick(example).as_str(), example.weight))
                .collect()
        };
        let motif = |pick: fn(&TrainingExample) -> &String, usual: &'static str| {
            let mut seen = column(pick);
            seen.push((usual, USUAL_COUNTS));
            Pwm::fit(&seen, usual.len(), PSEUDOCOUNT)
        };
        let spacer = |pick: fn(&TrainingExample) -> &String, length: usize| {
            Pwm::fit(&column(pick), length, SPACER_PSEUDOCOUNT)
        };
        let (before, after) = (signals.before.bases(), signals.after.bases());
        let genes = column(|e| &e.gene);
        let duration = EmpiricalDuration::fit(&genes, min_gene, max_gene, PSEUDOCOUNT)?;
        Ok(DGeneRssHsmm {
            pre_nonamer: motif(|e| &e.pre_nonamer, NONAMER_BEFORE)?,
            pre_spacer: spacer(|e| &e.pre_spacer, before)?,
            pre_heptamer: motif(|e| &e.pre_heptamer, HEPTAMER_BEFORE)?,
            gene: IidEmission::fit(&genes, PSEUDOCOUNT),
            duration,
            post_heptamer: motif(|e| &e.post_heptamer, HEPTAMER_AFTER)?,
            post_spacer: spacer(|e| &e.post_spacer, after)?,
            post_nonamer: motif(|e| &e.post_nonamer, NONAMER_AFTER)?,
        })
    }

    /// Bases of the signal before the gene.
    fn bases_before(&self) -> usize {
        NONAMER + self.pre_spacer.length() + HEPTAMER
    }

    /// Bases of the signal after the gene.
    fn bases_after(&self) -> usize {
        HEPTAMER + self.post_spacer.length() + NONAMER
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
    /// How many times more probable the read is with the best placement
    /// than drawn at random, as a natural logarithm.
    pub log_path_prob: f64,
    /// The same with all placements, summed.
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
    /// The same of one signal alone, at the place reported: of the two,
    /// the one that fits less well. A gene lies between two signals, and
    /// one that fits well makes up in `signal_log_odds` for bases that
    /// are no signal on the other side.
    pub weaker_signal_log_odds: f64,
}

impl Detection {
    /// Whether the read shows the two signals of a D gene: together they
    /// reach `least`, and neither falls below it where that is less than
    /// nought, or below nought. A signal that fits worse than bases drawn
    /// at random is none.
    pub fn shows_both_signals(&self, least: f64) -> bool {
        self.signal_log_odds >= least && self.weaker_signal_log_odds >= least.min(0.0)
    }
}

/// Log of the chance of one base drawn at random, taken from the score
/// of every base a placement takes: ln 4 is added.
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
    /// Of a gene that ends before each base of a read, from its first
    /// base on: the sum of how much better its bases fit a gene than
    /// random bases, and the unread bases among them. The difference of
    /// two places is what lies between them.
    fn gene_up_to(&self, observations: &[Option<u8>]) -> Vec<(f64, usize)> {
        let mut sums = Vec::with_capacity(observations.len() + 1);
        let (mut better, mut unread) = (0.0, 0);
        sums.push((better, unread));
        for observation in observations {
            match observation {
                Some(base) => better += self.gene.log_p[*base as usize] + RANDOM_BASE,
                None => unread += 1,
            }
            sums.push((better, unread));
        }
        sums
    }

    /// Evaluate every placement of the model on `sequence`; return the best
    /// one together with the total probability, or `None` if nothing fits.
    ///
    /// Two things are said about the read beside the placement. How sure
    /// the placement is: the share of the total probability on the other
    /// placements (`placement_doubt`). And whether the signals of a D
    /// gene are there at all (`signal_log_odds`): the two heptamers and
    /// the two nonamers of the model, a spacer apart and a gene apart,
    /// at any place of the read and with any gene length with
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
        let (bases_before, bases_after) = (self.bases_before(), self.bases_after());
        let (spacer_before, spacer_after) = (self.pre_spacer.length(), self.post_spacer.length());
        let shortest = bases_before + min_gene + bases_after;
        // What a placement has beside the two signals, the gene and the
        // chance of its length: the same for every placement.
        let of_signals = (bases_before + bases_after) as f64 * RANDOM_BASE;
        let gene_up_to = self.gene_up_to(&observations);
        if len < shortest {
            return None;
        }

        // The signal after the gene is scored once for every place it can
        // start at, not once for every gene that ends there.
        // Beside it, how much better its heptamer and nonamer fit than
        // random bases at every place: for the log-odds. A signal with a
        // base that was not read, in its spacer too, is not found there,
        // and has no odds, on this side as on the other.
        let mut downstream_at = Vec::with_capacity(len - bases_after + 1);
        let mut odds_at = Vec::with_capacity(len - bases_after + 1);
        for start in 0..=len - bases_after {
            let heptamer = self.post_heptamer.score(&observations, start);
            let nonamer = self
                .post_nonamer
                .score(&observations, start + HEPTAMER + spacer_after);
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
                .score(&observations, signal_start + NONAMER + spacer_before);
            let mut upstream = nonamer;
            upstream += self.pre_spacer.score(&observations, signal_start + NONAMER);
            upstream += heptamer;
            if upstream == f64::NEG_INFINITY {
                continue;
            }
            let gene_start = signal_start + bases_before;
            // The signal after the gene may start wherever a gene of a
            // length that is tried ends and the read has room for it.
            // The odds of these places are added up anew for every start,
            // not taken as the difference of two running sums, in which
            // the places after a strong signal would be lost.
            let first = gene_start + min_gene;
            let last = (gene_start + max_gene).min(len - bases_after);
            if first <= last {
                let before = (nonamer + heptamer + SIGNAL_BASES * RANDOM_BASE).exp();
                odds += before * odds_at[first..=last].iter().sum::<f64>();
            }
            for duration in min_gene..=max_gene {
                let downstream_start = gene_start + duration;
                if downstream_start + bases_after > len {
                    break;
                }
                let downstream = downstream_at[downstream_start];
                if downstream == f64::NEG_INFINITY {
                    continue;
                }
                let (gene_before, gene_after) =
                    (gene_up_to[gene_start], gene_up_to[downstream_start]);
                if gene_after.1 > gene_before.1 {
                    // A base of the gene was not read, and it stays in
                    // every longer gene.
                    break;
                }
                let gene = self.duration.log_pmf(duration) + gene_after.0 - gene_before.0;
                let total = of_signals + upstream + gene + downstream;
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
        let alone = |heptamer: f64, nonamer: f64| {
            (heptamer + nonamer + SIGNAL_BASES * RANDOM_BASE) / std::f64::consts::LN_10
        };
        let after = gene_start + duration;
        let weaker_signal_log_odds = alone(
            (self.pre_heptamer).score(&observations, signal_start + NONAMER + spacer_before),
            self.pre_nonamer.score(&observations, signal_start),
        )
        .min(alone(
            self.post_heptamer.score(&observations, after),
            (self.post_nonamer).score(&observations, after + HEPTAMER + spacer_after),
        ));
        Some(Detection {
            prefix_start: signal_start + 1,
            prefix_end: gene_start,
            gene_start: gene_start + 1,
            gene_end: gene_start + duration,
            suffix_start: gene_start + duration + 1,
            suffix_end: gene_start + duration + bases_after,
            log_path_prob: best_log,
            log_total_prob: total_log,
            placement_doubt: (rest_log - total_log).exp(),
            signal_log_odds,
            weaker_signal_log_odds,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::search::exact::Spacer;

    /// The signals of the D genes of the heavy chain.
    const HEAVY: Signals = Signals {
        before: Spacer::Twelve,
        after: Spacer::Twelve,
    };
    const SPACER: usize = 12;
    const SIGNAL: usize = NONAMER + SPACER + HEPTAMER;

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
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
    fn a_signal_on_one_side_alone_shows_no_gene() {
        let genes = [
            "GGTATAGTGGGAGCTAC",
            "AGGATATTGTAGTGGTGGTAGC",
            "GTATTACTATGGTTCGGGGAGTTATTATAAC",
        ];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
        let whole = read(genes[0]);
        let detection = model.scan(&whole).unwrap();
        assert!(detection.weaker_signal_log_odds > 5.0);
        assert!(detection.shows_both_signals(0.0));
        // The read ends in the signal after the gene, or begins in the one
        // before it; made-up bases in their place.
        let before = whole.find(PRE_HEPTAMER).unwrap();
        let after = before + PRE_HEPTAMER.len() + genes[0].len();
        let other = "TCGGATCCTTGAGGCTAAGCTCGGATTACGCTAGGCTTAACGGTCATTCGG";
        for one_sided in [
            format!("{}{other}", &whole[..after]),
            format!("{other}{}", &whole[before + PRE_HEPTAMER.len()..]),
        ] {
            let detection = model.scan(&one_sided).unwrap();
            assert!(detection.weaker_signal_log_odds < 0.0, "{detection:?}");
            assert!(!detection.shows_both_signals(0.0));
            // As far down as is asked for, on each side.
            assert!(detection.shows_both_signals(-1000.0));
        }
    }

    #[test]
    fn a_base_changed_in_a_heptamer_leaves_the_gene_where_it_is() {
        let genes = [
            "GGTATAGTGGGAGCTAC",
            "AGGATATTGTAGTGGTGGTAGC",
            "GTATTACTATGGTTCGGGGAGTTATTATAAC",
        ];
        let examples: Vec<TrainingExample> = genes.iter().map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
        // As many as the known genes of a plate, and more: the more is
        // known of the signals, the less doubt there is.
        let known = genes.iter().cycle().take(20);
        let examples: Vec<TrainingExample> = known.map(|g| example(g)).collect();
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
        let model = DGeneRssHsmm::fit(&examples, HEAVY, 10, 40).unwrap();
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
        let model = DGeneRssHsmm::fit(&[example("GGTATAGTGGGAGCTAC")], HEAVY, 10, 40).unwrap();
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
