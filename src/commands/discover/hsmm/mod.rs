//! `discover dgenes`: detect D genes with a hidden semi-Markov model of the
//! gene and its recombination signals.
//!
//! The model is trained on the donor-supported known D alleles found by
//! exact search, then every read is scanned for the most probable
//! signal-gene-signal placement. Detected genes are collapsed per well and
//! donor and named after the nearest database allele.

mod gather;
pub mod model;
mod report;
pub mod scan;
pub mod signals;
mod training;

use std::path::{Path, PathBuf};

use rayon::prelude::*;

use self::gather::{Around, Collapsed, Detected};
use self::report::{annotate, apply_output_filters, written, BY_NEAREST, COLUMNS};
use self::scan::{DGeneRssHsmm, Detection};
use self::signals::Signals;
use self::training::Training;
use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::commands::search::exact::rows::CountRow;
use crate::commands::search::exact::{
    exact_search, ExactSearch, ExactSearchSettings, FlankMode, Nothing, SpacerRule,
    ThresholdOptions, Thresholds,
};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::logging::with_thousands;
use crate::logging::Progress;
use crate::seq::dna::only_bases;
use crate::seq::reads_input;
use crate::seq::slice::range;
use crate::seq::{load_database, Allele, GeneType, Reads};
use crate::{info, warn};

const FLANK_COLUMNS: [&str; 6] = [
    "pre_nonamer",
    "pre_spacer",
    "pre_heptamer",
    "post_heptamer",
    "post_spacer",
    "post_nonamer",
];

/// What `discover dgenes` works with unless told otherwise.
///
/// The numbers of reads, the ratios and the doubt were chosen and not
/// derived. On two made-up plates, with a third of the human D genes left
/// out of the database at a time, all of them are found again and nothing
/// else is reported, and 3 to 40 reads or a ratio of 0.05 to 0.6 to learn
/// from and a doubt of 0.1 to 0.7 change nothing. `MIN_COUNT` and
/// `MIN_RATIO` decide in how many donors a gene is found
/// (docs/commands.md).
pub mod usual {
    pub const TRAIN_MIN_COUNT: i64 = 10;
    pub const TRAIN_MIN_RATIO: f64 = 0.2;
    pub const MAX_PLACEMENT_DOUBT: f64 = 0.3;
    /// The shortest and the longest D gene that is looked for: these, or
    /// the shortest and the longest known allele where that is shorter or
    /// longer. The D genes of the T cell receptor delta chain are 8, 9
    /// and 13 bases long, and a known allele that is not looked for is
    /// not found.
    pub const MIN_GENE_LENGTH: usize = 10;
    pub const MAX_GENE_LENGTH: usize = 70;
    /// A read must fit the signals of a D gene ten times better than
    /// random bases. Of 1,500 stretches of the human genome beside the D
    /// genes, one in 1,000 or fewer reach it by chance.
    pub const MIN_SIGNAL_LOG_ODDS: f64 = 1.0;
    /// No heptamer is held to a threshold of its own: a D gene with an
    /// unusual heptamer is still a D gene.
    pub const MIN_HEPTAMER: f64 = 0.0;
    pub const MIN_COUNT: i64 = 10;
    pub const MIN_RATIO: f64 = 0.2;
}

#[derive(Debug, Clone)]
pub struct HsmmParams {
    pub tsv: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    /// The least reads of a known allele, relative to the donor's best
    /// allele of its gene, for it to be learned from
    /// (`--train-min-ratio`).
    pub train_min_ratio: f64,
    /// The least reads of a known allele for it to be learned from
    /// (`--train-min-count`).
    pub train_min_count: i64,
    /// The largest doubt about where the gene lies in a read (0 to 1).
    pub max_placement_doubt: f64,
    /// The least log-odds of the signals of a D gene in a read.
    pub min_signal_log_odds: f64,
    /// Shortest gene looked for (0 = [`usual::MIN_GENE_LENGTH`] or the
    /// shortest known allele).
    pub min_gene_len: usize,
    /// Longest gene looked for (0 = [`usual::MAX_GENE_LENGTH`] or the
    /// longest known allele).
    pub max_gene_len: usize,
    /// Use only the first `limit` reads (0 = all).
    pub limit: usize,
    /// The least reads of a sequence for it to be reported
    /// (`--min-count`).
    pub min_count: i64,
    /// The least reads of a sequence relative to the best of its gene in
    /// the well, for it to be reported (`--min-ratio`).
    pub min_ratio: f64,
    /// Minimum probability of the upstream heptamer (0 disables).
    pub min_heptamer_prob_pre: f64,
    /// Minimum probability of the downstream heptamer (0 disables).
    pub min_heptamer_prob_post: f64,
}

impl HsmmParams {
    /// The command as it runs without any option.
    pub fn usual(tsv: PathBuf, fasta: PathBuf, output: PathBuf) -> Self {
        HsmmParams {
            tsv,
            fasta,
            output,
            train_min_ratio: usual::TRAIN_MIN_RATIO,
            train_min_count: usual::TRAIN_MIN_COUNT,
            max_placement_doubt: usual::MAX_PLACEMENT_DOUBT,
            min_signal_log_odds: usual::MIN_SIGNAL_LOG_ODDS,
            min_gene_len: 0,
            max_gene_len: 0,
            limit: 0,
            min_count: usual::MIN_COUNT,
            min_ratio: usual::MIN_RATIO,
            min_heptamer_prob_pre: usual::MIN_HEPTAMER,
            min_heptamer_prob_post: usual::MIN_HEPTAMER,
        }
    }
}

/// Where the learned model is written: the name of the output, without
/// `.gz`, followed by `.model.tsv`.
pub fn model_path(output: &Path) -> PathBuf {
    let name = output.to_string_lossy();
    PathBuf::from(format!(
        "{}.model.tsv",
        name.strip_suffix(".gz").unwrap_or(&name)
    ))
}

/// The learned model as a table: what the reads are searched with.
///
/// One row per position of each signal part (named as the flank columns
/// of the result) with the shares of A, C, G and T there; one row `gene`
/// with the shares of the bases anywhere inside a gene; and one row
/// `gene_length` per length considered, with its probability. `genes` is
/// the number of genes behind all of it (`examples`), of which those of
/// one origin count once together ([`training`]).
pub fn model_frame(model: &DGeneRssHsmm, genes: usize) -> Result<Frame> {
    let mut part: Vec<&str> = Vec::new();
    let mut position: Vec<Option<i64>> = Vec::new();
    let mut bases: [Vec<Option<f64>>; 4] = Default::default();
    let mut probability: Vec<Option<f64>> = Vec::new();
    let mut row =
        |name: &'static str, at: Option<i64>, shares: Option<[f64; 4]>, p: Option<f64>| {
            part.push(name);
            position.push(at);
            for (base, column) in bases.iter_mut().enumerate() {
                column.push(shares.map(|s| s[base]));
            }
            probability.push(p);
        };
    let signals: [(&'static str, Vec<[f64; 4]>); 3] = [
        (FLANK_COLUMNS[0], model.pre_nonamer.probabilities()),
        (FLANK_COLUMNS[1], model.pre_spacer.probabilities()),
        (FLANK_COLUMNS[2], model.pre_heptamer.probabilities()),
    ];
    for (name, positions) in signals {
        for (at, shares) in positions.into_iter().enumerate() {
            row(name, Some(at as i64 + 1), Some(shares), None);
        }
    }
    row("gene", None, Some(model.gene.log_p.map(f64::exp)), None);
    for length in model.duration.min_len()..=model.duration.max_len() {
        let p = model.duration.log_pmf(length).exp();
        row("gene_length", Some(length as i64), None, Some(p));
    }
    let signals: [(&'static str, Vec<[f64; 4]>); 3] = [
        (FLANK_COLUMNS[3], model.post_heptamer.probabilities()),
        (FLANK_COLUMNS[4], model.post_spacer.probabilities()),
        (FLANK_COLUMNS[5], model.post_nonamer.probabilities()),
    ];
    for (name, positions) in signals {
        for (at, shares) in positions.into_iter().enumerate() {
            row(name, Some(at as i64 + 1), Some(shares), None);
        }
    }
    let rows = part.len();
    let [a, c, g, t] = bases;
    Frame::from_columns([
        ("part", Column::from_strings(part)),
        ("position", Column::Int(position)),
        ("A", Column::Float(a)),
        ("C", Column::Float(c)),
        ("G", Column::Float(g)),
        ("T", Column::Float(t)),
        ("probability", Column::Float(probability)),
        (
            "examples",
            Column::from_ints(std::iter::repeat_n(genes as i64, rows)),
        ),
    ])
}

/// The D gene of a read where the model places it. What decides which
/// sequence it is, and whether that sequence is known, is the gene alone:
/// the bases between the two heptamers.
fn detected_in(
    read: usize,
    sequence: &str,
    detection: &Detection,
    model: &DGeneRssHsmm,
    signals: Signals,
) -> Detected {
    // The parts of either signal follow one another without a gap.
    let mut first = detection.prefix_start;
    let lengths = signals.part_lengths();
    let flanks: [String; 6] = std::array::from_fn(|part| {
        if part == lengths.len() / 2 {
            first = detection.suffix_start;
        }
        let last = first + lengths[part] - 1;
        let bases = range(sequence, first as i64, last as i64).to_string();
        first = last + 1;
        bases
    });
    let gene = range(
        sequence,
        detection.gene_start as i64,
        detection.gene_end as i64,
    )
    .to_string();
    Detected {
        read,
        sequence: gene,
        around: Around {
            heptamer_logp_pre: model.pre_heptamer.log_prob(&flanks[2]),
            heptamer_logp_post: model.post_heptamer.log_prob(&flanks[3]),
            flanks: flanks.join("\t").into(),
            log_path_prob: detection.log_path_prob,
            log_total_prob: detection.log_total_prob,
            placement_doubt: detection.placement_doubt,
            signal_log_odds: detection.signal_log_odds,
        },
    }
}

/// What is said of the reads that hold a letter other than a base and in
/// which no gene was found. The model takes such a letter for no base: a
/// gene or a signal that holds one is not found, so no sequence with such
/// a letter is reported.
fn other_letters_message(reads: usize) -> String {
    format!(
        "In {} reads that hold a letter other than A, C, G and T no D gene was found: a gene or \
         a recombination signal with such a letter is not taken for one",
        with_thousands(reads)
    )
}

/// The lengths of the D genes that are looked for: as they are set, or
/// the usual ones, with room for every known allele. Known alleles that
/// have no room in lengths that were set cannot be found, which is said.
fn gene_lengths(params: &HsmmParams, db: &[Allele]) -> Result<(usize, usize)> {
    let of_alleles = || db.iter().map(|allele| allele.sequence.len());
    let shortest = match params.min_gene_len {
        0 => of_alleles().fold(usual::MIN_GENE_LENGTH, usize::min).max(1),
        set => set,
    };
    let longest = match params.max_gene_len {
        0 => of_alleles().fold(usual::MAX_GENE_LENGTH, usize::max),
        set => set,
    };
    if shortest > longest {
        return Err(Error::settings(format!(
            "--min-gene-length ({shortest}) is larger than --max-gene-length ({longest})"
        )));
    }
    let outside = of_alleles()
        .filter(|length| !(shortest..=longest).contains(length))
        .count();
    if outside > 0 {
        warn!(
            "{} not found: D genes of {shortest} to {longest} bases are looked for (--min-gene-length, --max-gene-length)",
            numbered(
                outside,
                "known D allele is shorter or longer than the genes that are looked for and is",
                "known D alleles are shorter or longer than the genes that are looked for and are"
            )
        );
    }
    Ok((shortest, longest))
}

/// Run the command: the table that was written. A run that cannot learn
/// the model from the known alleles ends with an error and writes
/// nothing; a run that learned it and found no D gene in the reads
/// writes the table with its header and no rows, and says so.
pub fn run(params: &HsmmParams) -> Result<Frame> {
    inputs::check(&[
        reads_input(&params.tsv),
        Input::fasta(&params.fasta, "known D alleles"),
    ])?;
    inputs::check_output_gz(&params.output, &[&params.tsv, &params.fasta])?;
    let model_output = model_path(&params.output);
    inputs::check_output(&model_output, &[&params.tsv, &params.fasta])?;
    let db = load_database(&params.fasta)?;
    let (min_len, max_len) = gene_lengths(params, &db)?;
    info!(
        "Finding the D genes of the reads of {} with a model learned from the known D alleles of {}",
        params.tsv.display(),
        params.fasta.display()
    );
    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;
    info!(
        "Read {} from {}",
        numbered(table.len(), "read", "reads"),
        params.tsv.display()
    );

    info!(
        "Searching the known D alleles, to learn from those with at least --train-min-count ({}) reads",
        params.train_min_count
    );
    let settings = ExactSearchSettings {
        gene: GeneType::D,
        thresholds: CountThresholds::same(params.train_min_count, 0.0),
        options: ThresholdOptions {
            min_count: "--train-min-count",
            min_ratio: None,
            min_full_count: None,
            min_full_ratio: None,
            own_thresholds: None,
        },
        far_side_bases: 13,
        rss_side: FlankMode::all_rss(),
        spacer_bases: SpacerRule::FromReads,
        flank_variants: 1000,
        allele_thresholds: Thresholds::new(),
        compared_fasta: None,
        read_border: 0,
        adjust_rss_side: None,
        write_unfiltered: None,
    };
    let found = exact_search(&table, &db, &settings)?;
    // The search says why it reports nothing; what follows from it is
    // said here, in the terms of this command.
    if let Some(nothing) = found.nothing() {
        return Err(cannot_learn(
            CannotLearn::NothingFound(nothing),
            &found,
            &settings,
            params,
        ));
    }
    let shown = found.spacers.clone().unwrap_or_default();
    let signals = Signals::of_most(&shown);
    let unlike = signals.unlike(&shown);
    signals.report(&shown, &unlike, &params.fasta);
    let shown_by_all =
        (found.spacers.as_ref()).is_some_and(|shown| signals.are_shown_by_all(shown));
    let known = if shown_by_all {
        found.table()?
    } else {
        // The signals of the genes whose reads do not show the length are
        // cut as those of the others.
        let settings = ExactSearchSettings {
            spacer_bases: SpacerRule::Given(signals.spacers()),
            ..settings.clone()
        };
        exact_search(&table, &db, &settings)?.table()?
    };

    let training = Training::of(&known, signals, &unlike, params.train_min_ratio)?;
    if training.genes == 0 {
        return Err(cannot_learn(
            CannotLearn::NoWholeSignals,
            &found,
            &settings,
            params,
        ));
    }
    info!(
        "Learning the model from {} (of {}: genes with nearly the same signals count once together, and a gene counts the same however many donors carry it), for D genes of {min_len} to {max_len} bases",
        numbered(
            training.genes,
            "known D gene with its signals",
            "known D genes with their signals"
        ),
        numbered(training.origins, "origin", "origins")
    );
    let model = DGeneRssHsmm::fit(&training.examples, signals, min_len, max_len)?;
    write_tsv(&model_output, &model_frame(&model, training.genes)?)?;
    info!(
        "The model that was learned is in {}",
        model_output.display()
    );

    info!("Looking for a D gene between recombination signals in every read");
    let progress = Progress::new("Scanning", "Scanned", "reads", table.len());
    // Of a portion of the reads only what was found in it is kept, one
    // entry per donor and sequence.
    // Reads in which the model found a place for a gene at all; of
    // those, the ones that fit the signals of a D gene better than
    // random bases, the ones placed with little doubt, and the ones kept.
    let (mut detected, mut fitting, mut placed, mut kept) = (0usize, 0usize, 0usize, 0usize);
    // Reads with a letter that is no base in which no gene was found:
    // none was placed, or the one placed was left out by a threshold.
    let mut other_letters = 0usize;
    let mut gathered = Collapsed::default();
    table.for_each_portion(|first, sequences| {
        let scanned: Vec<(Option<(Detected, bool)>, bool)> = sequences
            .par_iter()
            .enumerate()
            .map(|(at, sequence)| {
                let found = model.scan(sequence).map(|detection| {
                    (
                        detected_in(first + at, sequence, &detection, &model, signals),
                        detection.shows_both_signals(params.min_signal_log_odds),
                    )
                });
                progress.add(1);
                (found, !only_bases(sequence))
            })
            .collect();
        for (found, unread) in scanned {
            let Some((row, shows_both)) = found else {
                other_letters += usize::from(unread);
                continue;
            };
            detected += 1;
            fitting += usize::from(row.around.signal_log_odds > 0.0);
            if row.around.placement_doubt > params.max_placement_doubt {
                other_letters += usize::from(unread);
                continue;
            }
            placed += 1;
            if !shows_both {
                other_letters += usize::from(unread);
                continue;
            }
            kept += 1;
            gathered.add(&table, row);
        }
        Ok(())
    })?;
    progress.finish();
    if other_letters > 0 {
        info!("{}", other_letters_message(other_letters));
    }
    info!(
        "Reads that fit the signals of a D gene better than random bases (signal_log_odds above 0): {} of {}",
        with_thousands(fitting),
        with_thousands(detected)
    );
    info!(
        "Reads in which the place of the D gene is in doubt by at most --max-placement-doubt ({}): {} of {}",
        params.max_placement_doubt,
        with_thousands(placed),
        with_thousands(detected)
    );
    info!(
        "Of them, reads that show both signals (a signal_log_odds of at least --min-signal-log-odds ({}), and neither of the two signals below {} by itself): {} of {}",
        params.min_signal_log_odds,
        params.min_signal_log_odds.min(0.0),
        with_thousands(kept),
        with_thousands(placed)
    );

    let mut collapsed = gathered.into_frame(&db)?;
    let any_gene = annotate(&mut collapsed, &db)?;
    // By donor, and within a donor by gene and name: an order that the
    // order of the reads has no part in.
    let mut collapsed =
        collapsed.sorted_asc(&["case", "well", "gene", "allele_name", "sequence"])?;
    // The plate and evidence columns rest on everything that was found,
    // before the thresholds on what is reported.
    let found = collapsed.clone();
    apply_output_filters(&mut collapsed, params, any_gene)?;
    if any_gene {
        columns::plate::add_plate_context(&mut collapsed, &COLUMNS, None)?;
        let (observations, donors) =
            columns::evidence::observations_of(&found, &BY_NEAREST, Some("nearest_db_dist"))?;
        columns::evidence::add_evidence_columns(
            &mut collapsed,
            observations,
            &donors,
            COLUMNS.sequence,
            &columns::evidence::COLUMNS,
        )?;
    }
    let collapsed = written(&collapsed, &db)?;

    if collapsed.nrows() == 0 {
        info!(
            "No D gene was found in the reads that passes the thresholds: the table has its header and no rows"
        );
    }
    let output = always_gz(&params.output);
    write_tsv_gz(&output, &collapsed)?;
    info!(
        "The D genes that were found are written to {} ({})",
        output.display(),
        numbered(collapsed.nrows(), "row", "rows")
    );
    Ok(collapsed)
}

/// A number, with thousands marked, and what it counts.
fn numbered(number: usize, one: &str, many: &str) -> String {
    format!(
        "{} {}",
        with_thousands(number),
        if number == 1 { one } else { many }
    )
}

/// The most reads of a known allele with one version of its signals
/// in a well (`count` and `full_count` of the search, before its
/// thresholds): the largest `--train-min-count` that one of them meets.
fn most_reads(found: &[CountRow]) -> i64 {
    found
        .iter()
        .map(|row| row.count.min(row.full_count))
        .max()
        .unwrap_or(0)
}

/// Why the model cannot be learned from the known D alleles.
enum CannotLearn {
    /// The search of the known alleles leaves none to learn from.
    NothingFound(Nothing),
    /// The alleles that were found have no whole recombination signals
    /// in their reads.
    NoWholeSignals,
}

/// The error that ends a run that cannot learn the model: the one way
/// the command ends when it learns nothing. For a search that leaves no
/// allele, what the search found, in its words, and what follows from it
/// for this command.
fn cannot_learn(
    why: CannotLearn,
    found: &ExactSearch,
    settings: &ExactSearchSettings,
    params: &HsmmParams,
) -> Error {
    let nothing = match why {
        CannotLearn::NothingFound(nothing) => nothing,
        CannotLearn::NoWholeSignals => {
            return Error::invalid(format!(
                "The known D alleles of {} that have at least --train-min-count ({}) reads have no whole recombination signals in them: in every such read the end of the read cuts a signal short. The model learns the signals of D genes from them, so it cannot be learned. Give reads that hold the 28 bases of a signal (39 where its spacer has 23 bases) on either side of the D gene",
                params.fasta.display(),
                params.train_min_count
            ))
        }
    };
    let remedy = match nothing {
        Nothing::BelowTheThresholds { .. } => {
            let most = most_reads(&found.found);
            format!(
                "The model learns the signals of D genes from the known D alleles of {} that lie in a well in at least --train-min-count ({}) reads with the same signals, and the most is {most}: lower --train-min-count to {} or less, or give more reads",
                params.fasta.display(),
                params.train_min_count,
                most.max(1)
            )
        }
        Nothing::InNoRead | Nothing::BehindTheBorder { .. } => "The signals of D genes are learned from the known D alleles that lie unchanged in reads: check that the reads and the database belong together (gene type, species, and the direction the reads are written in)".to_string(),
    };
    Error::invalid(format!("{}. {remedy}", nothing.said(settings)))
}

#[cfg(test)]
mod tests {
    use super::scan::TrainingExample;
    use super::*;
    use crate::commands::search::exact::SpacerEvidence;

    fn example(gene: &str, pre_heptamer: &str) -> TrainingExample {
        TrainingExample {
            pre_nonamer: "GGTTTTTGT".into(),
            pre_spacer: "ACTGATCGATCA".into(),
            pre_heptamer: pre_heptamer.into(),
            gene: gene.into(),
            post_heptamer: "CACAGTG".into(),
            post_spacer: "TTGACCGATGAC".into(),
            post_nonamer: "ACAAAAACC".into(),
            weight: 1.0,
        }
    }

    #[test]
    fn the_reads_with_other_letters_are_counted_in_one_line() {
        assert_eq!(
            other_letters_message(1234),
            "In 1,234 reads that hold a letter other than A, C, G and T no D gene was found: a \
             gene or a recombination signal with such a letter is not taken for one"
        );
    }

    #[test]
    fn the_model_is_written_beside_the_result() {
        assert_eq!(
            model_path(Path::new("out/d.tsv")),
            PathBuf::from("out/d.tsv.model.tsv")
        );
        assert_eq!(
            model_path(Path::new("d.tsv.gz")),
            PathBuf::from("d.tsv.model.tsv")
        );
    }

    #[test]
    fn the_model_table_holds_what_was_learned() {
        // Three of four examples have CACTGTG before the gene, one CATTGTG;
        // two genes are 12 bases long, two 14.
        let examples = [
            example("GGTACAACTGGA", "CACTGTG"),
            example("GGTACAACTGGA", "CACTGTG"),
            example("AGGATATTGTAGTG", "CACTGTG"),
            example("AGGATATTGTAGTG", "CATTGTG"),
        ];
        let heavy = Signals::of_most(&SpacerEvidence::default());
        let model = DGeneRssHsmm::fit(&examples, heavy, 10, 16).unwrap();
        let frame = model_frame(&model, examples.len()).unwrap();
        assert_eq!(
            frame.names(),
            [
                "part",
                "position",
                "A",
                "C",
                "G",
                "T",
                "probability",
                "examples"
            ]
        );
        // 28 positions of signal on each side, the gene, and lengths 10 to 16.
        assert_eq!(frame.nrows(), 28 + 1 + 7 + 28);
        let part = frame.strs("part").unwrap();
        let position = frame.ints("position").unwrap();
        let row = |name: &str, at: Option<i64>| {
            (0..frame.nrows())
                .find(|&r| part[r].as_deref() == Some(name) && position[r] == at)
                .unwrap()
        };
        let column = |name: &str| frame.floats(name).unwrap();
        // The third base of the heptamer before the gene: C in three of
        // four and in the usual heptamer, which counts as one more, with
        // what is added to the count of every base.
        let third = row("pre_heptamer", Some(3));
        let share = |seen: f64| {
            (seen + scan::PSEUDOCOUNT) / (4.0 + scan::USUAL_COUNTS + 4.0 * scan::PSEUDOCOUNT)
        };
        assert!((column("C")[third].unwrap() - share(3.0 + scan::USUAL_COUNTS)).abs() < 1e-9);
        assert!((column("T")[third].unwrap() - share(1.0)).abs() < 1e-9);
        assert!((column("A")[third].unwrap() - share(0.0)).abs() < 1e-9);
        assert_eq!(column("probability")[third], None);
        // A base of a spacer, which no known gene has, is not that rare.
        let spacer = row("pre_spacer", Some(1));
        let least = (["A", "C", "G", "T"].iter())
            .filter_map(|base| column(base)[spacer])
            .fold(1.0, f64::min);
        let unseen = scan::SPACER_PSEUDOCOUNT / (4.0 + 4.0 * scan::SPACER_PSEUDOCOUNT);
        assert!((least - unseen).abs() < 1e-9, "{least}");
        // Every position and the gene: shares that add up to one.
        for r in (0..frame.nrows()).filter(|&r| part[r].as_deref() != Some("gene_length")) {
            let sum: f64 = ["A", "C", "G", "T"]
                .iter()
                .map(|b| column(b)[r].unwrap())
                .sum();
            assert!((sum - 1.0).abs() < 1e-12, "row {r}: {sum}");
        }
        assert_eq!(position[row("gene", None)], None);
        // Half of the genes are 12 long, half 14, of seven lengths there
        // can be; the lengths add up to one.
        let half = (2.0 + scan::PSEUDOCOUNT) / (4.0 + 7.0 * scan::PSEUDOCOUNT);
        for length in [12, 14] {
            let shown = column("probability")[row("gene_length", Some(length))].unwrap();
            assert!((shown - half).abs() < 1e-9, "{length}: {shown}");
        }
        let lengths: f64 = (10..=16)
            .map(|l| column("probability")[row("gene_length", Some(l))].unwrap())
            .sum();
        assert!((lengths - 1.0).abs() < 1e-12);
        assert_eq!(column("A")[row("gene_length", Some(12))], None);
        assert_eq!(frame.ints("examples").unwrap()[0], Some(4));
    }
}
