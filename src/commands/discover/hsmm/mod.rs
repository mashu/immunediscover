//! `discover dgenes`: detect D genes with a hidden semi-Markov model of the
//! gene and its recombination signals.
//!
//! The model is trained on the donor-supported known D alleles found by
//! exact search, then every read is scanned for the most probable
//! signal-gene-signal placement. Detected genes are collapsed per well and
//! donor and named after the nearest database allele.

mod gather;
pub mod model;
pub mod scan;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use self::gather::{Around, Collapsed, Detected};
use self::scan::{DGeneRssHsmm, TrainingExample};
use crate::columns;
use crate::columns::counts::{ratio_to_gene_max, CountThresholds, VariantColumns};
use crate::commands::search::exact::rows::CountRow;
use crate::commands::search::exact::{
    exact_search, ExactSearch, ExactSearchSettings, FlankMode, Nothing, Spacer, SpacerRule,
    Spacers, ThresholdOptions, Thresholds,
};
use crate::error::{Error, Result};
use crate::filters::{GermlineFilter, MinThreshold};
use crate::frame::{Column, Frame, SortKey};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::logging::with_thousands;
use crate::logging::Progress;
use crate::seq::dna::only_bases;
use crate::seq::reads_input;
use crate::seq::slice::range;
use crate::seq::{gene_of, load_database, Allele, GeneType, Names, Reads};

const FLANK_COLUMNS: [&str; 6] = [
    "pre_nonamer",
    "pre_spacer",
    "pre_heptamer",
    "post_heptamer",
    "post_spacer",
    "post_nonamer",
];

/// Lengths of the signal elements, in `FLANK_COLUMNS` order.
const FLANK_LENGTHS: [usize; 6] = [9, 12, 7, 7, 12, 9];

/// What `discover dgenes` works with unless told otherwise.
pub mod usual {
    pub const TRAIN_MIN_COUNT: i64 = 10;
    pub const TRAIN_MIN_RATIO: f64 = 0.2;
    pub const MAX_PLACEMENT_DOUBT: f64 = 0.3;
    pub const MIN_GENE_LENGTH: usize = 10;
    pub const MAX_GENE_LENGTH: usize = 70;
    /// A read must fit the signals of a D gene better than random bases.
    pub const MIN_SIGNAL_LOG_ODDS: f64 = 0.0;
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
    /// Shortest gene considered (0 = shortest training gene).
    pub min_gene_len: usize,
    /// Longest gene considered (0 = longest training gene).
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
            min_gene_len: usual::MIN_GENE_LENGTH,
            max_gene_len: usual::MAX_GENE_LENGTH,
            limit: 0,
            min_count: usual::MIN_COUNT,
            min_ratio: usual::MIN_RATIO,
            min_heptamer_prob_pre: usual::MIN_HEPTAMER,
            min_heptamer_prob_post: usual::MIN_HEPTAMER,
        }
    }
}

fn text(frame: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(frame.column(column)?.iter().map(|v| v.text()).collect())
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
/// `gene_length` per length considered, with its probability. `examples`
/// is the number of training examples behind all of it.
pub fn model_frame(model: &DGeneRssHsmm, examples: usize) -> Result<Frame> {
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
            Column::from_ints(std::iter::repeat_n(examples as i64, rows)),
        ),
    ])
}

/// Select training examples from the exact matches of known D alleles.
///
/// Per donor and gene, alleles reaching `ratio` of the best one are
/// candidates; rows of the two best-supported sequences are kept and paired
/// with every distinct flank combination observed for that allele.
///
/// An allele's support in a donor is its read count (`count` is the allele
/// total and repeats on each flank-variant row, so it is taken once per
/// well). Flank combinations cut short by a read end cannot train the
/// fixed-length signal models and are skipped.
fn training_examples(known: &Frame, ratio: f64) -> Result<Vec<TrainingExample>> {
    let by = ["case", "gene", "sequence", "db_name"];
    let groups = known.group_by(&by)?;
    let count: Vec<i64> = known
        .ints("count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let wells = text(known, "well")?;
    let case_count: Vec<i64> = groups
        .iter()
        .map(|rows| {
            let mut seen = HashSet::new();
            rows.iter()
                .filter(|&&r| seen.insert(wells[r].as_str()))
                .map(|&r| count[r])
                .sum()
        })
        .collect();
    let mut aggregated = known.take(&groups.first_rows()).select(&by)?;
    aggregated.push_column("case_count", Column::from_ints(case_count.iter().copied()))?;

    let case_ratio: Vec<f64> = aggregated.group_by(&["case", "gene"])?.map_rows(|rows| {
        let max = rows.iter().map(|&r| case_count[r]).max().unwrap_or(1) as f64;
        rows.iter().map(|&r| case_count[r] as f64 / max).collect()
    });
    let supported: Vec<bool> = case_ratio.iter().map(|r| *r >= ratio).collect();
    let aggregated = aggregated.filter(&supported);

    // Keep rows of the two best-supported sequences per donor and gene.
    let sequences = text(&aggregated, "sequence")?;
    let names = text(&aggregated, "db_name")?;
    let mut selected: Vec<(String, String)> = Vec::new();
    for rows in aggregated.group_by(&["case", "gene"])?.iter() {
        let sorted = aggregated
            .take(rows)
            .sort_permutation(&[SortKey::desc("case_count")])?;
        let ordered: Vec<usize> = sorted.into_iter().map(|i| rows[i]).collect();
        let mut top: Vec<&str> = Vec::new();
        for &row in &ordered {
            if top.len() < 2 && !top.contains(&sequences[row].as_str()) {
                top.push(&sequences[row]);
            }
        }
        for &row in &ordered {
            if top.contains(&sequences[row].as_str()) {
                selected.push((names[row].clone(), sequences[row].clone()));
            }
        }
    }

    // Distinct flank combinations per (allele name, sequence).
    let mut flank_columns: Vec<&str> = vec!["db_name", "sequence"];
    flank_columns.extend(FLANK_COLUMNS);
    let flanks = known.select(&flank_columns)?.unique();
    let column = |name: &str| text(&flanks, name);
    let (names, genes) = (column("db_name")?, column("sequence")?);
    let flank_text: Vec<Vec<String>> = FLANK_COLUMNS
        .iter()
        .map(|c| column(c))
        .collect::<Result<_>>()?;
    let mut by_allele: HashMap<(&str, &str), Vec<usize>> = HashMap::new();
    for (row, key) in names.iter().zip(&genes).enumerate() {
        by_allele
            .entry((key.0.as_str(), key.1.as_str()))
            .or_default()
            .push(row);
    }

    let complete = |row: usize| {
        FLANK_LENGTHS
            .iter()
            .zip(&flank_text)
            .all(|(length, column)| column[row].len() == *length)
    };
    let mut examples = Vec::new();
    let mut skipped = 0usize;
    for (name, sequence) in &selected {
        for &row in by_allele
            .get(&(name.as_str(), sequence.as_str()))
            .into_iter()
            .flatten()
        {
            if !complete(row) {
                skipped += 1;
                continue;
            }
            let flank = |i: usize| flank_text[i][row].clone();
            examples.push(TrainingExample {
                pre_nonamer: flank(0),
                pre_spacer: flank(1),
                pre_heptamer: flank(2),
                gene: sequence.clone(),
                post_heptamer: flank(3),
                post_spacer: flank(4),
                post_nonamer: flank(5),
            });
        }
    }
    if skipped > 0 {
        info!(
            "{} not learned from: the end of a read cuts a signal short",
            numbered(
                skipped,
                "known D allele with a version of its signals is",
                "known D alleles with a version of their signals are"
            )
        );
    }
    Ok(examples)
}

/// The D gene the model finds in a read, if it finds one. What decides
/// which sequence it is, and whether that sequence is known, is the gene
/// alone: the bases between the two heptamers.
fn scan_read(read: usize, sequence: &str, model: &DGeneRssHsmm) -> Option<Detected> {
    let detection = model.scan(sequence)?;
    let part = |first: usize, len: usize| {
        range(sequence, first as i64, (first + len - 1) as i64).to_string()
    };
    let (ps, ss) = (detection.prefix_start, detection.suffix_start);
    let flanks = [
        part(ps, 9),
        part(ps + 9, 12),
        part(ps + 21, 7),
        part(ss, 7),
        part(ss + 7, 12),
        part(ss + 19, 9),
    ];
    let gene = range(
        sequence,
        detection.gene_start as i64,
        detection.gene_end as i64,
    )
    .to_string();
    Some(Detected {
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
    })
}

/// How the collapsed detections name donor, gene, sequence and its name.
const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "allele_name",
    sequence: "sequence",
};

/// The same with the nearest database allele in the place of the name,
/// as the evidence needs it.
const BY_NEAREST: VariantColumns<'static> = VariantColumns {
    name: "nearest_db",
    ..COLUMNS
};

/// The table as it is written ([`crate::columns`]). Whether a sequence is
/// in the database is said by its distance (0) and by its name.
fn written(collapsed: &Frame, db: &[Allele]) -> Result<Frame> {
    let mut collapsed = collapsed.clone();
    let alleles: Vec<(&str, &str)> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    columns::add_differences(
        &mut collapsed,
        &alleles,
        ("nearest_db", "sequence", "nearest_db_dist"),
    )?;
    columns::published(
        &collapsed,
        &[
            ("nearest_db", columns::NEAREST_ALLELE),
            ("nearest_db_dist", columns::DB_DISTANCE),
        ],
        &[],
    )
}

/// Add names, heptamer probabilities, gene and, where the genes are
/// known, `ratio`. Returns whether they are.
///
/// A sequence of the database has its name there (of alleles with one
/// sequence, that of the first); any other is named after its nearest
/// allele. The names are given by [`Names`], so that one name stands for
/// one sequence and the order of the rows decides nothing.
fn annotate(collapsed: &mut Frame, db: &[Allele]) -> Result<bool> {
    let nearest = text(collapsed, "nearest_db")?;
    let sequence = text(collapsed, "sequence")?;
    let names = Names::of_database(db).name_all(
        nearest
            .iter()
            .zip(&sequence)
            .map(|(nearest, sequence)| (nearest.as_str(), sequence.as_str())),
    );
    collapsed.push_column("allele_name", Column::from_strings(names))?;

    for (source, target) in [
        ("heptamer_logp_pre", "heptamer_prob_pre"),
        ("heptamer_logp_post", "heptamer_prob_post"),
    ] {
        let probabilities: Vec<f64> = collapsed
            .floats(source)?
            .into_iter()
            .map(|l| l.filter(|l| l.is_finite()).map_or(0.0, f64::exp))
            .collect();
        collapsed.push_column(target, Column::from_floats(probabilities))?;
    }

    let genes: Vec<String> = nearest
        .iter()
        .map(|n| {
            if n.is_empty() {
                String::new()
            } else {
                gene_of(n).to_string()
            }
        })
        .collect();
    // Of a table without rows, the names of the database tell: so its
    // header is that of a table with rows.
    let any_gene = if genes.is_empty() {
        db.iter().any(|allele| !gene_of(&allele.name).is_empty())
    } else {
        genes.iter().any(|g| !g.is_empty())
    };
    collapsed.push_column("gene", Column::from_strings(genes))?;
    if any_gene {
        let count: Vec<i64> = collapsed
            .ints("count")?
            .iter()
            .map(|c| c.unwrap_or(0))
            .collect();
        let ratio = ratio_to_gene_max(collapsed, &COLUMNS, &count)?;
        collapsed.push_column("ratio", Column::from_floats(ratio))?;
    }
    Ok(any_gene)
}

/// Apply the thresholds on what is reported.
fn apply_output_filters(collapsed: &mut Frame, params: &HsmmParams, any_gene: bool) -> Result<()> {
    if any_gene {
        GermlineFilter::new()
            .with(MinThreshold::new(
                "count",
                params.min_count as f64,
                "--min-count",
            ))
            .with(MinThreshold::new("ratio", params.min_ratio, "--min-ratio"))
            .apply(collapsed)?;
    }

    let mut heptamer_filter = GermlineFilter::new();
    if params.min_heptamer_prob_pre > 0.0 {
        heptamer_filter.push(MinThreshold::new(
            "heptamer_prob_pre",
            params.min_heptamer_prob_pre,
            "--min-heptamer-prob-pre",
        ));
    }
    if params.min_heptamer_prob_post > 0.0 {
        heptamer_filter.push(MinThreshold::new(
            "heptamer_prob_post",
            params.min_heptamer_prob_post,
            "--min-heptamer-prob-post",
        ));
    }
    heptamer_filter.apply(collapsed)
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
    if params.min_gene_len > 0
        && params.max_gene_len > 0
        && params.min_gene_len > params.max_gene_len
    {
        return Err(Error::settings(format!(
            "--min-gene-length ({}) is larger than --max-gene-length ({})",
            params.min_gene_len, params.max_gene_len
        )));
    }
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
    let db = load_database(&params.fasta)?;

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
        spacer_bases: SpacerRule::Given(Spacers {
            before: Some(Spacer::Twelve),
            after: Some(Spacer::Twelve),
        }),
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
    let known = found.table()?;

    let examples = training_examples(&known, params.train_min_ratio)?;
    let lengths: HashSet<usize> = examples.iter().map(|e| e.gene.len()).collect();
    let (Some(&shortest), Some(&longest)) = (lengths.iter().min(), lengths.iter().max()) else {
        return Err(cannot_learn(
            CannotLearn::NoWholeSignals,
            &found,
            &settings,
            params,
        ));
    };
    let min_len = if params.min_gene_len > 0 {
        params.min_gene_len
    } else {
        shortest
    };
    let max_len = if params.max_gene_len > 0 {
        params.max_gene_len
    } else {
        longest
    };
    info!(
        "Learning the model from {} (an allele counts once in every donor for every version of its signals), for D genes of {min_len} to {max_len} bases",
        numbered(
            examples.len(),
            "known D allele with its signals",
            "known D alleles with their signals"
        )
    );
    let model = DGeneRssHsmm::fit(&examples, min_len, max_len)?;
    write_tsv(&model_output, &model_frame(&model, examples.len())?)?;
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
        let scanned: Vec<(Option<Detected>, bool)> = sequences
            .par_iter()
            .enumerate()
            .map(|(at, sequence)| {
                let found = scan_read(first + at, sequence, &model);
                progress.add(1);
                (found, !only_bases(sequence))
            })
            .collect();
        for (found, unread) in scanned {
            let Some(row) = found else {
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
            if row.around.signal_log_odds < params.min_signal_log_odds {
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
        "Of them, reads with a signal_log_odds of at least --min-signal-log-odds ({}): {} of {}",
        params.min_signal_log_odds,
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
                "The known D alleles of {} that have at least --train-min-count ({}) reads have no whole recombination signals in them: in every such read the end of the read cuts a signal short. The model learns the signals of D genes from them, so it cannot be learned. Give reads that hold the 28 bases of a signal on either side of the D gene",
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
    use super::*;

    fn example(gene: &str, pre_heptamer: &str) -> TrainingExample {
        TrainingExample {
            pre_nonamer: "GGTTTTTGT".into(),
            pre_spacer: "ACTGATCGATCA".into(),
            pre_heptamer: pre_heptamer.into(),
            gene: gene.into(),
            post_heptamer: "CACAGTG".into(),
            post_spacer: "TTGACCGATGAC".into(),
            post_nonamer: "ACAAAAACC".into(),
        }
    }

    #[test]
    fn sequences_are_named_by_their_bases() {
        let db = [
            Allele::new("IGHD1-1*01", "GGTACAACTGGA"),
            // The same bases under a second name: the first is used.
            Allele::new("IGHD1-1*02", "GGTACAACTGGA"),
        ];
        let rows = |order: [usize; 3]| {
            let sequences = ["GGTACAACTGGA", "GGTACATCTGGA", "GGTACAACTGGT"];
            let mut frame = Frame::from_columns([
                ("well", Column::from_strings(["1"; 3])),
                ("case", Column::from_strings(["D1"; 3])),
                (
                    "sequence",
                    Column::from_strings(order.map(|row| sequences[row])),
                ),
                (
                    "count",
                    Column::from_ints(order.map(|row| 10 * (row as i64 + 1))),
                ),
                ("nearest_db", Column::from_strings(["IGHD1-1*01"; 3])),
                (
                    "nearest_db_dist",
                    Column::from_ints(order.map(|row| i64::from(row > 0))),
                ),
                ("heptamer_logp_pre", Column::from_floats([-1.0; 3])),
                ("heptamer_logp_post", Column::from_floats([-1.0; 3])),
            ])
            .unwrap();
            assert!(annotate(&mut frame, &db).unwrap());
            let mut named: Vec<(String, String)> = text(&frame, "sequence")
                .unwrap()
                .into_iter()
                .zip(text(&frame, "allele_name").unwrap())
                .collect();
            named.sort();
            named
        };
        let named = rows([0, 1, 2]);
        assert_eq!(named[0].1, "IGHD1-1*01");
        // The two others are named after the nearest allele, each with
        // digits of its own.
        assert!(named[1].1.starts_with("IGHD1-1*01_S"), "{}", named[1].1);
        assert!(named[2].1.starts_with("IGHD1-1*01_S"), "{}", named[2].1);
        assert_ne!(named[1].1, named[2].1);
        // The same rows in another order have the same names.
        assert_eq!(rows([2, 0, 1]), named);
        assert_eq!(rows([1, 2, 0]), named);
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
        let model = DGeneRssHsmm::fit(&examples, 10, 16).unwrap();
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
        // The third base of the heptamer before the gene: C in three of four.
        let third = row("pre_heptamer", Some(3));
        assert!((column("C")[third].unwrap() - 0.75).abs() < 0.01);
        assert!((column("T")[third].unwrap() - 0.25).abs() < 0.01);
        assert_eq!(column("probability")[third], None);
        // Every position and the gene: shares that add up to one.
        for r in (0..frame.nrows()).filter(|&r| part[r].as_deref() != Some("gene_length")) {
            let sum: f64 = ["A", "C", "G", "T"]
                .iter()
                .map(|b| column(b)[r].unwrap())
                .sum();
            assert!((sum - 1.0).abs() < 1e-12, "row {r}: {sum}");
        }
        assert_eq!(position[row("gene", None)], None);
        // Half of the genes are 12 long, half 14; the lengths add up to one.
        assert!((column("probability")[row("gene_length", Some(12))].unwrap() - 0.5).abs() < 0.01);
        assert!((column("probability")[row("gene_length", Some(14))].unwrap() - 0.5).abs() < 0.01);
        let lengths: f64 = (10..=16)
            .map(|l| column("probability")[row("gene_length", Some(l))].unwrap())
            .sum();
        assert!((lengths - 1.0).abs() < 1e-12);
        assert_eq!(column("A")[row("gene_length", Some(12))], None);
        assert_eq!(frame.ints("examples").unwrap()[0], Some(4));
    }
}
