//! `discover dgenes`: detect D genes with a hidden semi-Markov model of the
//! gene and its recombination signals.
//!
//! The model is trained on the donor-supported known D alleles found by
//! exact search, then every read is scanned for the most probable
//! signal-gene-signal placement. Detected genes are collapsed per well and
//! donor and named after the nearest database allele.

pub mod model;
pub mod scan;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;

use self::model::DurationModel;
use self::scan::{DGeneRssHsmm, TrainingExample};
use crate::columns;
use crate::columns::counts::{ratio_to_gene_max, CountThresholds, VariantColumns};
use crate::columns::read_quality::ReadErrors;
use crate::commands::search::exact::{exact_search, ExactSearchSettings};
use crate::distance::levenshtein;
use crate::error::{Error, Result};
use crate::filters::{GermlineFilter, MinThreshold};
use crate::frame::{Column, Frame, SortKey};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::logging::with_thousands;
use crate::logging::Progress;
use crate::seq::reads_input;
use crate::seq::slice::range;
use crate::seq::{gene_of, load_database, unique_name, Allele, GeneType, Reads};
use crate::{info, warn};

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
    /// Minimum count relative to the donor's best allele of the gene for a
    /// known allele to be used in training.
    pub ratio: f64,
    /// Minimum read count of a known allele to be used in training.
    pub mincount: i64,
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
    pub out_mincount: i64,
    pub out_minratio: f64,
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
            ratio: usual::TRAIN_MIN_RATIO,
            mincount: usual::TRAIN_MIN_COUNT,
            max_placement_doubt: usual::MAX_PLACEMENT_DOUBT,
            min_signal_log_odds: usual::MIN_SIGNAL_LOG_ODDS,
            min_gene_len: usual::MIN_GENE_LENGTH,
            max_gene_len: usual::MAX_GENE_LENGTH,
            limit: 0,
            out_mincount: usual::MIN_COUNT,
            out_minratio: usual::MIN_RATIO,
            min_heptamer_prob_pre: usual::MIN_HEPTAMER,
            min_heptamer_prob_post: usual::MIN_HEPTAMER,
        }
    }
}

fn text(frame: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(frame
        .column(column)?
        .iter()
        .map(|v| v.julia_string())
        .collect())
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
        info!("Skipped {skipped} training examples with flanks cut short by a read end");
    }
    Ok(examples)
}

/// What stands around a D sequence in a read, and what the model says
/// about the read.
#[derive(Clone)]
struct Around {
    /// The six signal parts, in `FLANK_COLUMNS` order, separated by tabs.
    flanks: Box<str>,
    heptamer_logp_pre: f64,
    heptamer_logp_post: f64,
    log_path_prob: f64,
    log_total_prob: f64,
    placement_doubt: f64,
    signal_log_odds: f64,
}

impl Around {
    fn flank(&self, part: usize) -> &str {
        self.flanks.split('\t').nth(part).unwrap_or("")
    }
}

/// One detected D segment. What decides which sequence it is, and
/// whether that sequence is known, is the gene alone: the bases between
/// the two heptamers.
struct ScanRow {
    read: usize,
    sequence: String,
    around: Around,
    isin_db: bool,
    db_name: String,
    nearest_db: String,
    nearest_db_dist: i64,
}

fn scan_read(
    read: usize,
    sequence: &str,
    model: &DGeneRssHsmm,
    db: &[Allele],
    by_sequence: &HashMap<&str, &str>,
) -> Option<ScanRow> {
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

    let known_name = by_sequence.get(gene.as_str());
    let mut nearest = "";
    let mut nearest_dist = i64::MAX;
    for allele in db {
        let distance = levenshtein(gene.as_bytes(), allele.sequence.as_bytes()) as i64;
        if distance < nearest_dist {
            nearest_dist = distance;
            nearest = &allele.name;
            if distance == 0 {
                break;
            }
        }
    }
    Some(ScanRow {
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
        isin_db: known_name.is_some(),
        db_name: known_name.map_or("Novel", |n| n).to_string(),
        nearest_db: nearest.to_string(),
        nearest_db_dist: nearest_dist,
    })
}

fn detections_to_frame(table: &Reads, rows: &[ScanRow]) -> Result<Frame> {
    let mut frame = Frame::from_columns([
        (
            "well",
            Column::from_strings(rows.iter().map(|r| &*table.well[r.read])),
        ),
        (
            "case",
            Column::from_strings(rows.iter().map(|r| &*table.case[r.read])),
        ),
        (
            "sequence",
            Column::from_strings(rows.iter().map(|r| r.sequence.as_str())),
        ),
    ])?;
    for (i, name) in FLANK_COLUMNS.iter().enumerate() {
        frame.push_column(
            *name,
            Column::from_strings(rows.iter().map(|r| r.around.flank(i))),
        )?;
    }
    frame.push_column(
        "heptamer_logp_pre",
        Column::from_floats(rows.iter().map(|r| r.around.heptamer_logp_pre)),
    )?;
    frame.push_column(
        "heptamer_logp_post",
        Column::from_floats(rows.iter().map(|r| r.around.heptamer_logp_post)),
    )?;
    frame.push_column(
        "log_path_prob",
        Column::from_floats(rows.iter().map(|r| r.around.log_path_prob)),
    )?;
    frame.push_column(
        "log_total_prob",
        Column::from_floats(rows.iter().map(|r| r.around.log_total_prob)),
    )?;
    frame.push_column(
        "placement_doubt",
        Column::from_floats(rows.iter().map(|r| r.around.placement_doubt)),
    )?;
    frame.push_column(
        "signal_log_odds",
        Column::from_floats(rows.iter().map(|r| r.around.signal_log_odds)),
    )?;
    frame.push_column(
        "isin_db",
        Column::from_bools(rows.iter().map(|r| r.isin_db)),
    )?;
    frame.push_column(
        "db_name",
        Column::from_strings(rows.iter().map(|r| r.db_name.as_str())),
    )?;
    frame.push_column(
        "nearest_db",
        Column::from_strings(rows.iter().map(|r| r.nearest_db.as_str())),
    )?;
    frame.push_column(
        "nearest_db_dist",
        Column::from_ints(rows.iter().map(|r| r.nearest_db_dist)),
    )?;
    Ok(frame)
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
        &["isin_db", "db_name"],
    )
}

/// One version of the signals around a sequence in a donor: the first
/// read that showed it, and how many reads did.
struct Version {
    around: Around,
    reads: u32,
}

/// The detections of a plate, gathered while the reads are scanned: one
/// entry per well, donor and sequence. The signals around the sequence
/// do not make an entry: reads that show the same gene between other
/// signals, or with a misread base in a signal, are reads of the same
/// sequence. The entry is reported with the signals most of its reads
/// show.
#[derive(Default)]
struct Collapsed {
    number_of: HashMap<(Arc<str>, Arc<str>, String), usize>,
    /// The first detection of every entry.
    first: Vec<ScanRow>,
    /// The versions of the signals of every entry, in the order seen.
    versions: Vec<Vec<Version>>,
    count: Vec<i64>,
    /// Whether any of the reads of the entry gave a database sequence.
    isin: Vec<bool>,
    /// The least distance to the database among the reads of the entry.
    distance: Vec<i64>,
    read_errors: ReadErrors,
}

impl Collapsed {
    fn add(&mut self, table: &Reads, row: ScanRow) {
        let key = (
            table.well[row.read].clone(),
            table.case[row.read].clone(),
            row.sequence.clone(),
        );
        let expected_errors = table.expected_errors.as_ref().and_then(|e| e[row.read]);
        let entry = match self.number_of.get(&key) {
            Some(&entry) => {
                self.count[entry] += 1;
                self.isin[entry] |= row.isin_db;
                self.distance[entry] = self.distance[entry].min(row.nearest_db_dist);
                let versions = &mut self.versions[entry];
                match versions
                    .iter_mut()
                    .find(|version| version.around.flanks == row.around.flanks)
                {
                    Some(version) => version.reads += 1,
                    None => versions.push(Version {
                        around: row.around,
                        reads: 1,
                    }),
                }
                entry
            }
            None => {
                let entry = self.first.len();
                self.number_of.insert(key, entry);
                self.count.push(1);
                self.isin.push(row.isin_db);
                self.distance.push(row.nearest_db_dist);
                self.versions.push(vec![Version {
                    around: row.around.clone(),
                    reads: 1,
                }]);
                self.first.push(row);
                entry
            }
        };
        self.read_errors.add(entry, expected_errors);
    }

    /// One row per well, donor and sequence, in the order they were
    /// first found.
    fn into_frame(mut self, table: &Reads) -> Result<Frame> {
        // The signals most reads of an entry show; of versions with as
        // many reads, the one seen first.
        for (row, versions) in self.first.iter_mut().zip(&self.versions) {
            let mut most = &versions[0];
            for version in versions {
                if version.reads > most.reads {
                    most = version;
                }
            }
            row.around = most.around.clone();
        }
        let first = detections_to_frame(table, &self.first)?;
        let mut out = first.select(&["well", "case", "sequence"])?;
        out.push_column("count", Column::from_ints(self.count))?;
        self.read_errors.push_columns(&mut out)?;
        for name in FLANK_COLUMNS.iter().chain(&[
            "heptamer_logp_pre",
            "heptamer_logp_post",
            "log_path_prob",
            "log_total_prob",
            "placement_doubt",
            "signal_log_odds",
        ]) {
            out.push_column(*name, first.column(name)?.clone())?;
        }
        out.push_column("isin_db", Column::from_bools(self.isin))?;
        out.push_column("db_name", first.column("db_name")?.clone())?;
        out.push_column("nearest_db", first.column("nearest_db")?.clone())?;
        out.push_column("nearest_db_dist", Column::from_ints(self.distance))?;
        Ok(out)
    }
}

/// Add names, heptamer probabilities, gene and, where the genes are
/// known, `ratio`. Returns whether they are.
fn annotate(collapsed: &mut Frame) -> Result<bool> {
    let nearest = text(collapsed, "nearest_db")?;
    let db_name = text(collapsed, "db_name")?;
    let sequence = text(collapsed, "sequence")?;
    let distance = collapsed.ints("nearest_db_dist")?.to_vec();
    let isin: Vec<bool> = match collapsed.column("isin_db")? {
        Column::Bool(values) => values.iter().map(|v| v.unwrap_or(false)).collect(),
        _ => return Err(Error::invalid("isin_db must be boolean")),
    };
    let names: Vec<String> = (0..collapsed.nrows())
        .map(|row| {
            let base = if nearest[row].is_empty() {
                &db_name[row]
            } else {
                &nearest[row]
            };
            if distance[row] == Some(0) || isin[row] {
                base.clone()
            } else {
                unique_name(base, &sequence[row])
            }
        })
        .collect();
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
    let any_gene = genes.iter().any(|g| !g.is_empty());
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
                params.out_mincount as f64,
                "--min-count",
            ))
            .with(MinThreshold::new(
                "ratio",
                params.out_minratio,
                "--min-ratio",
            ))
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

/// Run the command. Returns the output table, or `None` when no D segment
/// could be detected (nothing is written in that case).
pub fn run(params: &HsmmParams) -> Result<Option<Frame>> {
    inputs::check(&[
        reads_input(&params.tsv),
        Input::fasta(&params.fasta, "known D alleles"),
    ])?;
    inputs::check_output(&params.output, &[&params.tsv, &params.fasta])?;
    let model_output = model_path(&params.output);
    inputs::check_output(&model_output, &[&params.tsv, &params.fasta])?;
    if params.min_gene_len > 0
        && params.max_gene_len > 0
        && params.min_gene_len > params.max_gene_len
    {
        return Err(Error::invalid(format!(
            "--min-gene-length ({}) is larger than --max-gene-length ({})",
            params.min_gene_len, params.max_gene_len
        )));
    }
    info!("HSMM D detection");
    info!("Loading demultiplex: {}", params.tsv.display());
    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;
    info!("Loaded {} rows", table.len());
    info!("Loading D allele FASTA: {}", params.fasta.display());
    let db = load_database(&params.fasta)?;
    // For identical sequences the last database name wins.
    let by_sequence: HashMap<&str, &str> = db
        .iter()
        .map(|a| (a.sequence.as_str(), a.name.as_str()))
        .collect();

    info!("Searching known D alleles");
    let mut settings = ExactSearchSettings::new(GeneType::D);
    settings.thresholds = CountThresholds::same(params.mincount, 0.0);
    settings.top = 1000;
    let known = exact_search(&table, &db, &settings)?.counts;
    if known.nrows() == 0 {
        warn!("No exact D matches");
        return Ok(None);
    }

    let examples = training_examples(&known, params.ratio)?;
    if examples.is_empty() {
        return Err(Error::invalid(
            "No known D allele qualifies as a training example",
        ));
    }
    let lengths: HashSet<usize> = examples.iter().map(|e| e.gene.len()).collect();
    let min_len = if params.min_gene_len > 0 {
        params.min_gene_len
    } else {
        *lengths.iter().min().expect("examples are non-empty")
    };
    let max_len = if params.max_gene_len > 0 {
        params.max_gene_len
    } else {
        *lengths.iter().max().expect("examples are non-empty")
    };
    info!(
        "Training HSMM [{min_len}, {max_len}] from {} examples",
        examples.len()
    );
    let model = DGeneRssHsmm::fit(&examples, min_len, max_len)?;
    write_tsv(&model_output, &model_frame(&model, examples.len())?)?;
    info!(
        "The model that was learned is in {}",
        model_output.display()
    );

    info!("Scanning reads with HSMM");
    let progress = Progress::new("Scanning", "Scanned", "reads", table.len());
    // Of a portion of the reads only what was found in it is kept, one
    // entry per donor and sequence.
    // Reads in which the model found a place for a gene at all; of
    // those, the ones that fit the signals of a D gene better than
    // random bases, the ones placed with little doubt, and the ones kept.
    let (mut detected, mut fitting, mut placed, mut kept) = (0usize, 0usize, 0usize, 0usize);
    let mut gathered = Collapsed::default();
    table.for_each_portion(|first, sequences| {
        let found: Vec<ScanRow> = sequences
            .par_iter()
            .enumerate()
            .filter_map(|(at, sequence)| {
                let found = scan_read(first + at, sequence, &model, &db, &by_sequence);
                progress.add(1);
                found
            })
            .collect();
        detected += found.len();
        for row in found {
            fitting += usize::from(row.around.signal_log_odds > 0.0);
            if row.around.placement_doubt > params.max_placement_doubt {
                continue;
            }
            placed += 1;
            if row.around.signal_log_odds < params.min_signal_log_odds {
                continue;
            }
            kept += 1;
            gathered.add(&table, row);
        }
        Ok(())
    })?;
    progress.finish();
    if detected == 0 {
        warn!("No D segments detected");
        return Ok(None);
    }
    info!(
        "Reads that fit the signals of a D gene better than random bases (signal_log_odds above 0): {} of {}",
        with_thousands(fitting),
        with_thousands(detected)
    );
    info!(
        "--max-placement-doubt: {} of {} reads kept",
        with_thousands(placed),
        with_thousands(detected)
    );
    info!(
        "--min-signal-log-odds: {} of {} reads kept",
        with_thousands(kept),
        with_thousands(placed)
    );

    let mut collapsed = gathered.into_frame(&table)?;
    let any_gene = annotate(&mut collapsed)?;
    // The plate and evidence columns rest on everything that was found,
    // before the thresholds on what is reported.
    let found = collapsed.clone();
    apply_output_filters(&mut collapsed, params, any_gene)?;
    if any_gene && collapsed.nrows() > 0 {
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

    let output = always_gz(&params.output);
    write_tsv_gz(&output, &collapsed)?;
    info!("Saved to {} ({} rows)", output.display(), collapsed.nrows());
    Ok(Some(collapsed))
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

    fn detection(read: usize, sequence: &str, isin_db: bool, distance: i64) -> ScanRow {
        detection_between(read, sequence, isin_db, distance, &format!("of-read{read}"))
    }

    /// A detection with the signals named: `signals` stands in every part.
    fn detection_between(
        read: usize,
        sequence: &str,
        isin_db: bool,
        distance: i64,
        signals: &str,
    ) -> ScanRow {
        let flanks: [String; 6] = std::array::from_fn(|part| format!("flank{part}-{signals}"));
        ScanRow {
            read,
            sequence: sequence.into(),
            around: Around {
                flanks: flanks.join("\t").into(),
                heptamer_logp_pre: -1.0,
                heptamer_logp_post: -2.0,
                log_path_prob: -3.0,
                log_total_prob: -2.5,
                placement_doubt: 0.1,
                signal_log_odds: read as f64,
            },
            isin_db,
            db_name: String::new(),
            nearest_db: "IGHD1-1*01".into(),
            nearest_db_dist: distance,
        }
    }

    #[test]
    fn detections_are_gathered_per_donor_and_sequence() {
        use std::io::Write;
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tcase\tname\tgenomic_sequence\texpected_errors").unwrap();
        for (read, donor) in ["D1", "D1", "D2", "D1"].iter().enumerate() {
            writeln!(file, "1\t{donor}\tr{read}\tACGTACGT\t{read}.5").unwrap();
        }
        let table = Reads::open(file.path(), None).unwrap();
        let mut gathered = Collapsed::default();
        gathered.add(&table, detection(0, "GGTACAACTGGA", false, 2));
        gathered.add(&table, detection(1, "AGGATATTG", false, 0));
        gathered.add(&table, detection(2, "GGTACAACTGGA", false, 1));
        gathered.add(&table, detection(3, "GGTACAACTGGA", true, 1));
        let frame = gathered.into_frame(&table).unwrap();
        // One row per donor and sequence, in the order they were found.
        let text = |column: &str| -> Vec<String> {
            frame
                .strs(column)
                .unwrap()
                .iter()
                .map(|cell| cell.clone().unwrap_or_default())
                .collect()
        };
        assert_eq!(text("case"), ["D1", "D1", "D2"]);
        assert_eq!(
            text("sequence"),
            ["GGTACAACTGGA", "AGGATATTG", "GGTACAACTGGA"]
        );
        assert_eq!(frame.ints("count").unwrap(), [Some(2), Some(1), Some(1)]);
        assert_eq!(
            frame.ints("nearest_db_dist").unwrap(),
            [Some(1), Some(0), Some(1)]
        );
        assert_eq!(
            frame.column("isin_db").unwrap(),
            &Column::from_bools([true, false, false])
        );
        // Every read of a row shows other signals here: those of the
        // first are reported.
        assert_eq!(
            text(FLANK_COLUMNS[0]),
            ["flank0-of-read0", "flank0-of-read1", "flank0-of-read2"]
        );
    }

    #[test]
    fn the_signals_do_not_make_a_sequence_and_the_usual_ones_are_reported() {
        use std::io::Write;
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tcase\tname\tgenomic_sequence").unwrap();
        for read in 0..5 {
            writeln!(file, "1\tD1\tr{read}\tACGTACGT").unwrap();
        }
        let table = Reads::open(file.path(), None).unwrap();
        let mut gathered = Collapsed::default();
        // The first read has a misread base in a signal; two other
        // versions of the signals follow, one of them in two reads.
        for (read, signals) in ["misread", "usual", "other", "usual", "other"]
            .iter()
            .enumerate()
        {
            gathered.add(
                &table,
                detection_between(read, "GGTACAACTGGA", true, 0, signals),
            );
        }
        let frame = gathered.into_frame(&table).unwrap();
        // One sequence, whatever stands around it.
        assert_eq!(frame.nrows(), 1);
        assert_eq!(frame.ints("count").unwrap(), [Some(5)]);
        // With the signals most reads show; of two versions with as many
        // reads the one seen first, and what the model said of its read.
        assert_eq!(
            frame.strs(FLANK_COLUMNS[2]).unwrap()[0].as_deref(),
            Some("flank2-usual")
        );
        assert_eq!(frame.floats("signal_log_odds").unwrap(), [Some(1.0)]);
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
