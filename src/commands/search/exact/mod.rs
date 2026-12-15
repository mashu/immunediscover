//! `search exact`: count exact occurrences of database alleles in reads.

pub mod border;
pub mod flanks;
pub mod frequencies;
pub mod refgene;
pub mod scan;
pub mod signal;
pub mod summarize;
pub mod thresholds;

use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};

pub use flanks::{FlankMode, RssElement, Side, Spacer, Spacers};
pub use frequencies::Thresholds;
pub use scan::BorderRow;
pub use signal::{SpacerEvidence, SpacerRule};
pub use summarize::ThresholdOptions;
pub use thresholds::ShareRule;

use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::commands::search::{ints, some_of, text};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame, SortKey};
use crate::io::fasta::read_fasta;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::logging::chart::{natural_order, Bar, Bars};
use crate::logging::with_thousands;
use crate::seq::reads_input;
use crate::seq::{load_database, Allele, GeneType, Reads};
use crate::{info, warn};

/// Settings of the search itself, which `discover dgenes` uses as well.
/// There are no defaults: every command states what it asks for, in its
/// own terms, and names the options its user sets the thresholds with.
#[derive(Debug, Clone)]
pub struct ExactSearchSettings {
    pub gene: GeneType,
    /// Minimum reads and ratios, for an allele and for its flank variants.
    pub thresholds: CountThresholds,
    /// The options that set these thresholds in the command that runs
    /// the search, for what is said about them.
    pub options: ThresholdOptions,
    /// Bases reported on the side without a recombination signal.
    pub far_side_bases: usize,
    /// What is reported on the side of the signal.
    pub mode: FlankMode,
    /// How the spacers of the signals are known.
    pub spacer: SpacerRule,
    /// Maximum number of flank variants reported per allele.
    pub top: usize,
    /// Alleles/genes exempt from ratio thresholds.
    pub expected: Thresholds,
    /// Sequences of a reference set, to label unknown ones as `Novel`.
    pub known_sequences: Option<HashSet<String>>,
    /// Bases at each end of a read that what is reported on the side of
    /// the signal stays clear of; 0 for none.
    pub border: usize,
    /// Shorten a number of bases on the side of the signal gene by gene,
    /// so that this share of the reads of a gene stays clear of the
    /// border.
    pub adjust: Option<f64>,
    /// Write every match before the thresholds to this path (gzip).
    pub raw: Option<PathBuf>,
}

/// Result of the core search.
pub struct ExactSearch {
    /// One row per allele (and flank variant) passing the thresholds.
    pub counts: Frame,
    /// The same before the thresholds: every allele found in any donor.
    pub found: Frame,
    /// Border-filter statistics per donor and gene (with a read border).
    pub border: Vec<BorderRow>,
    /// What the reads show of the spacers of the genes, where they were
    /// asked.
    pub spacers: Option<SpacerEvidence>,
}

/// Why a search reports no allele. A search that finds nothing has not
/// failed: what follows from it is for the command to say, in its own
/// words and with its own remedies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Nothing {
    /// No sequence of the database lies unchanged in any read.
    InNoRead,
    /// They lie in reads, at this many places, and the read border left
    /// none of the places to count: another fault with another remedy.
    BehindTheBorder { places: usize },
    /// Alleles were found and counted, this many, but none in reads
    /// enough for the thresholds; the most reads of one in a donor.
    BelowTheThresholds { alleles: usize, most_reads: i64 },
}

impl ExactSearch {
    /// Why no allele is reported; `None` when one is.
    pub fn nothing(&self) -> Result<Option<Nothing>> {
        if self.counts.nrows() > 0 {
            return Ok(None);
        }
        if self.found.nrows() > 0 {
            let alleles: HashSet<String> = text(&self.found, "db_name")?.into_iter().collect();
            let most_reads = ints(&self.found, "count")?.into_iter().max().unwrap_or(0);
            return Ok(Some(Nothing::BelowTheThresholds {
                alleles: alleles.len(),
                most_reads,
            }));
        }
        let places: usize = self.border.iter().map(|row| row.matched_total).sum();
        Ok(Some(if places == 0 {
            Nothing::InNoRead
        } else {
            Nothing::BehindTheBorder { places }
        }))
    }
}

impl Nothing {
    /// What was found, in words that hold in every command; the command
    /// adds what its user can do about it.
    pub fn said(&self, settings: &ExactSearchSettings) -> String {
        match *self {
            Nothing::InNoRead => {
                "none of the database sequences occurs unchanged in any read".to_string()
            }
            Nothing::BehindTheBorder { places } => format!(
                "the database sequences occur unchanged at {} in the reads, but none of them is counted: at every one the bases reported beside the allele, on the side of the recombination signal, reach into the {} {} at the end of the read that are kept clear, or the read ends before them",
                if places == 1 {
                    "1 place".to_string()
                } else {
                    format!("{} places", with_thousands(places))
                },
                settings.border,
                if settings.border == 1 { "base" } else { "bases" },
            ),
            Nothing::BelowTheThresholds {
                alleles,
                most_reads,
            } => format!(
                "{} of the database {} unchanged in reads, but none in reads enough for the thresholds ({}): the most reads of an allele in a donor are {}",
                if alleles == 1 {
                    "1 allele".to_string()
                } else {
                    format!("{} alleles", with_thousands(alleles))
                },
                if alleles == 1 { "occurs" } else { "occur" },
                settings.options.in_force(&settings.thresholds),
                most_reads
            ),
        }
    }
}

fn log_border_statistics(border: &[BorderRow]) {
    if border.is_empty() {
        return;
    }
    let matched: usize = border.iter().map(|r| r.matched_total).sum();
    let rejected: usize = border.iter().map(BorderRow::rejected).sum();
    let percent = if matched > 0 {
        round_digits(100.0 * rejected as f64 / matched as f64, 2)
    } else {
        0.0
    };
    info!(
        "Border filter rejected {rejected} of {matched} potential matches ({}%)",
        crate::frame::format_float(percent)
    );
}

/// Border-filter statistics per donor and gene as a table.
pub fn border_table(border: &[BorderRow]) -> Result<Frame> {
    let ratio = |row: &BorderRow| match row.matched_total {
        0 => 0.0,
        matched => row.rejected() as f64 / matched as f64,
    };
    Frame::from_columns([
        (
            "case",
            Column::from_strings(border.iter().map(|r| r.case.as_str())),
        ),
        (
            "gene",
            Column::from_strings(border.iter().map(|r| r.gene.as_str())),
        ),
        (
            "matched_total",
            Column::from_ints(border.iter().map(|r| r.matched_total as i64)),
        ),
        (
            "accepted_total",
            Column::from_ints(border.iter().map(|r| r.accepted_total as i64)),
        ),
        (
            "rejected_border",
            Column::from_ints(border.iter().map(|r| r.rejected() as i64)),
        ),
        (
            "rejected_ratio",
            Column::from_floats(border.iter().map(ratio)),
        ),
    ])
}

/// A table that is written beside the result table: `<output>.<what>.tsv`.
fn beside(output: &Path, what: &str) -> PathBuf {
    let text = output.to_string_lossy();
    let base = text.strip_suffix(".gz").unwrap_or(&text);
    PathBuf::from(format!("{base}.{what}.tsv"))
}

/// `<output>.border.tsv`: what `--read-border` did, per donor and gene.
fn border_path(output: &Path) -> PathBuf {
    beside(output, "border")
}

/// `<output>.spacer.tsv`: what the reads show of the spacers.
fn spacer_path(output: &Path) -> PathBuf {
    beside(output, "spacer")
}

/// The alleles of a database that are looked for, with what is said of
/// those that are not.
fn searched_in(db: &[Allele]) -> Result<scan::Searched> {
    let searched = scan::Searched::of(db)?;
    for message in searched.messages(db) {
        info!("{message}");
    }
    Ok(searched)
}

/// Search every read for every allele and summarise per donor.
pub fn exact_search(
    table: &Reads,
    db: &[Allele],
    settings: &ExactSearchSettings,
) -> Result<ExactSearch> {
    search(table, db, &searched_in(db)?, settings)
}

/// [`exact_search`] with the alleles that are looked for already worked
/// out.
fn search(
    table: &Reads,
    db: &[Allele],
    searched: &scan::Searched,
    settings: &ExactSearchSettings,
) -> Result<ExactSearch> {
    info!(
        "Thresholds for {} genes: {}",
        settings.gene,
        settings.options.in_force(&settings.thresholds)
    );
    let scanned = scan::scan(
        table,
        db,
        searched,
        &scan::ScanSettings {
            gene: settings.gene,
            far_side_bases: settings.far_side_bases,
            mode: &settings.mode,
            spacer: settings.spacer,
            border: settings.border,
            adjust: settings.adjust,
            keep_raw: settings.raw.is_some(),
        },
    )?;
    log_border_statistics(&scanned.border);
    if let (Some(path), Some(raw)) = (&settings.raw, &scanned.raw) {
        if raw.nrows() > 0 {
            let raw = columns::published(raw, &[("db_name", columns::ALLELE_NAME)], &[])?;
            write_tsv_gz(path, &raw)?;
            info!(
                "Matches before the thresholds written to {}",
                path.display()
            );
        }
    }

    let with_ratios =
        summarize::add_counts_and_ratios(&scanned.collapsed, settings.known_sequences.as_ref())?;
    let counts = summarize::filter_and_rank(
        &with_ratios,
        &summarize::CountFilters {
            thresholds: settings.thresholds,
            options: settings.options,
            expected: &settings.expected,
            top: settings.top,
        },
    )?;
    Ok(ExactSearch {
        counts,
        found: with_ratios,
        border: scanned.border,
        spacers: scanned.spacers,
    })
}

/// What `search exact` says when nothing is reported: an error where no
/// place was counted at all, with what its user can check or change,
/// and a warning where alleles were counted and the thresholds left
/// none, which is a result.
fn say_nothing(nothing: Nothing, settings: &ExactSearchSettings) -> Result<()> {
    let said = nothing.said(settings);
    match nothing {
        Nothing::InNoRead => Err(Error::invalid(format!(
            "{said}. Check that the reads and the database belong together (gene type, species), and that the reads are written in the direction of the database: an allele is looked for as it stands there, not as its reverse complement. `discover alleles` also finds alleles that differ from the database"
        ))),
        Nothing::BehindTheBorder { .. } => Err(Error::invalid(format!(
            "{said}. Give a smaller --read-border, report fewer bases beside the allele (--rss, --rss-side-bases), or have them shortened per gene (--rss-side-bases with --adjust-rss-side)"
        ))),
        Nothing::BelowTheThresholds { .. } => {
            warn!("No allele is reported, and the table has no rows: {said}");
            Ok(())
        }
    }
}

/// What is said of the spacers the reads show ([`signal`]): how many
/// genes have which, and, as a warning, the genes whose spacer is not
/// known, with what follows for them.
fn spacer_messages(evidence: &SpacerEvidence, table: &Path) -> (String, Option<String>) {
    let of_side = |side: Side| -> Option<String> {
        let genes = |length: Option<Spacer>| {
            evidence
                .with(length)
                .iter()
                .filter(|(_, on)| *on == side)
                .count()
        };
        let (twelve, twenty_three, unknown) = (
            genes(Some(Spacer::Twelve)),
            genes(Some(Spacer::TwentyThree)),
            genes(None),
        );
        (twelve + twenty_three + unknown > 0).then(|| {
            format!(
                "{} the gene 12 bases for {twelve} genes, 23 bases for {twenty_three}, not known for {unknown}",
                side.as_str()
            )
        })
    };
    let sides: Vec<String> = Side::BOTH.into_iter().filter_map(of_side).collect();
    let shown = format!(
        "The spacer of the recombination signal, as the reads show it (behind which of 12 and 23 bases a nonamer lies): {}. The evidence for every gene is in {}",
        sides.join("; "),
        table.display()
    );
    let unknown = evidence.with(None);
    let not_known = (!unknown.is_empty()).then(|| {
        let named = unknown
            .iter()
            .map(|(gene, side)| format!("{gene} ({} the gene)", side.as_str()));
        format!(
            "The length of the spacer is not known for {} of {} signals: {}. Their reads show a nonamer behind neither 12 nor 23 bases, or behind both, or end before it. The spacer and the nonamer of these signals are left empty, and --read-border keeps clear what is reported of them. --spacer-bases gives the length for every gene",
            unknown.len(),
            evidence.iter().count(),
            some_of(named)
        )
    });
    (shown, not_known)
}

/// Say which donors may hold reads of another well, if any.
fn say_possible_spill(donors: &BTreeMap<String, columns::spill::Donor>) {
    let told: Vec<String> = donors
        .iter()
        .filter(|(_, donor)| donor.possible_spill())
        .map(|(case, donor)| {
            let from: Vec<String> = donor
                .from
                .iter()
                .map(|(from, alleles)| format!("{} of them are alleles of {from}", alleles.len()))
                .collect();
            format!(
                "{case} ({} alleles with few reads, {})",
                donor.few.len(),
                from.join(", ")
            )
        })
        .collect();
    if told.is_empty() {
        return;
    }
    warn!(
        "Donors that may hold reads of another well: {}. Each has far more alleles with few reads than the other donors, and most of them are alleles that one other donor carries: {}",
        told.len(),
        told.join("; ")
    );
}

/// The table as it is written: the allele under the name every table of
/// sequences uses, and whether it is in the file of `--compare-fasta` as
/// yes or no.
fn written(counts: &Frame) -> Result<Frame> {
    let mut table = columns::published(
        counts,
        &[
            ("db_name", columns::ALLELE_NAME),
            ("isin_db", IN_COMPARED_FASTA),
        ],
        &[],
    )?;
    if table.has_column(IN_COMPARED_FASTA) {
        let known = table
            .strs(IN_COMPARED_FASTA)?
            .iter()
            .map(|label| Some(label.as_deref().unwrap_or_default().is_empty()))
            .collect();
        table.set_column(IN_COMPARED_FASTA, Column::Bool(known))?;
    }
    Ok(table)
}

/// Column of `--compare-fasta`.
const IN_COMPARED_FASTA: &str = "in_compared_fasta";

/// Parameters of the `search exact` command.
#[derive(Debug, Clone)]
pub struct ExactParams {
    pub tsv: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    pub search: ExactSearchSettings,
    pub min_allele_median_ratio: f64,
    pub min_gene_median_ratio: f64,
    pub refgenes: Vec<String>,
    /// Use only the first `limit` reads (0 = all).
    pub limit: usize,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `allele_share_of_gene`.
    pub expect: Option<PathBuf>,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `gene_share_of_case`.
    pub deletion: Option<PathBuf>,
    /// The rule of the command line for a share that is typed as an
    /// option: the shares of the two tables above are held to it.
    pub share_rule: ShareRule,
    /// `--gene-prefix`: with it, only alleles whose name starts with
    /// this text are counted among the reads of a donor; the others are
    /// control genes. Without it every allele of the database counts.
    pub locus: Option<String>,
    pub ref_fasta: Option<PathBuf>,
    /// Where to write what the marks of possible spill-over rest on.
    pub spill: Option<PathBuf>,
}

/// Sequences of the FASTA file of `--compare-fasta`, for the column
/// `in_compared_fasta`.
pub fn load_known_sequences(path: &Path) -> Result<HashSet<String>> {
    info!(
        "Reading the sequences to compare with (--compare-fasta): {}",
        path.display()
    );
    let sequences: HashSet<String> = read_fasta(path)?.into_iter().map(|r| r.sequence).collect();
    info!("{} sequences to compare with", sequences.len());
    Ok(sequences)
}

/// A gene with less than this share of the median number of reads is
/// marked as low.
const LOW_SHARE: f64 = 0.1;

/// Reads per gene, summed over the donors, as a chart in the order of
/// the gene names. All genes should amplify about alike; a gene far
/// below the others points to its primers, or to a deletion when few
/// donors have it.
fn reads_per_gene(counts: &Frame) -> Result<Bars> {
    let genes = counts.strs("gene")?;
    let cases = counts.strs("case")?;
    let gene_counts = counts.ints("gene_count")?;
    let donors: HashSet<&str> = cases.iter().flatten().map(String::as_str).collect();
    // `gene_count` is repeated on every row of a donor and gene.
    let mut seen: HashSet<(&str, &str)> = HashSet::new();
    let mut per_gene: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for row in 0..counts.nrows() {
        let (Some(gene), Some(case)) = (genes[row].as_deref(), cases[row].as_deref()) else {
            continue;
        };
        if seen.insert((case, gene)) {
            let entry = per_gene.entry(gene).or_default();
            entry.0 += gene_counts[row].unwrap_or(0).max(0) as usize;
            entry.1 += 1;
        }
    }
    let reads: usize = per_gene.values().map(|(reads, _)| reads).sum();
    let mut per_gene: Vec<(&str, (usize, usize))> = per_gene.into_iter().collect();
    per_gene.sort_by(|(a, _), (b, _)| natural_order(a, b));
    let bars = per_gene
        .iter()
        .map(|(gene, (reads, with_gene))| {
            Bar::new(*gene, *reads).note(format!("in {with_gene} of {} donors", donors.len()))
        })
        .collect();
    Ok(Bars::new(
        format!(
            "Reads per gene, all donors together ({} genes, {} reads)",
            per_gene.len(),
            with_thousands(reads)
        ),
        bars,
    )
    .mark_low(LOW_SHARE))
}

/// Run the command.
impl ExactParams {
    /// Check the files of the command line before any work starts.
    fn check_inputs(&self) -> Result<()> {
        let mut inputs = vec![
            reads_input(&self.tsv),
            Input::fasta(&self.fasta, "known alleles"),
        ];
        let thresholds = [
            (&self.expect, "allele thresholds of --allele-thresholds"),
            (&self.deletion, "gene thresholds of --gene-thresholds"),
        ];
        for (path, role) in thresholds {
            if let Some(path) = path {
                inputs.push(
                    Input::table(path, role)
                        .columns(&["name", "ratio"])
                        .may_be_empty(),
                );
            }
        }
        if let Some(path) = &self.ref_fasta {
            inputs.push(Input::fasta(path, "second database of --compare-fasta"));
        }
        inputs::check(&inputs)?;
        inputs::check_output_gz(&self.output, &[&self.tsv, &self.fasta])?;
        inputs::check_written(&border_path(&self.output))?;
        if let Some(raw) = &self.search.raw {
            inputs::check_output(raw, &[&self.tsv, &self.fasta, &self.output])?;
        }
        if let Some(spill) = &self.spill {
            // None of the other results, the raw table among them.
            let mut others: Vec<&Path> = vec![&self.tsv, &self.fasta, &self.output];
            others.extend(self.search.raw.as_deref());
            inputs::check_output_gz(spill, &others)?;
        }
        if self.asks_the_reads_for_spacers() {
            inputs::check_output(
                &spacer_path(&self.output),
                &[&self.tsv, &self.fasta, &self.output],
            )?;
        }
        Ok(())
    }

    /// Whether the reads are asked for the spacers of the genes: a part
    /// of the signal that lies behind the spacer is reported, and the
    /// length of the spacer was not given. The evidence is then written
    /// beside the result.
    fn asks_the_reads_for_spacers(&self) -> bool {
        let search = &self.search;
        search.spacer == SpacerRule::FromReads
            && !flanks::Layout::of(search.gene, &search.mode, search.far_side_bases)
                .sides_by_spacer()
                .is_empty()
    }
}

/// What `--gene-prefix` means for a database: an error when no allele
/// name starts with it (every row would be a control gene, and no donor
/// would have reads to take shares of), and otherwise what is said of the
/// alleles outside it, if there are any.
fn gene_prefix_message(prefix: &str, db: &[Allele], fasta: &Path) -> Result<Option<String>> {
    let outside: Vec<&str> = db
        .iter()
        .map(|allele| allele.name.as_str())
        .filter(|name| !name.starts_with(prefix))
        .collect();
    if outside.len() == db.len() {
        return Err(Error::invalid(format!(
            "--gene-prefix {prefix}: none of the {} allele names in {} starts with '{prefix}' (the first is '{}'). The option names the genes whose reads are a donor's reads, as opposed to control genes. Give the text their names start with, or leave the option out to count every gene",
            db.len(),
            fasta.display(),
            outside.first().copied().unwrap_or_default()
        )));
    }
    if outside.is_empty() {
        return Ok(None);
    }
    Ok(Some(format!(
        "--gene-prefix {prefix}: {} of {} alleles have names that start otherwise and are taken for control genes ({}). They are reported like the others, but their reads are not counted among the reads of a donor (case_count), and --min-allele-median-ratio and --min-gene-median-ratio are not applied to them",
        outside.len(),
        db.len(),
        some_of(outside.iter().copied())
    )))
}

pub fn run(params: &ExactParams) -> Result<()> {
    params.check_inputs()?;
    refgene::named_once(&params.refgenes)?;
    info!("Exact search");
    // The database first, and what the options say of it: what is wrong
    // there is said before the reads are gone through.
    let db = load_database(&params.fasta)?;
    let searched = searched_in(&db)?;
    refgene::check(&params.refgenes, &db, &searched, &params.fasta)?;
    if !params.refgenes.is_empty() {
        info!("Reference genes: {}", params.refgenes.join(", "));
    }
    let locus = params.locus.as_deref();
    if let Some(prefix) = locus {
        if let Some(message) = gene_prefix_message(prefix, &db, &params.fasta)? {
            info!("{message}");
        }
    }
    let mut settings = params.search.clone();
    if let Some(path) = &params.expect {
        settings.expected = thresholds::load(path, "--allele-thresholds", &db, params.share_rule)?;
    }
    let deletion = match &params.deletion {
        Some(path) => Some(thresholds::load(
            path,
            "--gene-thresholds",
            &db,
            params.share_rule,
        )?),
        None => None,
    };
    if let Some(path) = &params.ref_fasta {
        settings.known_sequences = Some(load_known_sequences(path)?);
    }

    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;
    if params.limit > 0 {
        info!("Limiting reads to {}", params.limit);
    }
    if settings.thresholds.min_count < 5 {
        warn!("--min-count below 5 may let sequencing errors through as alleles");
    }
    match &settings.mode {
        FlankMode::Extension(length) => info!("Using extension mode with length {length}"),
        FlankMode::Rss(elements) => {
            let names: Vec<&str> = elements.iter().map(|e| e.column()).collect();
            info!("Extract RSS: {}", names.join(","));
        }
    }
    if settings.top != 1 {
        info!(
            "Uncollapsed mode; at most {} full records returned.",
            settings.top
        );
    }

    let found = search(&table, &db, &searched, &settings)?;
    if let Some(nothing) = found.nothing()? {
        say_nothing(nothing, &settings)?;
    }
    let counts = found.counts.sorted(&[
        SortKey::asc("case"),
        SortKey::asc("db_name"),
        SortKey::asc("well"),
    ])?;

    // What was found, before the filters on the plate columns: how well
    // each gene amplified.
    if counts.nrows() > 0 {
        let mut all = counts.clone();
        columns::plate::add_plate_context(&mut all, &summarize::COLUMNS, locus)?;
        reads_per_gene(&all)?.show();
    }
    // The plate columns of the rows that are reported, and the filters on
    // them.
    let filters = frequencies::FrequencyFilters {
        locus,
        expected: params.expect.is_some().then_some(&settings.expected),
        deletion: deletion.as_ref(),
        min_allele_median_ratio: params.min_allele_median_ratio,
        min_gene_median_ratio: params.min_gene_median_ratio,
    };
    let (mut counts, filtered) = frequencies::apply_frequency_filters(&counts, &filters)?;
    filtered.say(&filters);

    // Columns beside the rows as they stand: a reference changes neither
    // the rows nor their order.
    for reference in &params.refgenes {
        refgene::add_reference_ratios(&mut counts, reference)?;
    }

    // Only database sequences are counted here, so the plate shows no
    // artifacts to learn from: the evidence columns that rest on them are
    // left to `discover alleles`.
    let (observations, donors) =
        columns::evidence::observations_of(&found.found, &summarize::COLUMNS, None)?;
    columns::evidence::add_evidence_columns(
        &mut counts,
        observations,
        &donors,
        summarize::COLUMNS.sequence,
        &columns::evidence::WITHOUT_ARTIFACTS,
    )?;
    // Donors with far more alleles with few reads than the others, most
    // of them alleles of one other donor: reads may have changed wells.
    // Counted over all alleles found, before the thresholds.
    let all = columns::spill::seen_in(&found.found, &summarize::COLUMNS, "count")?;
    let told = columns::spill::add_spill_columns(&mut counts, &all, &summarize::COLUMNS)?;
    say_possible_spill(&told);
    if let Some(path) = &params.spill {
        let reported = columns::spill::seen_in(&counts, &summarize::COLUMNS, "count")?
            .into_iter()
            .map(|row| (row.case, row.allele))
            .collect();
        let path = always_gz(path);
        write_tsv_gz(&path, &columns::spill::evidence(&all, &told, &reported)?)?;
        info!(
            "What the marks of possible spill-over rest on saved in compressed {} file",
            path.display()
        );
    }
    let counts = written(&counts)?;
    let output = always_gz(&params.output);
    if !found.border.is_empty() {
        let path = border_path(&params.output);
        write_tsv(&path, &border_table(&found.border)?)?;
        info!("Border filter statistics saved in {}", path.display());
    }
    if let Some(evidence) = &found.spacers {
        let path = spacer_path(&params.output);
        write_tsv(&path, &evidence.table()?)?;
        let (shown, not_known) = spacer_messages(evidence, &path);
        info!("{shown}");
        if let Some(not_known) = not_known {
            warn!("{not_known}");
        }
    }
    write_tsv_gz(&output, &counts)?;
    info!(
        "Exact search data saved in compressed {} file",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use signal::Evidence;

    fn settings(border: usize) -> ExactSearchSettings {
        ExactSearchSettings {
            gene: GeneType::D,
            thresholds: CountThresholds::same(50, 0.0),
            options: ThresholdOptions {
                min_count: "--train-min-count",
                min_ratio: None,
                min_full_count: None,
                min_full_ratio: None,
                own_thresholds: None,
            },
            far_side_bases: 13,
            mode: FlankMode::all_rss(),
            spacer: SpacerRule::FromReads,
            top: 1,
            expected: Thresholds::new(),
            known_sequences: None,
            border,
            adjust: None,
            raw: None,
        }
    }

    fn found(rows: &[(&str, i64)], passing: usize, places: usize) -> ExactSearch {
        let table = |rows: &[(&str, i64)]| {
            Frame::from_columns([
                (
                    "db_name",
                    Column::from_strings(rows.iter().map(|row| row.0)),
                ),
                ("count", Column::from_ints(rows.iter().map(|row| row.1))),
            ])
            .unwrap()
        };
        ExactSearch {
            counts: table(&rows[..passing]),
            found: table(rows),
            border: vec![BorderRow {
                case: "D1".to_string(),
                gene: "G".to_string(),
                matched_total: places,
                accepted_total: 0,
            }],
            spacers: None,
        }
    }

    /// A search that reports nothing says why as a value, and in words
    /// that name the options of the command that ran it.
    #[test]
    fn why_nothing_is_reported_is_told_apart() {
        let reported = found(&[("G*01", 60)], 1, 0);
        assert_eq!(reported.nothing().unwrap(), None);
        assert_eq!(found(&[], 0, 0).nothing().unwrap(), Some(Nothing::InNoRead));
        assert_eq!(
            found(&[], 0, 12).nothing().unwrap(),
            Some(Nothing::BehindTheBorder { places: 12 })
        );
        // Two alleles in three rows, the most reads 12.
        let few = found(&[("G*01", 12), ("G*01", 12), ("G*02", 3)], 0, 0);
        let nothing = few.nothing().unwrap().unwrap();
        assert_eq!(
            nothing,
            Nothing::BelowTheThresholds {
                alleles: 2,
                most_reads: 12
            }
        );
        assert_eq!(
            nothing.said(&settings(0)),
            "2 alleles of the database occur unchanged in reads, but none in reads enough for the thresholds (--train-min-count 50; the same for flank versions): the most reads of an allele in a donor are 12"
        );
        assert_eq!(
            Nothing::InNoRead.said(&settings(0)),
            "none of the database sequences occurs unchanged in any read"
        );
        let said = Nothing::BehindTheBorder { places: 1 }.said(&settings(1));
        assert!(
            said.starts_with("the database sequences occur unchanged at 1 place in the reads, but none of them is counted"),
            "{said}"
        );
        assert!(said.contains("the 1 base at the end of the read"), "{said}");
        // No word of another command's options.
        for nothing in [
            Nothing::InNoRead,
            Nothing::BehindTheBorder { places: 3 },
            nothing,
        ] {
            let said = nothing.said(&settings(5));
            assert!(!said.contains("--min-") && !said.contains("--r"), "{said}");
        }
    }

    #[test]
    fn the_tables_beside_the_result_are_named_after_it() {
        assert_eq!(
            border_path(Path::new("out/exact.tsv.gz")),
            PathBuf::from("out/exact.tsv.border.tsv")
        );
        assert_eq!(
            spacer_path(Path::new("out/exact.tsv")),
            PathBuf::from("out/exact.tsv.spacer.tsv")
        );
    }

    #[test]
    fn the_spacers_the_reads_show_are_said_and_those_they_do_not_show_are_named() {
        // A read that shows a nonamer behind 23 bases after the gene.
        let with_23 = format!("GGCCGGCCGGCCCACAGTG{}ACAAAAACC", "G".repeat(23));
        let shows = Evidence::of(&with_23, 0, 12, Side::After);
        let nothing = Evidence::of("GGCCGGCCGGCCCACAGTG", 0, 12, Side::After);
        let mut evidence = SpacerEvidence::default();
        evidence.add("IGHV1-2", Side::After, &shows);
        evidence.add("IGHV3-9", Side::After, &shows);
        let (shown, not_known) = spacer_messages(&evidence, Path::new("exact.tsv.spacer.tsv"));
        assert_eq!(
            shown,
            "The spacer of the recombination signal, as the reads show it (behind which of 12 and 23 bases a nonamer lies): after the gene 12 bases for 0 genes, 23 bases for 2, not known for 0. The evidence for every gene is in exact.tsv.spacer.tsv"
        );
        assert_eq!(not_known, None);
        evidence.add("IGHV7-81", Side::After, &nothing);
        let (shown, not_known) = spacer_messages(&evidence, Path::new("exact.tsv.spacer.tsv"));
        assert!(shown.contains("23 bases for 2, not known for 1"), "{shown}");
        let not_known = not_known.unwrap();
        assert!(
            not_known.starts_with("The length of the spacer is not known for 1 of 3 signals: IGHV7-81 (after the gene)."),
            "{not_known}"
        );
        assert!(
            not_known.ends_with("--spacer-bases gives the length for every gene"),
            "{not_known}"
        );
    }
}
