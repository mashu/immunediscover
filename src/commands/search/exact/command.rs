//! The command `search exact`: its parameters and its steps.

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use super::chart::reads_per_gene;
use super::files::{border_path, spacer_path};
use super::frequencies::{self, FrequencyFilters};
use super::messages::{
    flank_variants_message, gene_prefix_message, max_reads_message, reference_genes_message,
    rss_side_message, say_nothing, say_possible_spill, spacer_messages, what_is_counted,
};
use super::plate::Plate;
use super::rows::CountRow;
use super::searched::Searched;
use super::tables::{self, border_table, written, COLUMNS};
use super::{
    other_end, refgene, search, searched_in, thresholds, ExactSearch, ExactSearchSettings,
    ShareRule, Thresholds,
};
use crate::columns;
use crate::error::Result;
use crate::frame::Frame;
use crate::io::fasta::read_fasta;
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::seq::{load_database, Allele, Reads};
use crate::{info, warn};

/// Parameters of the `search exact` command.
#[derive(Debug, Clone)]
pub struct ExactParams {
    /// The reads of the plate (`<READS>`).
    pub reads: PathBuf,
    /// The alleles of the database (`<ALLELES>`).
    pub alleles: PathBuf,
    pub output: PathBuf,
    pub search: ExactSearchSettings,
    pub min_donor_median_ratio: f64,
    pub min_allele_median_ratio: f64,
    pub min_gene_median_ratio: f64,
    pub reference_genes: Vec<String>,
    /// Use only the first this many reads (0 = all; `--max-reads`).
    pub max_reads: usize,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `allele_share_of_gene`.
    pub allele_thresholds: Option<PathBuf>,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `gene_share_of_donor`.
    pub gene_thresholds: Option<PathBuf>,
    /// The rule of the command line for a share that is typed as an
    /// option: the shares of the two tables above are held to it.
    pub share_rule: ShareRule,
    /// `--gene-prefix`: with it, only alleles whose name starts with
    /// this text are counted among the reads of a donor; the others are
    /// control genes. Without it every allele of the database counts.
    pub gene_prefix: Option<String>,
    /// `--compare-fasta`: a FASTA file; the column `in_compared_fasta`
    /// says whether each sequence is in it.
    pub compare_fasta: Option<PathBuf>,
    /// Where to write what the marks of possible spill-over rest on
    /// (`--spill-output`).
    pub spill_output: Option<PathBuf>,
}

/// Sequences of the FASTA file of `--compare-fasta`, for the column
/// `in_compared_fasta`.
pub fn load_compared_fasta(path: &Path) -> Result<HashSet<String>> {
    info!(
        "Reading the sequences to compare with (--compare-fasta): {}",
        path.display()
    );
    let sequences: HashSet<String> = read_fasta(path)?.into_iter().map(|r| r.sequence).collect();
    info!("{} sequences to compare with", sequences.len());
    Ok(sequences)
}

pub fn run(params: &ExactParams) -> Result<()> {
    params.check_inputs()?;
    refgene::named_once(&params.reference_genes)?;
    info!("{}", what_is_counted(&params.alleles, &params.reads));
    let ready = Ready::of(params)?;
    let reads = reads_of(params, &ready.settings)?;
    let found = search(&reads, &ready.db, &ready.searched, &ready.settings)?;
    if let Some(nothing) = found.nothing() {
        say_nothing(nothing, &ready.settings)?;
    }
    let mut counts = found.counts.clone();
    counts.sort_by(|a, b| (&a.donor, &a.allele, &a.well).cmp(&(&b.donor, &b.allele, &b.well)));
    // What was found, before the filters on the plate columns: how well
    // each gene amplified.
    let gene_prefix = params.gene_prefix.as_deref();
    if !counts.is_empty() {
        let plate = Plate::of(&counts, gene_prefix)?;
        reads_per_gene(&counts, &plate.gene_count).show();
    }
    // The plate columns of the rows that are reported, and the filters on
    // them.
    let filters = FrequencyFilters {
        gene_prefix,
        allele_thresholds: params
            .allele_thresholds
            .is_some()
            .then_some(&ready.settings.allele_thresholds),
        gene_thresholds: ready.gene_thresholds.as_ref(),
        min_donor_median_ratio: params.min_donor_median_ratio,
        min_allele_median_ratio: params.min_allele_median_ratio,
        min_gene_median_ratio: params.min_gene_median_ratio,
    };
    let (counts, plate, filtered) = frequencies::apply_frequency_filters(counts, &filters)?;
    filtered.say(&filters);
    if let Some(message) = other_end::message(&counts, &found.layout, ready.settings.gene) {
        warn!("{message}");
    }
    let table = reported(params, &found, &counts, &plate)?;
    write_tables(params, &found, &table)
}

/// What the command has read and worked out before the reads are gone
/// through: the database and what the options say of it. What is wrong
/// there is said before the reads are read.
struct Ready {
    db: Vec<Allele>,
    searched: Searched,
    settings: ExactSearchSettings,
    gene_thresholds: Option<Thresholds>,
}

impl Ready {
    fn of(params: &ExactParams) -> Result<Ready> {
        let db = load_database(&params.alleles)?;
        let searched = searched_in(&db, params.search.gene)?;
        refgene::check(&params.reference_genes, &db, &searched, &params.alleles)?;
        if !params.reference_genes.is_empty() {
            info!("{}", reference_genes_message(&params.reference_genes));
        }
        if let Some(prefix) = params.gene_prefix.as_deref() {
            if let Some(message) = gene_prefix_message(prefix, &db, &params.alleles)? {
                info!("{message}");
            }
        }
        let mut settings = params.search.clone();
        if let Some(path) = &params.allele_thresholds {
            settings.allele_thresholds =
                thresholds::load(path, "--allele-thresholds", &db, params.share_rule)?;
        }
        let gene_thresholds = match &params.gene_thresholds {
            Some(path) => Some(thresholds::load(
                path,
                "--gene-thresholds",
                &db,
                params.share_rule,
            )?),
            None => None,
        };
        if let Some(path) = &params.compare_fasta {
            settings.compared_fasta = Some(load_compared_fasta(path)?);
        }
        Ok(Ready {
            db,
            searched,
            settings,
            gene_thresholds,
        })
    }
}

/// The reads of the plate, with what is said of how they are counted.
fn reads_of(params: &ExactParams, settings: &ExactSearchSettings) -> Result<Reads> {
    let reads = Reads::open(
        &params.reads,
        (params.max_reads > 0).then_some(params.max_reads),
    )?;
    if params.max_reads > 0 {
        info!("{}", max_reads_message(params.max_reads));
    }
    if settings.thresholds.min_count < 5 {
        warn!("--min-count below 5 may let sequencing errors through as alleles");
    }
    info!("{}", rss_side_message(&settings.rss_side, settings.gene));
    if settings.flank_variants != 1 {
        info!("{}", flank_variants_message(settings.flank_variants));
    }
    Ok(reads)
}

/// The table of the rows that are reported, `counts` with their plate
/// columns, with the columns of the references, of the evidence and of
/// possible spill-over. The columns stand beside the rows as they are:
/// none of them changes the rows or their order.
fn reported(
    params: &ExactParams,
    found: &ExactSearch,
    counts: &[CountRow],
    plate: &Plate,
) -> Result<Frame> {
    let mut table = found.table_of(counts)?;
    columns::plate::add_plate_context(&mut table, &COLUMNS, params.gene_prefix.as_deref())?;
    for reference in &params.reference_genes {
        refgene::add_reference_ratios(&mut table, counts, &plate.gene_count, reference)?;
    }
    // Only database sequences are counted here, so the plate shows no
    // artifacts to learn from: the evidence columns that rest on them are
    // left to `discover alleles`.
    let (observations, donors) = tables::observations(&found.found);
    columns::evidence::add_evidence_columns(
        &mut table,
        observations,
        &donors,
        COLUMNS.sequence,
        &columns::evidence::WITHOUT_ARTIFACTS,
    )?;
    // Donors whose alleles with few reads are explained far better by the
    // reads of one other well than without: reads may have changed wells.
    // Weighed over all alleles found, before the thresholds.
    let all = tables::seen(&found.found);
    let spill = columns::spill::Spill::of(&all);
    spill.add_columns(&mut table, &COLUMNS)?;
    say_possible_spill(&spill.marked());
    if let Some(path) = &params.spill_output {
        let reported = counts
            .iter()
            .map(|row| (row.donor.clone(), row.allele.clone()))
            .collect();
        let path = always_gz(path);
        write_tsv_gz(&path, &spill.evidence(&reported)?)?;
        info!(
            "What the marks of possible spill-over rest on is written to {}",
            path.display()
        );
    }
    Ok(table)
}

/// Write the table of the rows that are reported, and the tables of the
/// border filter and of the spacers where there are such.
fn write_tables(params: &ExactParams, found: &ExactSearch, table: &Frame) -> Result<()> {
    let table = written(table)?;
    let output = always_gz(&params.output);
    if !found.border.is_empty() {
        let path = border_path(&params.output);
        write_tsv(&path, &border_table(&found.border)?)?;
        info!(
            "What the read border left out, by donor and gene, is written to {}",
            path.display()
        );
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
    write_tsv_gz(&output, &table)?;
    info!(
        "The alleles that were found are written to {}",
        output.display()
    );
    Ok(())
}
