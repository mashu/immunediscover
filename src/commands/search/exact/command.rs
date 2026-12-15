//! The command `search exact`: its parameters and its steps.

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use super::chart::reads_per_gene;
use super::files::{border_path, spacer_path};
use super::messages::{gene_prefix_message, say_nothing, say_possible_spill, spacer_messages};
use super::tables::{border_table, written};
use super::{
    frequencies, refgene, search, searched_in, summarize, thresholds, ExactSearchSettings,
    FlankMode, ShareRule,
};
use crate::columns;
use crate::error::Result;
use crate::frame::SortKey;
use crate::io::fasta::read_fasta;
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::seq::{load_database, Reads};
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
    pub min_allele_median_ratio: f64,
    pub min_gene_median_ratio: f64,
    pub reference_genes: Vec<String>,
    /// Use only the first this many reads (0 = all; `--max-reads`).
    pub max_reads: usize,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `allele_share_of_gene`.
    pub allele_thresholds: Option<PathBuf>,
    /// TSV (`name`, `ratio`) of per-allele/gene minimum `gene_share_of_case`.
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
    info!("Exact search");
    // The database first, and what the options say of it: what is wrong
    // there is said before the reads are gone through.
    let db = load_database(&params.alleles)?;
    let searched = searched_in(&db)?;
    refgene::check(&params.reference_genes, &db, &searched, &params.alleles)?;
    if !params.reference_genes.is_empty() {
        info!("Reference genes: {}", params.reference_genes.join(", "));
    }
    let gene_prefix = params.gene_prefix.as_deref();
    if let Some(prefix) = gene_prefix {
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

    let table = Reads::open(
        &params.reads,
        (params.max_reads > 0).then_some(params.max_reads),
    )?;
    if params.max_reads > 0 {
        info!("Limiting reads to {}", params.max_reads);
    }
    if settings.thresholds.min_count < 5 {
        warn!("--min-count below 5 may let sequencing errors through as alleles");
    }
    match &settings.rss_side {
        FlankMode::Extension(length) => info!("Using extension mode with length {length}"),
        FlankMode::Rss(elements) => {
            let names: Vec<&str> = elements.iter().map(|e| e.column()).collect();
            info!("Extract RSS: {}", names.join(","));
        }
    }
    if settings.flank_variants != 1 {
        info!(
            "Uncollapsed mode; at most {} full records returned.",
            settings.flank_variants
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
        columns::plate::add_plate_context(&mut all, &summarize::COLUMNS, gene_prefix)?;
        reads_per_gene(&all)?.show();
    }
    // The plate columns of the rows that are reported, and the filters on
    // them.
    let filters = frequencies::FrequencyFilters {
        gene_prefix,
        allele_thresholds: params
            .allele_thresholds
            .is_some()
            .then_some(&settings.allele_thresholds),
        gene_thresholds: gene_thresholds.as_ref(),
        min_allele_median_ratio: params.min_allele_median_ratio,
        min_gene_median_ratio: params.min_gene_median_ratio,
    };
    let (mut counts, filtered) = frequencies::apply_frequency_filters(&counts, &filters)?;
    filtered.say(&filters);

    // Columns beside the rows as they stand: a reference changes neither
    // the rows nor their order.
    for reference in &params.reference_genes {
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
    if let Some(path) = &params.spill_output {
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
