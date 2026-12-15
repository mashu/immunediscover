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
