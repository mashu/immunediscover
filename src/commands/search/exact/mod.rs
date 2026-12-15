//! `search exact`: count exact occurrences of database alleles in reads.

pub mod border;
pub mod flanks;
pub mod frequencies;
pub mod refgene;
pub mod scan;
pub mod summarize;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

pub use flanks::{FlankMode, RssElement};
pub use frequencies::Thresholds;
pub use scan::BorderRow;

use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame, SortKey};
use crate::io::fasta::read_fasta;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_tsv, write_tsv, write_tsv_gz};
use crate::logging::chart::{natural_order, Bar, Bars};
use crate::logging::with_thousands;
use crate::seq::reads_input;
use crate::seq::{load_database, Allele, GeneType, Reads};
use crate::{info, warn};

/// Settings of the core search (shared with `discover dgenes`).
#[derive(Debug, Clone)]
pub struct ExactSearchSettings {
    pub gene: GeneType,
    /// Minimum reads and ratios, for an allele and for its flank variants.
    pub thresholds: CountThresholds,
    /// Bases reported on the side without a recombination signal.
    pub affix: usize,
    pub mode: FlankMode,
    /// Maximum number of flank variants reported per allele.
    pub top: usize,
    /// Alleles/genes exempt from ratio thresholds.
    pub expected: Thresholds,
    /// Sequences of a reference set, to label unknown ones as `Novel`.
    pub known_sequences: Option<HashSet<String>>,
    pub border: usize,
    pub adjust_per_gene_extension: bool,
    pub adjust_percent: f64,
    /// Write every match before the thresholds to this path (gzip).
    pub raw: Option<PathBuf>,
}

impl ExactSearchSettings {
    /// The defaults of the original library function `exact_search`.
    pub fn new(gene: GeneType) -> Self {
        ExactSearchSettings {
            gene,
            thresholds: CountThresholds::same(10, 0.01),
            affix: 13,
            mode: FlankMode::all_rss(),
            top: 10,
            expected: HashMap::new(),
            known_sequences: None,
            border: 0,
            adjust_per_gene_extension: false,
            adjust_percent: 1.0,
            raw: None,
        }
    }
}

/// Result of the core search.
pub struct ExactSearch {
    /// One row per allele (and flank variant) passing the thresholds.
    pub counts: Frame,
    /// The same before the thresholds: every allele found in any donor.
    pub found: Frame,
    /// Border-filter statistics per donor and gene (extension mode only).
    pub border: Vec<BorderRow>,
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

/// Why a search counted nothing. The database sequences may lie in no
/// read; or they lie in reads, and `--read-border` took every one of
/// the places out, which is another fault with another remedy.
fn nothing_counted(border: &[BorderRow], border_bases: usize) -> String {
    let matched: usize = border.iter().map(|row| row.matched_total).sum();
    if matched == 0 {
        return "none of the database sequences occurs unchanged in any read. Check that the reads and the database belong together (gene type, species); `discover alleles` also finds alleles that differ from the database".to_string();
    }
    format!(
        "the database sequences occur unchanged at {} in the reads, but none of them is counted: at every one the bases reported beside the allele, on the side of the recombination signal, reach into the {border_bases} {} at the end of the read that --read-border keeps clear, or the read ends before them. Give a smaller --read-border, report fewer bases beside the allele (--rss, --rss-side-bases), or have them shortened per gene (--rss-side-bases with --adjust-rss-side)",
        if matched == 1 {
            "1 place".to_string()
        } else {
            format!("{} places", with_thousands(matched))
        },
        if border_bases == 1 { "base" } else { "bases" },
    )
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

/// `<output>.border.tsv` next to the result table.
fn border_path(output: &Path) -> PathBuf {
    let text = output.to_string_lossy();
    let base = text.strip_suffix(".gz").unwrap_or(&text);
    PathBuf::from(format!("{base}.border.tsv"))
}

/// Search every read for every allele and summarise per donor.
pub fn exact_search(
    table: &Reads,
    db: &[Allele],
    settings: &ExactSearchSettings,
) -> Result<ExactSearch> {
    let thresholds = settings.thresholds;
    info!(
        "Thresholds for {} genes: --min-count {}, --min-ratio {}{}",
        settings.gene,
        thresholds.min_count,
        crate::frame::format_float(thresholds.min_ratio),
        if thresholds.differ_by_level() {
            format!(
                "; for flank versions --min-full-count {}, --min-full-ratio {}",
                thresholds.min_full_count,
                crate::frame::format_float(thresholds.min_full_ratio)
            )
        } else {
            "; the same for flank versions".to_string()
        }
    );
    let scanned = scan::scan(
        table,
        db,
        &scan::ScanSettings {
            gene: settings.gene,
            affix: settings.affix,
            mode: &settings.mode,
            border: settings.border,
            adjust_per_gene_extension: settings.adjust_per_gene_extension,
            adjust_percent: settings.adjust_percent,
            keep_raw: settings.raw.is_some(),
        },
    )?;
    log_border_statistics(&scanned.border);
    if scanned.collapsed.nrows() == 0 {
        return Err(Error::invalid(nothing_counted(
            &scanned.border,
            settings.border,
        )));
    }
    if let (Some(path), Some(raw)) = (&settings.raw, &scanned.raw) {
        let raw = columns::published(raw, &[("db_name", columns::ALLELE_NAME)], &[])?;
        write_tsv_gz(path, &raw)?;
        info!(
            "Matches before the thresholds written to {}",
            path.display()
        );
    }

    let with_ratios =
        summarize::add_counts_and_ratios(&scanned.collapsed, settings.known_sequences.as_ref())?;
    let counts = summarize::filter_and_rank(
        &with_ratios,
        &summarize::CountFilters {
            thresholds: settings.thresholds,
            expected: &settings.expected,
            top: settings.top,
        },
    )?;
    Ok(ExactSearch {
        counts,
        found: with_ratios,
        border: scanned.border,
    })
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
    /// `--gene-prefix`: with it, only alleles whose name starts with
    /// this text are counted among the reads of a donor; the others are
    /// control genes. Without it every allele of the database counts.
    pub locus: Option<String>,
    pub ref_fasta: Option<PathBuf>,
    /// Where to write what the marks of possible spill-over rest on.
    pub spill: Option<PathBuf>,
}

/// Read a two-column `name`/`ratio` threshold table.
pub fn load_thresholds(path: &Path, what: &str) -> Result<Thresholds> {
    let table = read_tsv(path)?;
    let names = table.column("name")?;
    let ratios = table.floats("ratio")?;
    if table.nrows() > 0 {
        info!("{what}: a table with {} entries", table.nrows());
    }
    names
        .iter()
        .zip(ratios)
        .map(|(name, ratio)| {
            let ratio = ratio.ok_or_else(|| Error::parse(path, "missing ratio value"))?;
            Ok((name.text(), ratio))
        })
        .collect()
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
        Ok(())
    }
}

/// At most this many names are written into one message.
const NAMED: usize = 5;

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
    let mut named: Vec<String> = outside.iter().take(NAMED).map(|n| n.to_string()).collect();
    if outside.len() > NAMED {
        named.push(format!("{} more", outside.len() - NAMED));
    }
    Ok(Some(format!(
        "--gene-prefix {prefix}: {} of {} alleles have names that start otherwise and are taken for control genes ({}). They are reported like the others, but their reads are not counted among the reads of a donor (case_count), and --min-allele-median-ratio and --min-gene-median-ratio are not applied to them",
        outside.len(),
        db.len(),
        named.join(", ")
    )))
}

/// `--reference-genes` adds columns named after the gene of each
/// reference, so two references of one gene would write the same columns.
fn check_reference_genes(refgenes: &[String]) -> Result<()> {
    let mut seen: HashMap<&str, &str> = HashMap::new();
    for reference in refgenes {
        let gene = crate::seq::gene_of(reference);
        if let Some(first) = seen.insert(gene, reference) {
            return Err(Error::settings(format!(
                "--reference-genes names {first} and {reference}, which both stand for the gene {gene}. The columns of a reference are named after its gene (count_{gene}_ratio), so the gene can be given once: name the gene, or one of its alleles"
            )));
        }
    }
    Ok(())
}

pub fn run(params: &ExactParams) -> Result<()> {
    params.check_inputs()?;
    check_reference_genes(&params.refgenes)?;
    info!("Exact search");
    if !params.refgenes.is_empty() {
        info!("Using reference genes {:?}", params.refgenes);
    }
    // The database first: what is wrong with it is said before the reads
    // are gone through.
    let db = load_database(&params.fasta)?;
    let locus = params.locus.as_deref();
    if let Some(prefix) = locus {
        if let Some(message) = gene_prefix_message(prefix, &db, &params.fasta)? {
            info!("{message}");
        }
    }
    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;
    if params.limit > 0 {
        info!("Limiting reads to {}", params.limit);
    }
    if params.search.thresholds.min_count < 5 {
        warn!("--min-count below 5 may let sequencing errors through as alleles");
    }
    match &params.search.mode {
        FlankMode::Extension(length) => info!("Using extension mode with length {length}"),
        FlankMode::Rss(elements) => {
            let names: Vec<&str> = elements.iter().map(|e| e.column()).collect();
            info!("Extract RSS: {}", names.join(","));
        }
    }
    if params.search.top != 1 {
        info!(
            "Uncollapsed mode; at most {} full records returned.",
            params.search.top
        );
    }

    let mut settings = params.search.clone();
    if let Some(path) = &params.expect {
        settings.expected = load_thresholds(path, "--allele-thresholds")?;
    }
    let deletion = match &params.deletion {
        Some(path) => Some(load_thresholds(path, "--gene-thresholds")?),
        None => None,
    };
    if let Some(path) = &params.ref_fasta {
        settings.known_sequences = Some(load_known_sequences(path)?);
    }

    let found = exact_search(&table, &db, &settings)?;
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

    for refgene in &params.refgenes {
        counts = refgene::add_reference_ratios(&counts, refgene)?;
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
    write_tsv_gz(&output, &counts)?;
    info!(
        "Exact search data saved in compressed {} file",
        output.display()
    );
    Ok(())
}
