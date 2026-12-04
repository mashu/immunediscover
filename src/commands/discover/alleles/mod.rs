//! `discover alleles`: BLAST-based discovery of candidate alleles.
//!
//! Reads are assigned to (context-extended) database alleles with BLAST,
//! identical aligned segments are clustered per donor, the extension is
//! trimmed off again, and clusters passing the count, ratio, length and
//! distance filters are named: known alleles keep their name, anything
//! else receives a content-derived `_Sxxxx` name.

pub mod absorb;
pub mod affixes;
pub mod assign;
pub mod flank_split;
pub mod locate;
pub mod plate;
pub mod runner;
pub mod trim;
pub mod workdir;

use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

pub use self::absorb::{AbsorbSettings, DEFAULT_ABSORB_SHARE};
use self::affixes::ExtensionSettings;
pub use self::assign::{Aligner, AssignSettings, DEFAULT_BUILTIN_IDENTITY};
use self::plate::Plate;
use self::trim::{trim_and_align, AlignmentStats};
use self::workdir::{content_digest, file_identity, Fingerprint, RunLock, WorkLayout};
use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::error::{Error, Result};
use crate::evidence::observations::{from_clusters_with_donors, WORKING};
use crate::filters::{GermlineFilter, MaxThreshold, MinStringLength, MinThreshold, NonNegative};
use crate::frame::{format_float, Column, Frame};
use crate::io::compress;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;
use crate::logging::chart::{Bar, Bars};
use crate::logging::{with_thousands, Progress};
use crate::seq::reads_input;
use crate::seq::{load_database, unique_name, Allele};
use crate::{info, warn};

/// Parameters of the `discover alleles` command (after preset resolution).
#[derive(Debug, Clone)]
pub struct AllelesParams {
    pub input: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    /// FASTA of pseudogenes; hits to them are discarded.
    pub pseudo: Option<PathBuf>,
    /// Minimum reads and ratios, for a sequence and for its flank versions.
    pub thresholds: CountThresholds,
    pub subject_coverage: f64,
    pub max_distance: i64,
    /// Minimum length of the BLAST-aligned read segment (allele plus
    /// extension, before trimming).
    pub min_length: usize,
    pub edge: i64,
    /// Which program compares the reads with the database (with the
    /// arguments for `blastn`, if it is BLAST).
    pub aligner: Aligner,
    pub overwrite: bool,
    pub forward_extension: usize,
    pub reverse_extension: usize,
    /// Largest edit distance at which a read without an exact allele still
    /// supplies context to its nearest allele (0: exact matches only).
    pub extension_max_distance: usize,
    /// Extend an allele that occurs in no read with the context of the
    /// other alleles of its gene.
    pub gene_context: bool,
    pub min_quality: f64,
    /// Name non-identical sequences that are substrings of a known allele
    /// after that allele instead of as novel.
    pub name_substrings_as_known: bool,
    /// Keep clusters whose extension could not be trimmed off; they are
    /// exempt from the core coverage and distance filters.
    pub keep_failed: bool,
    pub min_core_coverage: f64,
    /// Maximum number of extension variants reported per allele.
    pub top: usize,
    pub verbose: bool,
    /// Add the evidence columns (copies, evidence, donors, ...) to the
    /// output.
    pub evidence: bool,
    /// Count the reads one difference away from a sequence with it
    /// (`--absorb-errors`); `None` leaves the reads as they are grouped.
    pub absorb: Option<AbsorbSettings>,
    pub work_dir: String,
}

/// Map a BLAST subject id to its database key; novel alleles map to their
/// base name (`TRGV2*01_S2223` -> `TRGV2*01`) when only that is known.
fn subject_to_db_key<'a>(subject: &'a str, keys: &HashSet<&str>) -> &'a str {
    if keys.contains(subject) {
        return subject;
    }
    if let Some((base, hash)) = subject.rsplit_once("_S") {
        let is_hash = !hash.is_empty() && hash.bytes().all(|b| b.is_ascii_digit());
        if is_hash && !base.is_empty() && keys.contains(base) {
            return base;
        }
    }
    subject
}

fn warn_if_short(label: &str, extension: usize) {
    if extension > 0 && extension < 7 {
        warn!("{label} extension {extension} is short and may lead to false positives");
    }
}

/// Load a FASTA for BLAST: every allele is named by the first word of its
/// header, which is what BLAST reports as subject id.
fn load_subjects(path: &Path) -> Result<Vec<Allele>> {
    Ok(load_database(path)?
        .into_iter()
        .map(|a| {
            let identifier = a.name.split_whitespace().next().unwrap_or_default();
            Allele::new(identifier, a.sequence)
        })
        .collect())
}

/// Pseudogenes under their BLAST names (prefixed `P`), then the alleles.
fn blast_subjects(pseudo: &[Allele], db: &[Allele]) -> Vec<Allele> {
    pseudo
        .iter()
        .map(|a| Allele::new(format!("P{}", a.name), a.sequence.clone()))
        .chain(db.iter().cloned())
        .collect()
}

/// Write the BLAST database FASTA.
fn write_combined_fasta(path: &Path, subjects: &[Allele]) -> Result<()> {
    let mut out = compress::create(path, false)?;
    let records = subjects
        .iter()
        .map(|a| (a.name.as_str(), a.sequence.as_str()));
    for (name, sequence) in records {
        // The trailing blank after the name is part of the original format.
        writeln!(out, ">{name} \n{sequence}").map_err(|e| Error::io(path, e))?;
    }
    out.flush().map_err(|e| Error::io(path, e))
}

/// Trim the database extension off every cluster and add `aln_qseq`,
/// `aln_mismatch`, `db_length` and `corecov`.
fn trim_clusters(
    clusters: &mut Frame,
    db: &[Allele],
    layout: &WorkLayout,
    params: &AllelesParams,
) -> Result<()> {
    info!("Loading affixes from {}", layout.affixes.display());
    let affixes = affixes::load_affixes(&layout.affixes)?;

    let by_name: HashMap<&str, &str> = db
        .iter()
        .map(|a| (a.name.as_str(), a.sequence.as_str()))
        .collect();
    let keys: HashSet<&str> = by_name.keys().copied().collect();
    let subjects: Vec<String> = clusters
        .column("sseqid")?
        .iter()
        .map(|v| v.julia_string().trim().to_string())
        .collect();
    let segments: Vec<String> = clusters
        .column("qseq")?
        .iter()
        .map(|v| v.julia_string())
        .collect();
    let no_affix = (String::new(), String::new());

    let progress = Progress::new(
        "Looking for flanks",
        "Looked for flanks in",
        "sequences",
        subjects.len(),
    );
    let results: Result<Vec<(trim::Trimmed, AlignmentStats, usize)>> = subjects
        .par_iter()
        .zip(&segments)
        .map(|(subject, segment)| {
            let key = subject_to_db_key(subject, &keys);
            let reference = by_name.get(key).ok_or_else(|| {
                Error::invalid(format!(
                    "BLAST subject '{subject}' is not a name in the database FASTA"
                ))
            })?;
            let (prefix, suffix) = affixes.get(key).unwrap_or(&no_affix);
            let mut stats = AlignmentStats::default();
            let trimmed = trim_and_align(
                segment,
                prefix,
                suffix,
                reference,
                params.min_quality,
                subject,
                &mut stats,
            )?;
            progress.add(1);
            Ok((trimmed, stats, reference.len()))
        })
        .collect();
    progress.finish();
    let results = results?;

    let mut stats = AlignmentStats::default();
    let mut sequences = Vec::with_capacity(results.len());
    let mut distances = Vec::with_capacity(results.len());
    let mut db_lengths = Vec::with_capacity(results.len());
    let mut coverage = Vec::with_capacity(results.len());
    for (trimmed, local, db_length) in results {
        stats.merge(local);
        coverage.push(if db_length > 0 {
            trimmed.sequence.len() as f64 / db_length as f64
        } else {
            0.0
        });
        db_lengths.push(db_length as i64);
        distances.push(trimmed.distance);
        sequences.push(trimmed.sequence);
    }
    clusters.set_column("aln_qseq", Column::from_strings(sequences))?;
    clusters.set_column("aln_mismatch", Column::from_ints(distances))?;
    clusters.set_column("db_length", Column::from_ints(db_lengths))?;
    clusters.set_column("corecov", Column::from_floats(coverage.iter().copied()))?;

    info!(
        "Flanks cut off: {} of {} sequences",
        with_thousands(stats.successful),
        with_thousands(subjects.len())
    );
    // Said when it happened, with the alleles it happened to: a warning
    // before the fact could name none.
    if let Some(report) =
        stats.failure_report(subjects.len(), params.min_quality, params.keep_failed)
    {
        warn!("{report}");
    }
    if params.verbose {
        for failure in &stats.failures {
            info!("  Failed [{}]: {}", failure.subject, failure.message);
        }
    }
    Ok(())
}

/// Drop clusters whose trimmed core covers too little of the database
/// allele.
///
/// A cluster whose trimming failed has no core; with `keep_failed` it is
/// passed on instead of being removed by the coverage threshold.
fn core_coverage_filter(clusters: &mut Frame, params: &AllelesParams) -> Result<()> {
    let before = clusters.nrows();
    let coverage = clusters.floats("corecov")?;
    let failed = clusters.ints("aln_mismatch")?;
    let mask: Vec<bool> = coverage
        .iter()
        .zip(&failed)
        .map(|(c, distance)| {
            c.is_some_and(|c| c >= params.min_core_coverage)
                || (params.keep_failed && distance.is_some_and(|d| d < 0))
        })
        .collect();
    *clusters = clusters.filter(&mask);
    info!(
        "Core coverage filter (>= {}): kept {} / {before}",
        format_float(params.min_core_coverage),
        clusters.nrows()
    );
    Ok(())
}

/// Temporary column holding the sequence that identifies a cluster's
/// allele: the trimmed sequence, or the aligned segment where trimming
/// failed (such clusters stay on their own).
const ALLELE_KEY: &str = "__allele";

/// How `discover alleles` tables name donor, gene and allele.
const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "sseqid",
    sequence: ALLELE_KEY,
};

/// Add `count` and `ratio`: reads per trimmed sequence, summed over the
/// clusters that differ only in their extension, and that count relative
/// to the best allele of the gene. Same meaning as in `search exact`.
fn add_allele_counts(clusters: &mut Frame) -> Result<()> {
    let key: Vec<String> = clusters
        .strs("aln_qseq")?
        .iter()
        .zip(clusters.strs("qseq")?)
        .map(|(core, segment)| match core.as_deref() {
            Some(core) if !core.is_empty() => core.to_string(),
            _ => segment.clone().unwrap_or_default(),
        })
        .collect();
    clusters.set_column(ALLELE_KEY, Column::from_strings(key))?;
    let full_count: Vec<i64> = clusters
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let count = allele_counts(clusters, &COLUMNS, &full_count)?;
    let ratio = ratio_to_gene_max(clusters, &COLUMNS, &count)?;
    clusters.set_column("count", Column::from_ints(count))?;
    clusters.set_column("ratio", Column::from_floats(ratio))?;
    Ok(())
}

/// `--absorb-errors`: give the reads one difference away from a sequence
/// back to it ([`absorb`]), count per allele anew, and write what was
/// taken in beside the output.
fn count_reads_with_one_error(
    clusters: &mut Frame,
    settings: &AbsorbSettings,
    thresholds: &CountThresholds,
    output: &Path,
) -> Result<()> {
    let rows_before = clusters.nrows();
    let stands = stands_by_itself(clusters, thresholds)?;
    let (taken, spared) = absorb::absorb_errors(clusters, settings, &stands)?;
    add_allele_counts(clusters)?;
    // Per allele, as `count` is: summed over the versions of its flanks.
    for name in [absorb::ABSORBED_READS, absorb::ABSORBED_SEQUENCES] {
        let per_row: Vec<i64> = clusters
            .ints(name)?
            .iter()
            .map(|c| c.unwrap_or(0))
            .collect();
        let per_allele = allele_counts(clusters, &COLUMNS, &per_row)?;
        clusters.set_column(name, Column::from_ints(per_allele))?;
    }
    let reads: i64 = taken.ints("reads")?.iter().map(|r| r.unwrap_or(0)).sum();
    let path = flank_split::sidecar_gz(output, "absorbed");
    write_tsv_gz(&path, &taken)?;
    info!(
        "Reads one difference from a more abundant sequence, counted with it: {} reads in {} of {} groups of identical reads; listed in {}",
        with_thousands(reads as usize),
        with_thousands(taken.nrows()),
        with_thousands(rows_before),
        path.display()
    );
    if spared > 0 {
        info!(
            "Left as they are: {} groups of reads one difference from a more abundant sequence that show an allele of the database, or a sequence that passes the thresholds in another donor",
            with_thousands(spared)
        );
    }
    Ok(())
}

/// For every row: whether its sequence stands for something itself, so
/// that its reads are not counted with another sequence. That is so when
/// the sequence, flanks cut off, is an allele of the database, or when
/// it passes `--min-count` and `--min-ratio` in some donor of the run.
fn stands_by_itself(clusters: &Frame, thresholds: &CountThresholds) -> Result<Vec<bool>> {
    let cores = clusters.strs("aln_qseq")?;
    let distance = clusters.ints("aln_mismatch")?;
    let count = clusters.ints("count")?;
    let ratio = clusters.floats("ratio")?;
    let passes: HashSet<&str> = (0..clusters.nrows())
        .filter(|&row| {
            count[row].unwrap_or(0) >= thresholds.min_count
                && ratio[row].unwrap_or(0.0) >= thresholds.min_ratio
        })
        .filter_map(|row| cores[row].as_deref())
        .filter(|core| !core.is_empty())
        .collect();
    Ok((0..clusters.nrows())
        .map(|row| match cores[row].as_deref() {
            Some(core) if !core.is_empty() => distance[row] == Some(0) || passes.contains(core),
            _ => false,
        })
        .collect())
}

/// Order clusters by donor, gene and allele, number the extension variants
/// of every allele by support (`flank_index`) and keep the best `top`.
fn rank_clusters(clusters: &Frame, top: usize) -> Result<Frame> {
    let ranked = rank_variants(&sort_variants(clusters, &COLUMNS)?, &COLUMNS, top)?;
    let columns: Vec<String> = ranked
        .names()
        .iter()
        .filter(|name| name.as_str() != ALLELE_KEY)
        .cloned()
        .collect();
    ranked.select(&columns)
}

/// Name every remaining cluster.
fn allele_names(
    clusters: &Frame,
    db: &[Allele],
    name_substrings_as_known: bool,
) -> Result<Vec<String>> {
    let distance = clusters.ints("aln_mismatch")?;
    let subjects: Vec<String> = clusters
        .column("sseqid")?
        .iter()
        .map(|v| v.julia_string())
        .collect();
    let sequences: Vec<String> = clusters
        .column("aln_qseq")?
        .iter()
        .map(|v| v.julia_string())
        .collect();
    Ok((0..clusters.nrows())
        .map(|row| {
            if distance[row] == Some(0) {
                return subjects[row].clone();
            }
            if name_substrings_as_known {
                if let Some(known) = db
                    .iter()
                    .find(|a| a.sequence.contains(sequences[row].as_str()))
                {
                    return known.name.clone();
                }
            }
            unique_name(&subjects[row], &sequences[row])
        })
        .collect())
}

/// Run the command.
impl AllelesParams {
    /// Check the files of the command line before any work starts.
    pub fn check_inputs(&self) -> Result<()> {
        let mut inputs = vec![
            reads_input(&self.input),
            Input::fasta(&self.fasta, "known alleles"),
        ];
        if let Some(pseudo) = &self.pseudo {
            inputs.push(Input::fasta(pseudo, "pseudogenes"));
        }
        inputs::check(&inputs)?;
        inputs::check_output(&self.output, &[&self.input, &self.fasta])?;
        match self.aligner {
            // Before the reads are loaded, not after the first long step.
            Aligner::Blast { .. } => runner::verify_blastn_version(),
            Aligner::Builtin { .. } => Ok(()),
        }
    }
}

/// Said whenever the reads are assigned by BLAST.
pub const LEGACY_BLAST: &str = "Assigning the reads with BLAST is the legacy way, kept to repeat analyses that were made with it. BLAST may stop before the end of an allele, so that a difference in its last bases is missed. The built-in aligner compares every allele from its first to its last base; leave out --assign-with blast to use it";

pub fn run(params: &AllelesParams) -> Result<()> {
    params.check_inputs()?;
    info!(
        "Discovery with read assignment by {}",
        params.aligner.label()
    );
    if matches!(params.aligner, Aligner::Blast { .. }) {
        warn!("{LEGACY_BLAST}");
    }
    let work_dir = workdir::resolve_work_dir(&params.work_dir)?;
    std::fs::create_dir_all(&work_dir).map_err(|e| Error::io(&work_dir, e))?;
    info!(
        "Work directory (caches, intermediates): {}",
        work_dir.display()
    );
    let layout = WorkLayout::new(
        &work_dir,
        &params.input,
        &params.fasta,
        params.pseudo.as_deref(),
    )?;
    layout.create_directories()?;
    // Held until the run ends: a second run on the same reads and
    // database would write the same intermediate files.
    let _lock = RunLock::acquire(&layout.run_dir)?;
    let db = load_subjects(&params.fasta)?;
    // BLAST and the tables of --write-unfiltered need every read at
    // once; otherwise the reads stay in their file.
    let in_portions = matches!(params.aligner, Aligner::Builtin { .. }) && !params.verbose;
    let mut plate: Option<Plate> = None;
    warn_if_short("Forward", params.forward_extension);
    warn_if_short("Reverse", params.reverse_extension);

    let pseudo = match &params.pseudo {
        Some(path) => load_subjects(path)?,
        None => Vec::new(),
    };
    let subjects = blast_subjects(&pseudo, &db);
    write_combined_fasta(&layout.combined_fasta, &subjects)?;

    let extending = params.forward_extension != 0 || params.reverse_extension != 0;
    let blast_fasta = if extending {
        // The extended database depends on the reads, on every subject
        // sequence and on the extension lengths. Pseudogenes are extended
        // like the alleles, so that they compete for reads on equal terms.
        let fingerprint = Fingerprint::of(&[
            file_identity(&params.input)?,
            content_digest(&layout.combined_fasta)?,
            params.forward_extension.to_string(),
            params.reverse_extension.to_string(),
            params.extension_max_distance.to_string(),
            params.gene_context.to_string(),
        ]);
        let current = fingerprint.matches(&layout.extended_fasta) && layout.affixes.is_file();
        if !current || params.overwrite {
            info!(
                "Extending gene sequences by {} forward and {} reverse nucleotides",
                params.forward_extension, params.reverse_extension
            );
            let settings = ExtensionSettings {
                forward: params.forward_extension,
                reverse: params.reverse_extension,
                max_distance: params.extension_max_distance,
                gene_fallback: params.gene_context,
            };
            let extended = if in_portions {
                affixes::accumulate_affixes_from(&subjects, &settings, |add| {
                    plate = Some(Plate::open(&params.input, add)?);
                    Ok(())
                })?
            } else {
                let whole = plate.insert(Plate::whole(&params.input)?);
                // The sequences are read where they are, not copied.
                let copied: Vec<String>;
                let sequences: Vec<&str> = match (whole.sequences(), &*whole) {
                    (Some(sequences), _) => sequences,
                    (None, Plate::Whole(reads)) => {
                        copied = reads
                            .column("genomic_sequence")?
                            .iter()
                            .map(|v| v.julia_string())
                            .collect();
                        copied.iter().map(String::as_str).collect()
                    }
                    (None, Plate::Portions(_)) => unreachable!("the table was read whole"),
                };
                affixes::accumulate_affixes(&subjects, &sequences, &settings)?
            };
            affixes::save_extended(&extended, &layout.extended_fasta, &layout.affixes)?;
            fingerprint.record(&layout.extended_fasta)?;
            info!("Saved affixes in {}", layout.affixes.display());
        } else {
            info!(
                "Using existing extended sequences from {}",
                layout.extended_fasta.display()
            );
        }
        &layout.extended_fasta
    } else {
        info!("No sequence extension requested, using original sequences");
        affixes::write_affixes(&layout.affixes, [("", "", "")].into_iter())?;
        &layout.combined_fasta
    };

    let plate = match plate {
        Some(plate) => plate,
        None if in_portions => Plate::open(&params.input, &mut |_| Ok(()))?,
        None => Plate::whole(&params.input)?,
    };
    let mut clusters = assign::blast_discover(
        &params.input,
        &plate,
        blast_fasta,
        &layout,
        &AssignSettings {
            aligner: params.aligner.clone(),
            max_distance: params.max_distance,
            min_edge: params.edge,
            min_subject_coverage: params.subject_coverage,
            verbose: params.verbose,
            overwrite: params.overwrite,
        },
    )?;

    if extending {
        trim_clusters(&mut clusters, &db, &layout, params)?;
    } else {
        clusters.set_column("aln_qseq", clusters.column("qseq")?.clone())?;
        clusters.set_column("aln_mismatch", clusters.column("mismatch")?.clone())?;
    }
    add_allele_counts(&mut clusters)?;
    if extending {
        core_coverage_filter(&mut clusters, params)?;
    }
    // The evidence is learned from everything the run saw, cut or not,
    // and from the reads as they are: a read counts for what it shows.
    let all_clusters = params.evidence.then(|| clusters.clone());
    if let Some(settings) = &params.absorb {
        count_reads_with_one_error(
            &mut clusters,
            settings,
            &params.thresholds,
            &always_gz(&params.output),
        )?;
    }

    let output = always_gz(&params.output);
    // Sequences that pass --min-count and --min-ratio but of which every
    // flank version fails --min-full-count or --min-full-ratio (their
    // reads are spread over several versions of the flanks).
    let flank_split = flank_split::find_flank_split_alleles(&clusters, &params.thresholds)?;
    flank_split::report_flank_split_losses(&flank_split, &params.thresholds, &output)?;

    if params.verbose {
        let unfiltered = flank_split::unfiltered_sidecar(&output);
        let export = written(&clusters, &db)?;
        write_tsv_gz(&unfiltered, &export)?;
        info!(
            "Unfiltered clusters (before abundance cuts) written to {}",
            unfiltered.display()
        );
    }

    let mut filter = GermlineFilter::new()
        .with(MinThreshold::new(
            "full_count",
            params.thresholds.min_full_count as f64,
            "--min-full-count",
        ))
        .with(MinThreshold::new(
            "full_ratio",
            params.thresholds.min_full_ratio,
            "--min-full-ratio",
        ))
        // The same thresholds at allele level, as in `search exact`.
        .with(MinThreshold::new(
            "count",
            params.thresholds.min_count as f64,
            "--min-count",
        ))
        .with(MinThreshold::new(
            "ratio",
            params.thresholds.min_ratio,
            "--min-ratio",
        ))
        .with(MinStringLength::new(
            "qseq",
            params.min_length,
            "--min-length",
        ));
    if !params.keep_failed {
        filter.push(NonNegative::new("aln_mismatch", "cutting off the flanks"));
    }
    filter.push(MaxThreshold::new(
        "aln_mismatch",
        params.max_distance as f64,
        "--max-distance",
    ));
    let found = clusters.nrows();
    let kept = filter.apply_step_by_step(&mut clusters)?;
    thresholds_chart(found, &kept).show();
    let mut clusters = rank_clusters(&clusters, params.top)?;

    let names = allele_names(&clusters, &db, params.name_substrings_as_known)?;
    report_what_was_found(&names, clusters.strs("case")?, &db);
    clusters.set_column("allele_name", Column::from_strings(names))?;
    // The reported sequences among those of the other donors.
    columns::plate::add_plate_context(&mut clusters, &REPORTED, None)?;
    if let Some(all_clusters) = &all_clusters {
        info!(
            "Adding evidence columns: {}",
            columns::evidence::COLUMNS.join(", ")
        );
        let (observations, donors) = from_clusters_with_donors(all_clusters, &WORKING)?;
        columns::evidence::add_evidence_columns(
            &mut clusters,
            observations,
            &donors,
            WORKING.sequence,
            &columns::evidence::COLUMNS,
        )?;
    }

    let clusters = written(&clusters, &db)?;
    info!(
        "Saving discovered gene sequences in compressed {} file",
        output.display()
    );
    write_tsv_gz(&output, &clusters)
}

/// One line on the result: how many of the reported sequences are known
/// alleles and how many are not in the database.
fn report_what_was_found(names: &[String], cases: &[Option<String>], db: &[Allele]) {
    let known_names: HashSet<&str> = db.iter().map(|allele| allele.name.as_str()).collect();
    let reported: HashSet<&str> = names.iter().map(String::as_str).collect();
    let known = reported
        .iter()
        .filter(|name| known_names.contains(*name))
        .count();
    let donors: HashSet<&str> = cases.iter().flatten().map(String::as_str).collect();
    info!(
        "Reported in {} donors: {} known alleles and {} sequences that are not in the database ({} rows)",
        donors.len(),
        known,
        reported.len() - known,
        names.len()
    );
}

/// What every threshold leaves of the sequences found, as a chart: the
/// bar of a threshold is what is left after it, the note what it
/// removed. It shows at a glance which setting costs candidates.
fn thresholds_chart(found: usize, kept: &[(String, usize)]) -> Bars {
    let mut bars = vec![Bar::new("found", found)];
    let mut before = found;
    for (label, left) in kept {
        let removed = before - left;
        let bar = Bar::new(format!("after {label}"), *left);
        bars.push(if removed > 0 {
            bar.note(format!("{} removed", with_thousands(removed)))
        } else {
            bar
        });
        before = *left;
    }
    Bars::new(
        "Left after each threshold (rows: a sequence with its flanks in one donor)",
        bars,
    )
}

/// The reported rows once they are named: one allele is one name and one
/// sequence in a donor.
const REPORTED: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "allele_name",
    sequence: "aln_qseq",
};

/// The working names of the clusters and the names they are written
/// under ([`crate::columns`]).
const WRITTEN_NAMES: [(&str, &str); 6] = [
    ("sseqid", columns::NEAREST_ALLELE),
    ("aln_qseq", columns::SEQUENCE),
    ("aln_mismatch", columns::DB_DISTANCE),
    ("qseq", "sequence_with_flanks"),
    ("mismatch", "differences_with_flanks"),
    ("corecov", "relative_length"),
];

/// The clusters as they are written: public names, the order of every
/// table of sequences, and no distance where the flanks could not be cut
/// off (the working table marks those rows with -1).
fn written(clusters: &Frame, db: &[Allele]) -> Result<Frame> {
    let mut clusters = clusters.clone();
    let alleles: Vec<(&str, &str)> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    columns::add_differences(
        &mut clusters,
        &alleles,
        ("sseqid", "aln_qseq", "aln_mismatch"),
    )?;
    let mut table = columns::published(&clusters, &WRITTEN_NAMES, &[ALLELE_KEY])?;
    if table.has_column(columns::DB_DISTANCE) {
        let distances = table
            .ints(columns::DB_DISTANCE)?
            .into_iter()
            .map(|d| d.filter(|d| *d >= 0))
            .collect();
        table.set_column(columns::DB_DISTANCE, Column::Int(distances))?;
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn novel_subject_ids_map_to_their_base_allele() {
        let keys: HashSet<&str> = ["TRGV2*01", "IGHV1-2*02_S1234"].into_iter().collect();
        assert_eq!(subject_to_db_key("TRGV2*01", &keys), "TRGV2*01");
        assert_eq!(subject_to_db_key("TRGV2*01_S2223", &keys), "TRGV2*01");
        assert_eq!(
            subject_to_db_key("IGHV1-2*02_S1234", &keys),
            "IGHV1-2*02_S1234"
        );
        assert_eq!(subject_to_db_key("X*01_S12", &keys), "X*01_S12");
        assert_eq!(subject_to_db_key("TRGV2*01_Sab", &keys), "TRGV2*01_Sab");
    }

    /// Donor D1, subject A*01: the same trimmed sequence in three extension
    /// contexts (6, 3 and 2 reads), a second sequence (4 reads), and two
    /// clusters whose trimming failed.
    fn clusters() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1; 6])),
            ("case", Column::from_strings(["D1"; 6])),
            ("sseqid", Column::from_strings(["A*01"; 6])),
            (
                "qseq",
                Column::from_strings([
                    "ttACGTcc", "ttACGTca", "tgACGTcc", "ttACGAcc", "xxxx", "yyyy",
                ]),
            ),
            ("full_count", Column::from_ints([3, 6, 2, 4, 5, 1])),
            ("gene", Column::from_strings(["A"; 6])),
            (
                "aln_qseq",
                Column::from_strings(["ACGT", "ACGT", "ACGT", "ACGA", "", ""]),
            ),
            ("aln_mismatch", Column::from_ints([0, 0, 0, 1, -1, -1])),
        ])
        .unwrap()
    }

    #[test]
    fn count_is_the_allele_total_over_extension_variants() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        // Failed clusters have no trimmed sequence and are not pooled.
        assert_eq!(
            frame.ints("count").unwrap(),
            [11, 11, 11, 4, 5, 1].map(Some)
        );
        let ratio: Vec<f64> = frame
            .floats("ratio")
            .unwrap()
            .iter()
            .map(|r| r.unwrap())
            .collect();
        assert_eq!(ratio[0], 1.0);
        assert_eq!(ratio[3], 4.0 / 11.0);
    }

    #[test]
    fn best_supported_variant_represents_the_allele() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        let best = rank_clusters(&frame, 1).unwrap();
        assert!(!best.has_column(ALLELE_KEY));
        let segments = best.strs("qseq").unwrap();
        let segments: Vec<&str> = segments.iter().map(|s| s.as_deref().unwrap()).collect();
        // One row per sequence: ACGA, ACGT (its 6-read variant), and the
        // two failed clusters, each on its own.
        assert_eq!(segments, ["ttACGAcc", "ttACGTca", "xxxx", "yyyy"]);
        assert_eq!(best.ints("flank_index").unwrap(), [Some(1); 4]);
        let all = rank_clusters(&frame, 10).unwrap();
        assert_eq!(all.nrows(), 6);
        assert_eq!(
            all.ints("flank_index").unwrap(),
            [1, 1, 2, 3, 1, 1].map(Some)
        );
    }
}
