//! Matching the reads to the alleles and grouping what matched.
//!
//! Every read is matched to the sequence of the search database it is
//! nearest to: an allele between its flanks
//! ([`super::affixes`]). The part of the read that matched, written like
//! the allele, is what the rest of the command works with: reads of one
//! donor that show the same part are one group, counted in `full_count`.
//!
//! Which allele a group was matched to only says with which flanks it is
//! to be cut ([`super::trim`]); what its sequence is, is found from the
//! sequence afterwards ([`super::identity`]). So nothing is decided here
//! by the number of differences, with one exception: a match that chance
//! alone could give ([`crate::align::chance`]) is no match. A read that
//! covers a short piece of an allele and its flanks, with differences,
//! says nothing about the allele.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use super::plate::{Plate, ReadIndex};
use super::runner::{blastn, ensure_blast_db, verify_blastn_version, COLUMNS};
use super::workdir::{content_digest, file_identity, Fingerprint, WorkLayout};
use super::MATCHED_FROM;
use crate::align::chance::ChanceLimits;
use crate::align::search::{Database, Hit, Hits, Remembered, Settings};
use crate::columns::read_quality::{expected_errors_of_reads, ReadErrors};
use crate::commands::search::nearest::{bit_score, e_value, load_database};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress;
use crate::io::tsv::{read_table, read_tsv, write_table, ReadOptions, WriteOptions};
use crate::logging::{with_thousands, Progress};
use crate::seq::dna::reverse_complement;
use crate::{info, warn};

/// The program that compares reads with the database.
#[derive(Debug, Clone, PartialEq)]
pub enum Aligner {
    /// NCBI `blastn`, which must be installed, with extra arguments for it.
    Blast { args: String },
    /// The aligner that is part of this program ([`crate::align::search`]).
    /// A read is matched to a database sequence with at most
    /// `1 - min_identity` differences per base; reads further from every
    /// sequence are left out.
    Builtin { min_identity: f64 },
}

impl Aligner {
    /// Name for messages.
    pub fn label(&self) -> &'static str {
        match self {
            Aligner::Blast { .. } => "BLAST",
            Aligner::Builtin { .. } => "the built-in aligner",
        }
    }
}

/// Thresholds of the assignment step.
#[derive(Debug, Clone)]
pub struct AssignSettings {
    pub aligner: Aligner,
    /// Minimum distance of the aligned segment from both read ends.
    pub min_edge: i64,
    /// Minimum alignment length relative to the subject length.
    pub min_subject_coverage: f64,
    /// Also write intermediate tables into the run directory.
    pub verbose: bool,
    /// Ignore a cached BLAST result.
    pub overwrite: bool,
}

fn text_cells(frame: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(frame
        .column(column)?
        .iter()
        .map(|v| v.julia_string())
        .collect())
}

fn numbers(frame: &Frame, column: &str) -> Result<Vec<f64>> {
    frame
        .floats(column)?
        .into_iter()
        .map(|v| {
            v.ok_or_else(|| Error::invalid(format!("BLAST column {column} has an empty value")))
        })
        .collect()
}

fn write_query_fasta(path: &Path, reads: &Frame) -> Result<()> {
    let unique = reads
        .select(&["well", "case", "name", "genomic_sequence"])?
        .unique();
    let mut out = compress::create(path, false)?;
    for row in 0..unique.nrows() {
        let cell =
            |column: &str| -> Result<String> { Ok(unique.value(row, column)?.julia_string()) };
        writeln!(
            out,
            ">{} {} {}\n{}",
            cell("name")?,
            cell("well")?,
            cell("case")?,
            cell("genomic_sequence")?
        )
        .map_err(|e| Error::io(path, e))?;
    }
    out.finish()
}

/// Row index of the best hit of every query, queries in group order.
/// "Best" is the highest (pident, qcovhsp, qcovs, bitscore), first hit wins ties.
fn best_hits(hits: &Frame) -> Result<Vec<usize>> {
    let keys = [
        numbers(hits, "pident")?,
        numbers(hits, "qcovhsp")?,
        numbers(hits, "qcovs")?,
        numbers(hits, "bitscore")?,
    ];
    let better = |a: usize, b: usize| -> bool {
        keys.iter()
            .map(|k| k[a].total_cmp(&k[b]))
            .find(|o| o.is_ne())
            .is_some_and(|o| o.is_gt())
    };
    Ok(hits
        .group_by(&["qseqid"])?
        .iter()
        .map(|rows| {
            rows.iter()
                .copied()
                .reduce(|best, row| if better(row, best) { row } else { best })
                .expect("groups are non-empty")
        })
        .collect())
}

/// The part of a read that matched, written like its allele, and the
/// number of read bases on the allele's 5' and 3' side.
///
/// `start` and `end` are the first base of the part in the read (0 for
/// the first base of the read) and the base after its last. For a match
/// on the other strand the part is reverse-complemented and the two
/// sides swap. `None` if the read has no such part, or holds a letter
/// that has no complement.
fn oriented_segment(
    read: &str,
    start: usize,
    end: usize,
    minus_strand: bool,
) -> Option<(String, i64, i64)> {
    let segment = read.get(start..end)?;
    let (before, after) = (start as i64, (read.len() - end) as i64);
    if minus_strand {
        return Some((reverse_complement(segment)?, after, before));
    }
    Some((segment.to_string(), before, after))
}

/// The identity the built-in aligner asks for unless told otherwise. Low
/// on purpose: no read that resembles an allele is given up; the
/// thresholds of the later steps decide what is reported.
pub const DEFAULT_BUILTIN_IDENTITY: f64 = 0.7;

/// Best BLAST hit of every read: run `blastn` (or reuse its cached result)
/// and keep the best row per read. Columns as in [`COLUMNS`].
fn blast_best_hits(
    input_tsv: &Path,
    reads: &Frame,
    database_fasta: &Path,
    layout: &WorkLayout,
    blast_args: &str,
    settings: &AssignSettings,
) -> Result<Frame> {
    verify_blastn_version()?;
    // The cached hits depend on the reads, the database and the arguments.
    let fingerprint = Fingerprint::of(&[
        file_identity(input_tsv)?,
        content_digest(database_fasta)?,
        blast_args.to_string(),
    ]);
    let cached = layout.hits.is_file();
    let current = fingerprint.matches(&layout.hits);
    info!(
        "BLAST cache check: file='{}', exists={cached}, current={current}, overwrite={}",
        layout.hits.display(),
        settings.overwrite
    );
    if cached && !current && !settings.overwrite {
        info!(
            "Cached BLASTn results were made from other inputs or arguments; running BLASTn again."
        );
    }
    if current && !settings.overwrite {
        info!(
            "BLASTn results already exist {}. Skipping BLASTn.",
            layout.hits.display()
        );
    } else {
        info!("Running BLASTn. This may take a while.");
        let database = ensure_blast_db(database_fasta)?;
        // The reads are written out only when BLAST is going to read them,
        // and the result takes its place only once it is complete.
        write_query_fasta(&layout.query_fasta, reads)?;
        let partial = layout.run_dir.join("hits.partial.blast.gz");
        let searched = blastn(&layout.query_fasta, &database, &partial, blast_args);
        let _ = std::fs::remove_file(&layout.query_fasta);
        searched?;
        std::fs::rename(&partial, &layout.hits).map_err(|e| Error::io(&layout.hits, e))?;
        fingerprint.record(&layout.hits)?;
    }

    let hits = read_table(&layout.hits, &ReadOptions::tsv().header(&COLUMNS))?;
    info!(
        "BLASTn results read from {}: {} rows",
        layout.hits.display(),
        hits.nrows()
    );
    if hits.nrows() == 0 {
        return Err(Error::invalid(
            "BLAST found no read that resembles an allele of the database. Check that the reads and the database belong together (gene type, species) and, if given, the settings of --blast-args",
        ));
    }
    let best = hits.take(&best_hits(&hits)?);
    info!("BLASTn results after best hits: {} rows", best.nrows());
    Ok(best)
}

/// Best match of every read according to the built-in aligner, in the
/// columns BLAST would give ([`COLUMNS`]).
///
/// The whole database sequence (allele plus recorded surroundings) is
/// aligned inside the read, so `qseq` reaches from its first to its last
/// base unless the read ends before.
/// The best matches of a portion of the reads, as a table with the
/// columns of a BLAST search. `hits` are the matches of all reads; the
/// portion starts at read number `first`.
fn builtin_best_hits(
    reads: &Frame,
    first: usize,
    hits: &Hits,
    database: &Database,
) -> Result<Frame> {
    let names = text_cells(reads, "name")?;
    let sequences = text_cells(reads, "genomic_sequence")?;
    let database_length: usize = database.subjects().iter().map(|s| s.sequence.len()).sum();
    let matched: Vec<(usize, &Hit)> = (0..reads.nrows())
        .filter_map(|read| hits.get(first + read).map(|hit| (read, hit)))
        .collect();
    let subject = |hit: &Hit| database.subject(hit.subject);
    let ints = |value: &dyn Fn(usize, &Hit) -> usize| {
        Column::from_ints(matched.iter().map(|&(read, hit)| value(read, hit) as i64))
    };
    let floats = |value: &dyn Fn(usize, &Hit) -> f64| {
        Column::from_floats(matched.iter().map(|&(read, hit)| value(read, hit)))
    };
    let read_coverage = |_: usize, hit: &Hit| {
        let (start, end) = hit.read_range();
        (100.0 * (end - start) as f64 / hit.read_length as f64).round()
    };
    Frame::from_columns([
        (
            "qseqid",
            Column::from_strings(matched.iter().map(|&(read, _)| names[read].as_str())),
        ),
        (
            "sseqid",
            Column::from_strings(matched.iter().map(|&(_, hit)| subject(hit).name.as_str())),
        ),
        ("pident", floats(&|_, hit| 100.0 * hit.identity())),
        ("nident", ints(&|_, hit| hit.path.matches())),
        ("length", ints(&|_, hit| hit.path.columns())),
        ("mismatch", ints(&|_, hit| hit.path.mismatches())),
        ("gapopen", ints(&|_, hit| hit.path.gap_openings())),
        ("qcovs", floats(&read_coverage)),
        ("qcovhsp", floats(&read_coverage)),
        ("qstart", ints(&|_, hit| hit.read_range().0 + 1)),
        ("qend", ints(&|_, hit| hit.read_range().1)),
        // On the other strand BLAST counts the subject positions downwards.
        (
            "sstart",
            ints(&|_, hit| {
                if hit.minus_strand {
                    hit.path.subject_end
                } else {
                    hit.path.subject_start + 1
                }
            }),
        ),
        (
            "send",
            ints(&|_, hit| {
                if hit.minus_strand {
                    hit.path.subject_start + 1
                } else {
                    hit.path.subject_end
                }
            }),
        ),
        ("qlen", ints(&|_, hit| hit.read_length)),
        ("slen", ints(&|_, hit| subject(hit).sequence.len())),
        (
            "evalue",
            floats(&|_, hit| e_value(hit.path.score, hit.read_length, database_length)),
        ),
        ("bitscore", floats(&|_, hit| bit_score(hit.path.score))),
        (
            "sstrand",
            Column::from_strings(matched.iter().map(|&(_, hit)| {
                if hit.minus_strand {
                    "minus"
                } else {
                    "plus"
                }
            })),
        ),
        (
            "qseq",
            Column::from_strings(
                matched
                    .iter()
                    .map(|&(read, hit)| hit.gapped_read(&sequences[read])),
            ),
        ),
    ])
}

/// How many reads are assigned at a time. What a read needs while it is
/// assigned (its match, its segment in several forms) is many times its
/// size; of a portion only the groups of identical segments stay.
const PORTION: usize = 100_000;

/// Reads of a portion with the same values in these columns are one
/// group: the same part of a read, matched to the same sequence of the
/// search database.
const GROUPED_BY: [&str; 4] = ["well", "case", "sseqid", "qseq"];

/// Groups with the same values in these columns are one row of the
/// result: one sequence with its flanks in one donor.
const ONE_ROW: [&str; 3] = ["well", "case", "qseq"];

/// The reads of a portion that were assigned and passed the filters.
struct Assigned {
    /// One row per read: the columns of [`GROUPED_BY`].
    rows: Frame,
    /// The row of every read in the portion.
    read_rows: Vec<usize>,
    /// Reads left after the edge filter, the coverage filter and the
    /// matches that chance could give.
    kept: [usize; 3],
}

/// Join the best hits of a portion with its reads, orient the segments
/// like their alleles and apply the filters on single reads.
fn assigned_reads(
    reads: &Frame,
    best: &Frame,
    layout: &WorkLayout,
    settings: &AssignSettings,
) -> Result<Assigned> {
    // Attach read information.
    let read_row: HashMap<String, usize> = text_cells(reads, "name")?
        .into_iter()
        .enumerate()
        .map(|(row, name)| (name, row))
        .collect();
    let rows: Vec<usize> = text_cells(best, "qseqid")?
        .iter()
        .map(|id| {
            read_row.get(id).copied().ok_or_else(|| {
                Error::invalid(format!(
                    "Hit for unknown read '{id}'; stale cache? Re-run with --ignore-cache"
                ))
            })
        })
        .collect::<Result<_>>()?;
    let sequences = text_cells(reads, "genomic_sequence")?;
    let whole = |column: &str| -> Result<Vec<usize>> {
        Ok(numbers(best, column)?
            .into_iter()
            .map(|v| v.max(0.0) as usize)
            .collect())
    };

    // Orient every matched part like its allele; edge filter.
    let strands = text_cells(best, "sstrand")?;
    let (first_base, last_base) = (whole("qstart")?, whole("qend")?);
    let oriented: Vec<(String, i64, i64)> = (0..best.nrows())
        .map(|hit| {
            let start = first_base[hit].saturating_sub(1);
            oriented_segment(&sequences[rows[hit]], start, last_base[hit], strands[hit] == "minus")
                .ok_or_else(|| {
                    Error::invalid(
                        "A match names a part of a read that the read does not have, or the read holds a letter that is no base; stale cache? Re-run with --ignore-cache",
                    )
                })
        })
        .collect::<Result<_>>()?;
    let mut keep: Vec<bool> = oriented
        .iter()
        .map(|(_, five, three)| *five >= settings.min_edge && *three >= settings.min_edge)
        .collect();
    let count = |keep: &[bool]| keep.iter().filter(|k| **k).count();
    let mut counts = [count(&keep), 0, 0];

    // Subject coverage filter.
    let length = numbers(best, "length")?;
    let subject_length = numbers(best, "slen")?;
    for (row, flag) in keep.iter_mut().enumerate() {
        *flag &= length[row] / subject_length[row] >= settings.min_subject_coverage;
    }
    counts[1] = count(&keep);

    // A match that chance alone could give is no match: so many bases of
    // the allele and its flanks, with so many differences, lie somewhere
    // in a read whatever the read is.
    let identical = numbers(best, "nident")?;
    let (subject_first, subject_last) = (whole("sstart")?, whole("send")?);
    let mut limits = ChanceLimits::default();
    for (row, flag) in keep.iter_mut().enumerate() {
        let span = subject_first[row].abs_diff(subject_last[row]) + 1;
        let differences = (length[row] - identical[row]).max(0.0) as usize;
        *flag &= limits.of(span).is_some_and(|limit| differences <= limit);
    }
    counts[2] = count(&keep);

    let kept_rows: Vec<usize> = (0..best.nrows()).filter(|&r| keep[r]).collect();
    let read_rows: Vec<usize> = kept_rows.iter().map(|&r| rows[r]).collect();
    let assigned = Frame::from_columns([
        ("well", reads.column("well")?.take(&read_rows)),
        ("case", reads.column("case")?.take(&read_rows)),
        ("sseqid", best.column("sseqid")?.take(&kept_rows)),
        (
            "qseq",
            Column::from_strings(kept_rows.iter().map(|&r| oriented[r].0.as_str())),
        ),
        // The base of the database sequence at which the match starts
        // (0: its first), whichever strand the read is of.
        (
            MATCHED_FROM,
            Column::from_ints(
                kept_rows
                    .iter()
                    .map(|&r| subject_first[r].min(subject_last[r]).saturating_sub(1) as i64),
            ),
        ),
    ])?;
    if settings.verbose {
        // Diagnostic table: best hits joined with their reads.
        let mut detail = best.take(&kept_rows);
        detail.set_column("qseq", assigned.column("qseq")?.clone())?;
        for name in reads.names().iter().filter(|n| n.as_str() != "name") {
            detail.set_column(name, reads.column(name)?.take(&read_rows))?;
        }
        detail.set_column(
            "five_prime_edge",
            Column::from_ints(kept_rows.iter().map(|&r| oriented[r].1)),
        )?;
        detail.set_column(
            "three_prime_edge",
            Column::from_ints(kept_rows.iter().map(|&r| oriented[r].2)),
        )?;
        detail.set_column(
            "scov",
            Column::from_floats(kept_rows.iter().map(|&r| length[r] / subject_length[r])),
        )?;
        write_table(
            &layout.run_dir.join("assigned-reads.tsv"),
            &detail,
            WriteOptions::tsv(),
        )?;
    }

    Ok(Assigned {
        rows: assigned,
        read_rows,
        kept: counts,
    })
}

/// Group the assigned reads of a portion by identical segment: one row
/// per group with its number of reads (`full_count`), and for every
/// group the expected errors of its reads, in the order of the reads.
fn groups_of(
    expected_errors: Option<&[Option<f64>]>,
    assigned: Assigned,
) -> Result<(Frame, Vec<Vec<Option<f64>>>)> {
    let groups = assigned.rows.group_by(&GROUPED_BY)?;
    let errors: Vec<Vec<Option<f64>>> = groups
        .iter()
        .map(|rows| {
            rows.iter()
                .map(|&row| expected_errors.and_then(|e| e[assigned.read_rows[row]]))
                .collect()
        })
        .collect();
    let sizes: Vec<i64> = groups.iter().map(|rows| rows.len() as i64).collect();
    let mut table = assigned.rows.take(&groups.first_rows());
    table.push_column("full_count", Column::from_ints(sizes))?;
    Ok((table, errors))
}

/// The groups of identical segments, as they are gathered portion by
/// portion.
#[derive(Default)]
struct Gathered {
    /// Reads left after the edge filter, the coverage filter and the
    /// matches that chance could give.
    kept: [usize; 3],
    groups: Vec<Frame>,
    /// The expected errors of the reads of every group, over all portions.
    errors: Vec<Vec<Option<f64>>>,
}

impl Gathered {
    fn add(&mut self, expected_errors: Option<&[Option<f64>]>, assigned: Assigned) -> Result<()> {
        for (total, here) in self.kept.iter_mut().zip(assigned.kept) {
            *total += here;
        }
        let (groups, errors) = groups_of(expected_errors, assigned)?;
        self.groups.push(groups);
        self.errors.extend(errors);
        Ok(())
    }
}

fn search_settings(min_identity: f64, settings: &AssignSettings) -> Settings {
    Settings {
        min_identity,
        min_coverage: settings.min_subject_coverage,
        ..Settings::default()
    }
}

fn say_what_is_aligned(reads: usize, database: &Database, min_identity: f64) {
    info!(
        "Built-in aligner: {} reads against {} sequences ({} groups of nearly equal sequences); a read may differ from its allele in up to {:.0}% of the bases",
        with_thousands(reads),
        with_thousands(database.subjects().len()),
        with_thousands(database.groups()),
        100.0 * (1.0 - min_identity)
    );
}

fn say_what_matched(matched: usize, reads: usize, distinct: usize) -> Result<()> {
    info!(
        "Built-in aligner: {} of {} reads matched ({} distinct read sequences)",
        with_thousands(matched),
        with_thousands(reads),
        with_thousands(distinct)
    );
    if matched == 0 {
        return Err(Error::invalid(
            "no read resembles an allele of the database. Check that the reads and the database belong together (gene type, species)",
        ));
    }
    Ok(())
}

/// Assign the reads of a table held in memory.
fn gather_from_table(
    input_tsv: &Path,
    all_reads: &Frame,
    database_fasta: &Path,
    layout: &WorkLayout,
    settings: &AssignSettings,
) -> Result<Gathered> {
    info!(
        "Read {} rows from {} before assignment",
        all_reads.nrows(),
        input_tsv.display()
    );
    // The reads are copied only when some share a name.
    let first_of_name = all_reads.unique_rows(&["name"])?;
    let without_repeats;
    let reads: &Frame = if first_of_name.len() == all_reads.nrows() {
        all_reads
    } else {
        without_repeats = all_reads.take(&first_of_name);
        &without_repeats
    };
    drop(first_of_name);
    info!("Unique reads: {}", reads.nrows());
    if reads.nrows() != all_reads.nrows() {
        warn!("Duplicated names found in input. Using unique ones but this is likely user error!");
    }

    let expected_errors = expected_errors_of_reads(reads);
    let mut gathered = Gathered::default();
    match &settings.aligner {
        Aligner::Blast { args } => {
            let best = blast_best_hits(input_tsv, reads, database_fasta, layout, args, settings)?;
            let assigned = assigned_reads(reads, &best, layout, settings)?;
            gathered.add(expected_errors.as_deref(), assigned)?;
        }
        Aligner::Builtin { min_identity } => {
            let database = load_database(database_fasta)?;
            say_what_is_aligned(reads.nrows(), &database, *min_identity);
            // All reads are aligned in one go, so that equal reads are
            // aligned once wherever they stand; their sequences are read
            // where they are, not copied.
            let copied;
            let texts: Vec<&str> = match reads.strs("genomic_sequence") {
                Ok(cells) => cells.iter().map(|c| c.as_deref().unwrap_or("")).collect(),
                Err(_) => {
                    copied = text_cells(reads, "genomic_sequence")?;
                    copied.iter().map(String::as_str).collect()
                }
            };
            let hits = database.search(&texts, &search_settings(*min_identity, settings));
            drop(texts);
            say_what_matched(hits.matched(), hits.len(), hits.distinct())?;
            // Of the reads only the groups of identical segments are
            // kept, so they are worked through in portions: what one
            // portion needs while it is assigned is given back before the
            // next. The tables written for troubleshooting hold every read.
            let portion = if settings.verbose {
                reads.nrows().max(1)
            } else {
                PORTION
            };
            let mut from = 0;
            loop {
                let to = (from + portion).min(reads.nrows());
                let rows: Vec<usize> = (from..to).collect();
                let part = reads.take(&rows);
                let best = builtin_best_hits(&part, from, &hits, &database)?;
                let assigned = assigned_reads(&part, &best, layout, settings)?;
                gathered.add(expected_errors.as_ref().map(|all| &all[from..to]), assigned)?;
                from = to;
                if from >= reads.nrows() {
                    break;
                }
            }
        }
    }
    Ok(gathered)
}

/// Assign the reads of a table that stays in its file: every portion is
/// read, aligned and sorted into groups, and let go of.
fn gather_from_file(
    input_tsv: &Path,
    reads: &ReadIndex,
    database_fasta: &Path,
    layout: &WorkLayout,
    settings: &AssignSettings,
    min_identity: f64,
) -> Result<Gathered> {
    info!(
        "Read {} rows from {} before assignment",
        reads.len(),
        input_tsv.display()
    );
    info!("Unique reads: {}", reads.len());
    let database = load_database(database_fasta)?;
    say_what_is_aligned(reads.len(), &database, min_identity);
    let search = search_settings(min_identity, settings);
    let progress = Progress::new("Aligning", "Aligned", "reads", reads.len());
    let mut known = Remembered::default();
    let mut matched = 0usize;
    let mut gathered = Gathered::default();
    reads.for_each_portion(|portion| {
        let texts: Vec<&str> = portion
            .reads
            .strs("genomic_sequence")?
            .iter()
            .map(|c| c.as_deref().unwrap_or(""))
            .collect();
        let hits = database.search_portion(&texts, &search, &progress, &mut known);
        drop(texts);
        matched += hits.matched();
        let best = builtin_best_hits(&portion.reads, 0, &hits, &database)?;
        drop(hits);
        let assigned = assigned_reads(&portion.reads, &best, layout, settings)?;
        gathered.add(portion.expected_errors, assigned)
    })?;
    progress.finish();
    say_what_matched(matched, reads.len(), known.distinct())?;
    Ok(gathered)
}

/// Match every read to a sequence of the search database (with the
/// built-in aligner or BLAST) and group the parts that matched.
///
/// Returns one row per part and donor, with the columns `well`, `case`,
/// `sseqid` (the sequence of the search database most of its reads were
/// matched to, the first by name among equals), `qseq` (the part, written
/// like the allele), [`MATCHED_FROM`] (where in that sequence the match
/// starts) and `full_count` (its reads), and how well its reads were
/// read if the table says. Sorted by well, case and part.
pub fn blast_discover(
    input_tsv: &Path,
    plate: &Plate,
    database_fasta: &Path,
    layout: &WorkLayout,
    settings: &AssignSettings,
) -> Result<Frame> {
    layout.create_directories()?;
    let Gathered {
        kept,
        groups: groups_of_portions,
        errors: errors_of_groups,
    } = match (plate, &settings.aligner) {
        (Plate::Portions(reads), Aligner::Builtin { min_identity }) if !settings.verbose => {
            gather_from_file(
                input_tsv,
                reads,
                database_fasta,
                layout,
                settings,
                *min_identity,
            )?
        }
        (Plate::Whole(reads), _) => {
            gather_from_table(input_tsv, reads, database_fasta, layout, settings)?
        }
        (Plate::Portions(_), _) => {
            let reads = read_tsv(input_tsv)?;
            gather_from_table(input_tsv, &reads, database_fasta, layout, settings)?
        }
    };
    info!(
        "After filtering edge >= {}: {} rows",
        settings.min_edge, kept[0]
    );
    info!(
        "After filtering scov >= {}: {} rows",
        crate::frame::format_float(settings.min_subject_coverage),
        kept[1]
    );
    info!(
        "After leaving out matches that chance alone could give: {} rows",
        kept[2]
    );

    let stacked = Frame::vcat(groups_of_portions)?;
    let clusters = one_row_per_part(&stacked, errors_of_groups)?;
    info!("Clusters after grouping: {} rows", clusters.nrows());
    if settings.verbose {
        write_table(
            &layout.run_dir.join("groups.tsv"),
            &clusters,
            WriteOptions::tsv(),
        )?;
    }
    Ok(clusters)
}

/// Put the groups of the portions together: a part of a read found in
/// several portions, or matched to several sequences of the search
/// database, is one row. `errors` holds the expected errors of the reads
/// of every group.
fn one_row_per_part(stacked: &Frame, errors: Vec<Vec<Option<f64>>>) -> Result<Frame> {
    let counted: Vec<i64> = stacked
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let subjects = text_cells(stacked, "sseqid")?;
    let rows_of = stacked.group_by(&ONE_ROW)?;
    let mut sizes: Vec<i64> = Vec::new();
    let mut representatives: Vec<usize> = Vec::new();
    // How well the reads of every row were read, if the table says.
    let mut read_errors = ReadErrors::default();
    for (cluster, rows) in rows_of.iter().enumerate() {
        let mut reads_of: HashMap<&str, i64> = HashMap::new();
        for &row in rows {
            *reads_of.entry(subjects[row].as_str()).or_default() += counted[row];
            for &value in &errors[row] {
                read_errors.add(cluster, value);
            }
        }
        let (&subject, _) = reads_of
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .expect("groups are non-empty");
        // The row that stands for the group: one matched to that sequence.
        let representative = rows
            .iter()
            .copied()
            .find(|&row| subjects[row] == subject)
            .expect("the sequence was taken from these rows");
        representatives.push(representative);
        sizes.push(rows.iter().map(|&row| counted[row]).sum());
    }
    drop(errors);
    let mut clusters = stacked.take(&representatives);
    clusters.set_column("full_count", Column::from_ints(sizes))?;
    read_errors.push_columns(&mut clusters)?;
    clusters.sorted_asc(&ONE_ROW)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_matched_part_is_written_like_its_allele() {
        // The read carries the reverse complement of the allele GATTACA.
        let read = "CCCTGTAATCA";
        assert_eq!(
            oriented_segment(read, 3, 10, true),
            Some(("GATTACA".to_string(), 1, 3))
        );
        assert_eq!(
            oriented_segment(read, 3, 10, false),
            Some(("TGTAATC".to_string(), 3, 1))
        );
        // A part the read does not have.
        assert_eq!(oriented_segment(read, 3, 12, false), None);
        // The edges are those of the place that matched, also when the
        // same bases stand in the read a second time.
        let twice = "GATTACAGATTACA";
        assert_eq!(
            oriented_segment(twice, 7, 14, false),
            Some(("GATTACA".to_string(), 7, 0))
        );
    }

    #[test]
    fn a_part_matched_to_several_sequences_is_one_row() {
        let stacked = Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1, 2])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D1", "D2"])),
            (
                "sseqid",
                Column::from_strings(["B*01.f1", "A*01.f1", "A*01.f1", "A*01.f2", "B*01.f1"]),
            ),
            (
                "qseq",
                Column::from_strings(["ACGT", "ACGT", "TTTT", "ACGT", "ACGT"]),
            ),
            (MATCHED_FROM, Column::from_ints([7, 2, 0, 4, 7])),
            ("full_count", Column::from_ints([3, 3, 5, 1, 4])),
        ])
        .unwrap();
        let errors = vec![vec![]; 5];
        let rows = one_row_per_part(&stacked, errors).unwrap();
        let cell = |column: &str| -> Vec<String> { text_cells(&rows, column).unwrap() };
        assert_eq!(cell("qseq"), ["ACGT", "TTTT", "ACGT"]);
        // Three reads were matched to B*01.f1 and three to A*01.f1: the
        // sequence with most reads, and of equals the first by name.
        assert_eq!(cell("sseqid"), ["A*01.f1", "A*01.f1", "B*01.f1"]);
        assert_eq!(
            rows.ints("full_count").unwrap(),
            [Some(7), Some(5), Some(4)]
        );
        // Where the match starts goes with the sequence it was matched to.
        assert_eq!(
            rows.ints(MATCHED_FROM).unwrap(),
            [Some(2), Some(0), Some(7)]
        );
    }
}
