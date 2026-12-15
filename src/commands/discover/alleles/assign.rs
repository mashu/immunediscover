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
use super::workdir::{content_of, Fingerprint, WorkLayout};
use super::{numbered, MATCHED_FROM};
use rayon::prelude::*;

use crate::align::chance::{chance_limit, ChanceLimits};
use crate::align::search::{Database, Hit, Hits, Remembered, Scratch as SearchScratch, Settings};
use crate::columns::read_quality::{expected_errors_of_reads, ReadErrors};
use crate::commands::search::nearest::{bit_score, e_value, load_work_database};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress;
use crate::io::tsv::{read_work_table, write_work_table, ReadOptions, WriteOptions};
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
    /// The fewest bases a read must have between the allele and each of
    /// its ends (`--min-edge`), counted along the flanks ([`Edges`]).
    pub min_edge: i64,
    /// Of every sequence of the search database, by name: the bases of
    /// its flanks before and after the allele.
    pub flanks: HashMap<String, (usize, usize)>,
    /// Minimum alignment length relative to the subject length.
    pub min_subject_coverage: f64,
    /// Also write intermediate tables into the run directory.
    pub verbose: bool,
    /// Ignore a cached BLAST result.
    pub overwrite: bool,
}

fn text_cells(frame: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(frame.column(column)?.iter().map(|v| v.text()).collect())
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
    let mut out = compress::create_work_file(path, false)?;
    for row in 0..unique.nrows() {
        let cell = |column: &str| -> Result<String> { Ok(unique.value(row, column)?.text()) };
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

/// The rows of the hits that count, queries in group order: of every
/// read the best hit, then the best of those that lie at another place
/// of the read, and so on (a read can hold more than one gene, and each
/// place counts, as with the built-in aligner, [`every_place`]). Two
/// hits lie at one place when they share a base of the read. "Best" is
/// the highest (pident, qcovhsp, qcovs, bitscore), the first hit among
/// equals.
fn best_hits(hits: &Frame) -> Result<Vec<usize>> {
    let keys = [
        numbers(hits, "pident")?,
        numbers(hits, "qcovhsp")?,
        numbers(hits, "qcovs")?,
        numbers(hits, "bitscore")?,
    ];
    let order = |a: usize, b: usize| {
        keys.iter()
            .map(|k| k[b].total_cmp(&k[a]))
            .find(|o| o.is_ne())
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    // The bases of the read a hit covers.
    let (first, last) = (numbers(hits, "qstart")?, numbers(hits, "qend")?);
    let range = |row: usize| {
        let (a, b) = (first[row], last[row]);
        (a.min(b), a.max(b))
    };
    let mut chosen = Vec::new();
    for rows in hits.group_by(&["qseqid"])?.iter() {
        let mut ranked = rows.to_vec();
        // Stable: of equally good hits the first stays first.
        ranked.sort_by(|&a, &b| order(a, b));
        let mut taken: Vec<(f64, f64)> = Vec::new();
        for row in ranked {
            let (from, to) = range(row);
            if taken.iter().all(|&(a, b)| to < a || from > b) {
                taken.push((from, to));
                chosen.push(row);
            }
        }
    }
    Ok(chosen)
}

/// The part of a read that matched, written like its allele, and the
/// number of read bases on the allele's 5' and 3' side of it.
///
/// `start` and `end` are the first base of the part in the read (0 for
/// the first base of the read) and the base after its last. For a match
/// on the other strand the part is reverse-complemented and the two
/// sides swap. `None` if the read has no such part. (A read holds
/// nothing but bases and N, which every one has a complement: reads with
/// other letters are left out when the reads are read, [`super::plate`].)
fn oriented_segment(
    read: &str,
    start: usize,
    end: usize,
    minus_strand: bool,
) -> Option<(String, usize, usize)> {
    let segment = read.get(start..end)?;
    let (before, after) = (start, read.len() - end);
    if minus_strand {
        return Some((reverse_complement(segment)?, after, before));
    }
    Some((segment.to_string(), before, after))
}

/// How many bases of a read lie beyond each end of its allele: what
/// `--min-edge` asks of a read.
///
/// They are counted along the flanks: the bases of the flank that the
/// matched part of the read covers, and the bases of the read outside
/// the matched part. An end of the allele that the matched part does not
/// reach has none: the read does not hold the allele whole there, so no
/// base lies between the two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Edges {
    /// On the side of the first base of the allele.
    five: usize,
    /// On the side of its last base.
    three: usize,
}

impl Edges {
    /// `outside`: the bases of the read before and after the matched
    /// part, written like the allele. `matched`: the bases of the
    /// sequence of the search database that the match covers (from its
    /// first, counted from 0, to the one after its last). `flanks`: the
    /// bases of that sequence before and after the allele, `length` its
    /// bases in all.
    fn of(
        outside: (usize, usize),
        matched: (usize, usize),
        flanks: (usize, usize),
        length: usize,
    ) -> Edges {
        let ((from, to), (before, after)) = (matched, flanks);
        let allele_end = length.saturating_sub(after);
        Edges {
            five: if from <= before {
                outside.0 + (before - from)
            } else {
                0
            },
            three: if to >= allele_end {
                outside.1 + (to - allele_end)
            } else {
                0
            },
        }
    }

    /// Whether both are at least `least`.
    fn reach(self, least: i64) -> bool {
        let least = usize::try_from(least).unwrap_or(0);
        self.five >= least && self.three >= least
    }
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
        content_of(input_tsv)?,
        content_of(database_fasta)?,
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

    let hits = read_work_table(&layout.hits, &ReadOptions::tsv().header(&COLUMNS))?;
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

/// A match of a stretch of a read: the read (its number in the portion),
/// where the stretch begins in the read as it is written, and the match
/// of the stretch.
struct Placed {
    read: usize,
    offset: usize,
    hit: Hit,
}

impl Placed {
    /// The bases of the read the match covers, as the read is written.
    fn range(&self) -> (usize, usize) {
        let (start, end) = self.hit.read_range();
        (self.offset + start, self.offset + end)
    }
}

/// Every place of the reads of a portion that holds a sequence of the
/// search database. `hits` are the best matches of the whole reads (of
/// all reads; the portion starts at read number `first`).
///
/// A read can hold more than one gene, at different places: one molecule
/// that reaches from one gene to the next. Each place counts, as in
/// `search exact`. Beside the best match of a read, the stretches of the
/// read before and after it are searched in their turn, and so on, until
/// a stretch holds no match or is too short to hold one that chance
/// could not give. Equal stretches are searched once.
fn every_place(
    texts: &[&str],
    first: usize,
    hits: &Hits,
    database: &Database,
    settings: &Settings,
) -> Vec<Placed> {
    let mut placed: Vec<Placed> = Vec::new();
    // (read, offset, stretch) still to be searched.
    let mut rest: Vec<(usize, usize, &str)> = Vec::new();
    // Note a match, and the stretches beside it that are to be searched.
    fn beside<'a>(
        (read, offset, stretch): (usize, usize, &'a str),
        hit: &Hit,
        rest: &mut Vec<(usize, usize, &'a str)>,
        placed: &mut Vec<Placed>,
    ) {
        let (start, end) = hit.read_range();
        for (at, part) in [(offset, &stretch[..start]), (offset + end, &stretch[end..])] {
            if chance_limit(part.len()).is_some() {
                rest.push((read, at, part));
            }
        }
        placed.push(Placed {
            read,
            offset,
            hit: hit.clone(),
        });
    }
    for (read, text) in texts.iter().enumerate() {
        if let Some(hit) = hits.get(first + read) {
            beside((read, 0, text), hit, &mut rest, &mut placed);
        }
    }
    while !rest.is_empty() {
        let mut distinct: Vec<&str> = rest.iter().map(|&(_, _, stretch)| stretch).collect();
        distinct.sort_unstable();
        distinct.dedup();
        let found: HashMap<&str, Hit> = distinct
            .par_iter()
            .map_init(SearchScratch::default, |scratch, &stretch| {
                database
                    .best_hit(stretch, settings, scratch)
                    .map(|hit| (stretch, hit))
            })
            .flatten()
            .collect();
        let mut next = Vec::new();
        for (read, offset, stretch) in std::mem::take(&mut rest) {
            if let Some(hit) = found.get(stretch) {
                beside((read, offset, stretch), hit, &mut next, &mut placed);
            }
        }
        rest = next;
    }
    // In the order of the reads, and in a read from its first base.
    placed.sort_by_key(|place| (place.read, place.range()));
    placed
}

/// The matches of a portion of the reads, as a table with the columns of
/// a BLAST search ([`COLUMNS`]); positions in the read are those of the
/// read as it is written, whatever stretch of it was matched.
///
/// The whole database sequence (allele plus recorded surroundings) is
/// aligned inside the read, so `qseq` reaches from its first to its last
/// base unless the read ends before.
fn builtin_best_hits(reads: &Frame, placed: &[Placed], database: &Database) -> Result<Frame> {
    let names = text_cells(reads, "name")?;
    let sequences = text_cells(reads, "genomic_sequence")?;
    let database_length: usize = database.subjects().iter().map(|s| s.sequence.len()).sum();
    let subject = |hit: &Hit| database.subject(hit.subject);
    let ints = |value: &dyn Fn(&Placed) -> usize| {
        Column::from_ints(placed.iter().map(|place| value(place) as i64))
    };
    let floats = |value: &dyn Fn(&Placed) -> f64| Column::from_floats(placed.iter().map(value));
    let read_coverage = |place: &Placed| {
        let (start, end) = place.range();
        (100.0 * (end - start) as f64 / sequences[place.read].len().max(1) as f64).round()
    };
    // The stretch of the read the match was found in.
    let stretch = |place: &Placed| {
        let from = place.offset;
        &sequences[place.read][from..from + place.hit.read_length]
    };
    Frame::from_columns([
        (
            "qseqid",
            Column::from_strings(placed.iter().map(|place| names[place.read].as_str())),
        ),
        (
            "sseqid",
            Column::from_strings(placed.iter().map(|place| subject(&place.hit).name.as_str())),
        ),
        ("pident", floats(&|place| 100.0 * place.hit.identity())),
        ("nident", ints(&|place| place.hit.path.matches())),
        ("length", ints(&|place| place.hit.path.columns())),
        ("mismatch", ints(&|place| place.hit.path.mismatches())),
        ("gapopen", ints(&|place| place.hit.path.gap_openings())),
        ("qcovs", floats(&read_coverage)),
        ("qcovhsp", floats(&read_coverage)),
        ("qstart", ints(&|place| place.range().0 + 1)),
        ("qend", ints(&|place| place.range().1)),
        // On the other strand BLAST counts the subject positions downwards.
        (
            "sstart",
            ints(&|place| {
                if place.hit.minus_strand {
                    place.hit.path.subject_end
                } else {
                    place.hit.path.subject_start + 1
                }
            }),
        ),
        (
            "send",
            ints(&|place| {
                if place.hit.minus_strand {
                    place.hit.path.subject_start + 1
                } else {
                    place.hit.path.subject_end
                }
            }),
        ),
        ("qlen", ints(&|place| sequences[place.read].len())),
        ("slen", ints(&|place| subject(&place.hit).sequence.len())),
        (
            "evalue",
            floats(&|place| e_value(place.hit.path.score, place.hit.read_length, database_length)),
        ),
        ("bitscore", floats(&|place| bit_score(place.hit.path.score))),
        (
            "sstrand",
            Column::from_strings(placed.iter().map(|place| {
                if place.hit.minus_strand {
                    "minus"
                } else {
                    "plus"
                }
            })),
        ),
        (
            "qseq",
            Column::from_strings(
                placed
                    .iter()
                    .map(|place| place.hit.gapped_read(stretch(place))),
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
    /// One row per place of a read: the columns of [`GROUPED_BY`].
    rows: Frame,
    /// The row of the read of every place in the portion.
    read_rows: Vec<usize>,
    /// Places of reads that hold a sequence of the search database.
    places: usize,
    /// Of them, those left after the edge filter, the coverage filter
    /// and the matches that chance could give.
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
    // Matches that do not fit the reads come from a file of BLAST that
    // was made from other reads; the built-in aligner matches the reads
    // it is given.
    let foreign = |what: String| {
        match &settings.aligner {
        Aligner::Blast { .. } => Error::invalid(format!(
            "{what}: the matches in {} were not made from these reads. Run again with --ignore-cache to search anew",
            layout.hits.display()
        )),
        Aligner::Builtin { .. } => Error::invalid(format!(
            "{what}: the matches of the built-in aligner do not fit the reads they were made from. This is a fault of the program; please report it"
        )),
    }
    };
    // Attach read information.
    let read_row: HashMap<String, usize> = text_cells(reads, "name")?
        .into_iter()
        .enumerate()
        .map(|(row, name)| (name, row))
        .collect();
    let read_names = text_cells(best, "qseqid")?;
    let rows: Vec<usize> = read_names
        .iter()
        .map(|id| {
            read_row.get(id).copied().ok_or_else(|| {
                foreign(format!(
                    "A match names the read '{id}', which is not among the reads"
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
    let oriented: Vec<(String, usize, usize)> = (0..best.nrows())
        .map(|hit| {
            let start = first_base[hit].saturating_sub(1);
            oriented_segment(
                &sequences[rows[hit]],
                start,
                last_base[hit],
                strands[hit] == "minus",
            )
            .ok_or_else(|| {
                foreign(format!(
                    "A match names bases {}..{} of the read '{}', which has {}",
                    first_base[hit],
                    last_base[hit],
                    read_names[hit],
                    sequences[rows[hit]].len()
                ))
            })
        })
        .collect::<Result<_>>()?;
    let (subject_first, subject_last) = (whole("sstart")?, whole("send")?);
    let subject_length = numbers(best, "slen")?;
    let subjects = text_cells(best, "sseqid")?;
    let edges: Vec<Edges> = (0..best.nrows())
        .map(|hit| {
            let flanks = settings
                .flanks
                .get(&subjects[hit])
                .copied()
                .ok_or_else(|| {
                    foreign(format!(
                        "A match names '{}', which is not a sequence of the search database",
                        subjects[hit]
                    ))
                })?;
            // The bases of the database sequence the match covers,
            // whichever strand the read is of.
            let matched = (
                subject_first[hit].min(subject_last[hit]).saturating_sub(1),
                subject_first[hit].max(subject_last[hit]),
            );
            let (_, five, three) = &oriented[hit];
            Ok(Edges::of(
                (*five, *three),
                matched,
                flanks,
                subject_length[hit].max(0.0) as usize,
            ))
        })
        .collect::<Result<_>>()?;
    let mut keep: Vec<bool> = edges
        .iter()
        .map(|edges| edges.reach(settings.min_edge))
        .collect();
    let count = |keep: &[bool]| keep.iter().filter(|k| **k).count();
    let mut counts = [count(&keep), 0, 0];

    // Subject coverage filter.
    let length = numbers(best, "length")?;
    for (row, flag) in keep.iter_mut().enumerate() {
        *flag &= length[row] / subject_length[row] >= settings.min_subject_coverage;
    }
    counts[1] = count(&keep);

    // A match that chance alone could give is no match: so many bases of
    // the allele and its flanks, with so many differences, lie somewhere
    // in a read whatever the read is.
    let identical = numbers(best, "nident")?;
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
            Column::from_ints(kept_rows.iter().map(|&r| edges[r].five as i64)),
        )?;
        detail.set_column(
            "three_prime_edge",
            Column::from_ints(kept_rows.iter().map(|&r| edges[r].three as i64)),
        )?;
        detail.set_column(
            "scov",
            Column::from_floats(kept_rows.iter().map(|&r| length[r] / subject_length[r])),
        )?;
        write_work_table(
            &layout.run_dir.join("assigned-reads.tsv"),
            &detail,
            WriteOptions::tsv(),
        )?;
    }

    Ok(Assigned {
        rows: assigned,
        read_rows,
        places: best.nrows(),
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
    /// Places of reads that hold a sequence of the search database.
    places: usize,
    /// Of them, those left after the edge filter, the coverage filter
    /// and the matches that chance could give.
    kept: [usize; 3],
    groups: Vec<Frame>,
    /// The expected errors of the reads of every group, over all portions.
    errors: Vec<Vec<Option<f64>>>,
}

impl Gathered {
    fn add(&mut self, expected_errors: Option<&[Option<f64>]>, assigned: Assigned) -> Result<()> {
        self.places += assigned.places;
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
        "Built-in aligner: {} of {} matched ({})",
        with_thousands(matched),
        numbered(reads, "read", "reads"),
        numbered(
            distinct,
            "distinct read sequence",
            "distinct read sequences"
        )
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
    reads: &Frame,
    database_fasta: &Path,
    layout: &WorkLayout,
    settings: &AssignSettings,
) -> Result<Gathered> {
    // Every row is a read of its own: rows that repeat a name were left
    // out when the table was read (`Plate::whole`).
    info!(
        "Read {} from {} before assignment",
        numbered(reads.nrows(), "read", "reads"),
        input_tsv.display()
    );

    let expected_errors = expected_errors_of_reads(reads);
    let mut gathered = Gathered::default();
    match &settings.aligner {
        Aligner::Blast { args } => {
            let best = blast_best_hits(input_tsv, reads, database_fasta, layout, args, settings)?;
            let assigned = assigned_reads(reads, &best, layout, settings)?;
            gathered.add(expected_errors.as_deref(), assigned)?;
        }
        Aligner::Builtin { min_identity } => {
            let database = load_work_database(database_fasta)?;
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
            let search = search_settings(*min_identity, settings);
            let hits = database.search(&texts, &search);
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
                let placed = every_place(&texts[from..to], from, &hits, &database, &search);
                let best = builtin_best_hits(&part, &placed, &database)?;
                drop(placed);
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
        "Read {} from {} before assignment",
        numbered(reads.len(), "read", "reads"),
        input_tsv.display()
    );
    let database = load_work_database(database_fasta)?;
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
        matched += hits.matched();
        let placed = every_place(&texts, 0, &hits, &database, &search);
        drop((texts, hits));
        let best = builtin_best_hits(&portion.reads, &placed, &database)?;
        drop(placed);
        let assigned = assigned_reads(&portion.reads, &best, layout, settings)?;
        gathered.add(portion.expected_errors, assigned)
    })?;
    progress.finish();
    say_what_matched(matched, reads.len(), known.distinct())?;
    Ok(gathered)
}

/// Say what the filters on single matches leave, and, as a warning,
/// which of them leaves none: the table of the run is then empty, and
/// this is the reason.
fn say_what_the_filters_leave(places: usize, kept: [usize; 3], settings: &AssignSettings) {
    let matches = |number: usize| {
        format!(
            "{} {}",
            with_thousands(number),
            if number == 1 { "match" } else { "matches" }
        )
    };
    info!(
        "Matches with at least {} bases between the allele and each end of the read (--min-edge): {} of {}",
        settings.min_edge,
        with_thousands(kept[0]),
        matches(places)
    );
    info!(
        "Matches that cover at least {} of their sequence of the search database (--min-coverage): {}",
        crate::frame::format_float(settings.min_subject_coverage),
        with_thousands(kept[1])
    );
    info!(
        "Matches that chance alone could not give: {}",
        with_thousands(kept[2])
    );
    let edge = settings.min_edge;
    let none_left = if places > 0 && kept[0] == 0 {
        format!(
            "--min-edge {edge} leaves none of the {}: no read has {edge} bases beyond both ends of the allele it holds. A read that was cut to the gene ends where the allele ends, and has none; for such reads run with --min-edge 0",
            matches(places)
        )
    } else if kept[0] > 0 && kept[1] == 0 {
        format!(
            "--min-coverage {} leaves none of the {}: every match covers less of its allele and flanks. Lower --min-coverage, or check that the reads hold the genes of the database",
            crate::frame::format_float(settings.min_subject_coverage),
            matches(kept[0])
        )
    } else if kept[1] > 0 && kept[2] == 0 {
        format!(
            "Every one of the {} is one that chance alone could give: too few bases of an allele and its flanks, or too many differences in them. Check that the reads hold the genes of the database",
            matches(kept[1])
        )
    } else {
        return;
    };
    warn!("{none_left}");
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
        places,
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
            // The same table, held whole: names and bases as text.
            let Plate::Whole(reads) = Plate::whole(input_tsv)? else {
                unreachable!("`Plate::whole` reads the table whole")
            };
            gather_from_table(input_tsv, &reads, database_fasta, layout, settings)?
        }
    };
    say_what_the_filters_leave(places, kept, settings);

    let stacked = Frame::vcat(groups_of_portions)?;
    let clusters = one_row_per_part(&stacked, errors_of_groups)?;
    info!(
        "Clusters after grouping: {} {}",
        clusters.nrows(),
        if clusters.nrows() == 1 { "row" } else { "rows" }
    );
    if settings.verbose {
        write_work_table(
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
    fn the_edges_of_a_read_are_counted_from_its_allele() {
        // A sequence of the search database: 20 bases of flank, an allele
        // of 100 bases, 20 bases of flank (140 in all).
        let flanks = (20, 20);
        // The match covers it whole; the read has 26 bases before and 3
        // after it. Beyond the allele lie the flanks as well.
        assert_eq!(
            Edges::of((26, 3), (0, 140), flanks, 140),
            Edges {
                five: 46,
                three: 23
            }
        );
        // The match begins 5 bases into the first flank and ends 8 bases
        // into the second: the read ends there.
        assert_eq!(
            Edges::of((0, 0), (5, 128), flanks, 140),
            Edges { five: 15, three: 8 }
        );
        // A match that begins inside the allele, or ends there, does not
        // hold the allele whole at that end: no base lies beyond it,
        // whatever the read has outside the match.
        assert_eq!(
            Edges::of((7, 9), (25, 110), flanks, 140),
            Edges { five: 0, three: 0 }
        );
        // Exactly at the ends of the allele.
        assert_eq!(
            Edges::of((0, 0), (20, 120), flanks, 140),
            Edges { five: 0, three: 0 }
        );
        // Without flanks (a run that searches the alleles as they are).
        assert_eq!(
            Edges::of((12, 4), (0, 100), (0, 0), 100),
            Edges { five: 12, three: 4 }
        );
        let edges = Edges { five: 10, three: 9 };
        assert!(edges.reach(0) && edges.reach(9) && !edges.reach(10));
    }

    #[test]
    fn every_place_of_a_read_that_holds_a_sequence_counts() {
        let mut generator = 0x9e37_79b9_7f4a_7c15_u64;
        let mut random = |length: usize| -> String {
            (0..length)
                .map(|_| {
                    generator ^= generator << 13;
                    generator ^= generator >> 7;
                    generator ^= generator << 17;
                    b"ACGT"[(generator % 4) as usize] as char
                })
                .collect()
        };
        let (a, b, spacer) = (random(120), random(120), random(60));
        let database = Database::new([("A*01.f1", a.as_str()), ("B*01.f1", b.as_str())]).unwrap();
        let settings = Settings::default();
        // A read with A at base 10 and B, on the other strand, after a
        // spacer: 10 + 120 + 60 + 120 + 15 bases.
        let read = format!(
            "{}{a}{spacer}{}{}",
            random(10),
            reverse_complement(&b).unwrap(),
            random(15)
        );
        let lone = format!("{}{b}{}", random(30), random(30));
        let texts = [read.as_str(), lone.as_str()];
        let hits = database.search(&texts, &settings);
        let placed = every_place(&texts, 0, &hits, &database, &settings);
        let found: Vec<(usize, (usize, usize), &str, bool)> = placed
            .iter()
            .map(|place| {
                let name = database.subject(place.hit.subject).name.as_str();
                (place.read, place.range(), name, place.hit.minus_strand)
            })
            .collect();
        assert_eq!(
            found,
            [
                (0, (10, 130), "A*01.f1", false),
                (0, (190, 310), "B*01.f1", true),
                (1, (30, 150), "B*01.f1", false),
            ]
        );
        // As a table, the places stand where they are in the read.
        let reads = Frame::from_columns([
            ("name", Column::from_strings(["r1", "r2"])),
            ("genomic_sequence", Column::from_strings(texts)),
        ])
        .unwrap();
        let table = builtin_best_hits(&reads, &placed, &database).unwrap();
        assert_eq!(text_cells(&table, "qseqid").unwrap(), ["r1", "r1", "r2"]);
        assert_eq!(text_cells(&table, "qstart").unwrap(), ["11", "191", "31"]);
        assert_eq!(text_cells(&table, "qend").unwrap(), ["130", "310", "150"]);
        assert_eq!(text_cells(&table, "qlen").unwrap(), ["325", "325", "180"]);
        assert_eq!(text_cells(&table, "qseq").unwrap()[0], a);
    }

    #[test]
    fn of_the_blast_hits_of_a_read_the_best_at_every_place_counts() {
        let hits = Frame::from_columns([
            (
                "qseqid",
                Column::from_strings(["r1", "r1", "r1", "r1", "r2"]),
            ),
            (
                "pident",
                Column::from_floats([99.0, 100.0, 98.0, 97.0, 90.0]),
            ),
            (
                "qcovhsp",
                Column::from_floats([50.0, 50.0, 40.0, 10.0, 80.0]),
            ),
            ("qcovs", Column::from_floats([50.0, 50.0, 40.0, 10.0, 80.0])),
            (
                "bitscore",
                Column::from_floats([200.0, 210.0, 180.0, 30.0, 150.0]),
            ),
            ("qstart", Column::from_ints([11, 12, 191, 140, 5])),
            ("qend", Column::from_ints([140, 140, 310, 150, 90])),
        ])
        .unwrap();
        // r1: row 1 is the best, row 0 lies at its place, row 2 at
        // another, row 3 overlaps row 1. r2: its one hit.
        assert_eq!(best_hits(&hits).unwrap(), [1, 2, 4]);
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
