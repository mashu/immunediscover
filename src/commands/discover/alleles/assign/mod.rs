//! Matching the reads to the alleles and grouping what matched.
//!
//! Every read is matched to the sequence of the search database it is
//! nearest to: an allele between its flanks
//! ([`super::flanks`]). The part of the read that matched, written like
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

pub mod blast;
pub mod groups;
pub mod matches;
pub mod places;

use std::collections::HashMap;
use std::path::Path;

use self::blast::blast_best_hits;
use self::groups::{groups_of, one_row_per_part};
use self::matches::{assigned_reads, Assigned};
use self::places::{builtin_best_hits, every_place};
use super::messages::{
    numbered, say_what_is_aligned, say_what_matched, say_what_the_filters_leave,
};
use super::plate::{Plate, ReadIndex};
use super::workdir::WorkLayout;

use crate::align::search::{Remembered, Settings};
use crate::columns::read_quality::expected_errors_of_reads;
use crate::commands::search::nearest::load_work_database;
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::info;
use crate::io::tsv::{write_work_table, WriteOptions};
use crate::logging::Progress;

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
    pub min_coverage: f64,
    /// Also write intermediate tables into the run directory.
    pub write_unfiltered: bool,
    /// Ignore a cached BLAST result.
    pub ignore_cache: bool,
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

/// The identity the built-in aligner asks for unless told otherwise. Low
/// on purpose: no read that resembles an allele is given up; the
/// thresholds of the later steps decide what is reported.
pub const DEFAULT_BUILTIN_IDENTITY: f64 = 0.7;

/// How many reads are assigned at a time. What a read needs while it is
/// assigned (its match, its segment in several forms) is many times its
/// size; of a portion only the groups of identical segments stay.
const PORTION: usize = 100_000;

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
        min_coverage: settings.min_coverage,
        ..Settings::default()
    }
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
            let portion = if settings.write_unfiltered {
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

/// Match every read to a sequence of the search database (with the
/// built-in aligner or BLAST) and group the parts that matched.
///
/// Returns one row per part and donor, with the columns `well`, `case`,
/// `sseqid` (the sequence of the search database most of its reads were
/// matched to, the first by name among equals), `qseq` (the part, written
/// like the allele), [`MATCHED_FROM`] (where in that sequence the match
/// starts) and `full_count` (its reads), and how well its reads were
/// read if the table says. Sorted by well, case and part.
pub fn match_and_group(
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
        (Plate::Portions(reads), Aligner::Builtin { min_identity })
            if !settings.write_unfiltered =>
        {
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
        "The matched reads are {}: one for every sequence with its flanks in a donor",
        numbered(clusters.nrows(), "row", "rows")
    );
    if settings.write_unfiltered {
        write_work_table(
            &layout.run_dir.join("groups.tsv"),
            &clusters,
            WriteOptions::tsv(),
        )?;
    }
    Ok(clusters)
}
