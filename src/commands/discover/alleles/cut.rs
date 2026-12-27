//! The flanks cut off every row, and what its sequence is.

use std::collections::HashMap;

use rayon::prelude::*;

use super::flanks::{self, Subject};
use super::identity::{Library, Nearest, Neighbours};
use super::params::AllelesParams;
use super::place::Places;
use super::trim::{trim, AlignmentStats, Flanked, Trimmed};
use super::CORE_START;
use crate::align::chance::ChanceLimits;
use crate::align::gotoh::Workspace;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::logging::{with_thousands, Progress};
use crate::seq::dna::only_bases;
use crate::seq::gene_of;
use crate::{info, warn};

/// How far around an allele its neighbours are looked up before the
/// sequences are identified ([`Library::neighbours`]). A sequence that
/// is further than half of this from the allele its reads were matched
/// to is compared with every allele instead.
pub(super) const WIDEST_NEIGHBOURHOOD: usize = 32;

/// What became of a row when its flanks were cut off and its sequence
/// was looked up.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Fate {
    /// It has a sequence, and that has a nearest allele.
    Found,
    /// The flanks could not be cut off.
    Untrimmed,
    /// The sequence holds a letter other than A, C, G and T.
    NoBase,
    /// The sequence is further than `--max-distance` from every allele.
    Far,
    /// The sequence is a pseudogene or nearest to one.
    Pseudogene,
}

/// Cut the flanks off every row and find out what its sequence is.
///
/// On entry `sseqid` names the sequence of the search database the reads
/// of the row were matched to. On return it names the allele the sequence
/// of the row is nearest to, and the table has `aln_qseq` (the sequence),
/// `aln_mismatch` (its differences from that allele; none where the
/// sequence has no nearest allele), `gene`, `db_length`, `corecov`,
/// `mismatch` (the differences of the matched part from the allele with
/// flanks it was matched to) and [`CORE_START`].
pub(super) fn cut_and_identify(
    clusters: &mut Frame,
    library: &Library,
    subjects: &[Subject],
    params: &AllelesParams,
) -> Result<Vec<Fate>> {
    let searched = searched_by_name(subjects, library)?;
    let cut = cut_flanks(clusters, &searched, library, params)?;
    let reads = clusters.ints("full_count")?;
    let rows = cut
        .iter()
        .zip(&reads)
        .filter_map(|((entry, trimmed, _), reads)| {
            let sequence = trimmed.as_ref()?.sequence.as_str();
            let allele = library.entries()[*entry].name.as_str();
            Some((sequence, allele, reads.unwrap_or(0)))
        });
    let places = Places::of(rows, subjects);
    let identified = identify(&cut, &places, library, params);
    let (fates, stats) = record_fates(clusters, &cut, &identified, library)?;
    report_cutting(&stats, fates.len(), subjects, library, params);
    Ok(fates)
}

/// A sequence of the search database.
struct Searched {
    /// Its allele: the number of the entry in the library.
    entry: usize,
    bases: String,
    /// Length of the flank before the allele.
    prefix: usize,
}

/// A row cut: the allele its reads were matched to (the number of the
/// entry in the library), the sequence without flanks if they could be
/// cut off, and how the cutting went.
type Cut = (usize, Option<Trimmed>, AlignmentStats);

/// The fault of files of the work folder that do not belong together.
/// What an earlier run stored is compared with what was written before it
/// is used ([`super::workdir::Stored`]), so they were changed since.
fn stale(what: String) -> Error {
    Error::invalid(format!(
        "{what}: a file of the work folder was changed during the run. Run again with --ignore-cache to make them anew"
    ))
}

/// Every sequence of the search database, by name.
fn searched_by_name<'a>(
    subjects: &'a [Subject],
    library: &Library,
) -> Result<HashMap<&'a str, Searched>> {
    let entries = library.entries();
    let number_of = library.numbers();
    subjects
        .iter()
        .map(|subject| {
            let entry = *number_of.get(subject.allele.as_str()).ok_or_else(|| {
                stale(format!(
                    "The table of flanks names the allele '{}', which is not among the known alleles",
                    subject.allele
                ))
            })?;
            let searched = Searched {
                entry,
                bases: subject.sequence(&entries[entry].sequence),
                prefix: subject.prefix.len(),
            };
            Ok((subject.name.as_str(), searched))
        })
        .collect()
}

/// The flanks cut off the matched part of every row, with those of the
/// sequence of the search database its reads were matched to.
fn cut_flanks(
    clusters: &Frame,
    searched: &HashMap<&str, Searched>,
    library: &Library,
    params: &AllelesParams,
) -> Result<Vec<Cut>> {
    let entries = library.entries();
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(clusters
            .column(name)?
            .iter()
            .map(|v| v.text().trim().to_string())
            .collect())
    };
    let (matched_to, segments) = (text("sseqid")?, text("qseq")?);
    let rows = matched_to.len();

    let progress = Progress::new(
        "Cutting off flanks",
        "Cut the flanks off",
        "sequences",
        rows,
    );
    let cut: Result<Vec<Cut>> = (0..rows)
        .into_par_iter()
        .map_init(Workspace::default, |workspace, row| {
            let subject = searched.get(matched_to[row].as_str()).ok_or_else(|| {
                stale(format!(
                    "A read was matched to '{}', which is not a sequence of the search database",
                    matched_to[row]
                ))
            })?;
            let allele = &entries[subject.entry];
            let flanked = Flanked {
                sequence: subject.bases.as_bytes(),
                prefix: subject.prefix,
                allele: allele.sequence.len(),
            };
            let mut stats = AlignmentStats::default();
            let trimmed = trim(
                segments[row].as_bytes(),
                &flanked,
                params.min_flank_identity,
                &allele.name,
                &mut stats,
                workspace,
            );
            progress.add(1);
            Ok((subject.entry, trimmed, stats))
        })
        .collect();
    progress.finish();
    cut
}

/// What every sequence is, found once for each: its nearest allele
/// within `--max-distance`, if any. The allele its reads were matched to
/// is compared first; it decides nothing. The gene is the one the reads
/// lie in ([`super::place`]).
fn identify<'a>(
    cut: &'a [Cut],
    places: &Places,
    library: &Library,
    params: &AllelesParams,
) -> HashMap<&'a str, Option<Nearest>> {
    let mut compared_first: HashMap<&str, usize> = HashMap::new();
    for (entry, trimmed, _) in cut {
        if let Some(trimmed) = trimmed.as_ref().filter(|t| only_bases(&t.sequence)) {
            compared_first
                .entry(trimmed.sequence.as_str())
                .or_insert(*entry);
        }
    }
    let limit = params.max_distance.max(0) as usize;
    let distinct: Vec<(&str, usize)> = compared_first.into_iter().collect();
    // What lies near the alleles the reads were matched to: a sequence
    // is compared with that, not with every allele of the database.
    let mut matched: Vec<usize> = distinct.iter().map(|&(_, first)| first).collect();
    matched.sort_unstable();
    matched.dedup();
    let radius = (2 * limit).min(WIDEST_NEIGHBOURHOOD);
    let neighbours: HashMap<usize, Neighbours> = matched
        .par_iter()
        .map(|&entry| (entry, library.neighbours(entry, radius)))
        .collect();
    distinct
        .par_iter()
        .map(|&(sequence, first)| {
            let found = library
                .nearest_among(sequence, &neighbours[&first], limit)
                .map(|nearest| places.settle(sequence, nearest, library, limit));
            (sequence, found)
        })
        .collect()
}

/// The fate of every row, and its sequence and nearest allele written
/// into the table; how the cutting went, over all rows.
fn record_fates(
    clusters: &mut Frame,
    cut: &[Cut],
    identified: &HashMap<&str, Option<Nearest>>,
    library: &Library,
) -> Result<(Vec<Fate>, AlignmentStats)> {
    let entries = library.entries();
    let rows = cut.len();
    let mut stats = AlignmentStats::default();
    let mut fates = Vec::with_capacity(rows);
    let mut nearest: Vec<&str> = Vec::with_capacity(rows);
    let mut sequences: Vec<&str> = Vec::with_capacity(rows);
    let mut starts: Vec<Option<i64>> = Vec::with_capacity(rows);
    let mut with_flanks: Vec<Option<i64>> = Vec::with_capacity(rows);
    let mut distances: Vec<Option<i64>> = Vec::with_capacity(rows);
    let mut db_lengths: Vec<i64> = Vec::with_capacity(rows);
    let mut coverage: Vec<f64> = Vec::with_capacity(rows);
    for (matched, trimmed, local) in cut {
        stats.merge(local.clone());
        let (fate, entry, distance) = fate_of(*matched, trimmed.as_ref(), identified, library);
        let sequence = trimmed.as_ref().map_or("", |t| t.sequence.as_str());
        let db_length = entries[entry].sequence.len();
        fates.push(fate);
        nearest.push(entries[entry].name.as_str());
        sequences.push(sequence);
        starts.push(trimmed.as_ref().map(|t| t.start as i64));
        with_flanks.push(trimmed.as_ref().map(|t| t.differences as i64));
        distances.push(distance);
        db_lengths.push(db_length as i64);
        coverage.push(sequence.len() as f64 / db_length as f64);
    }
    clusters.set_column("sseqid", Column::from_strings(nearest.iter().copied()))?;
    let genes = Column::from_strings(nearest.iter().map(|name| gene_of(name)));
    clusters.push_column("gene", genes)?;
    clusters.push_column("aln_qseq", Column::from_strings(sequences))?;
    clusters.push_column(CORE_START, Column::Int(starts))?;
    clusters.push_column("mismatch", Column::Int(with_flanks))?;
    clusters.push_column("aln_mismatch", Column::Int(distances))?;
    clusters.push_column("db_length", Column::from_ints(db_lengths))?;
    clusters.push_column("corecov", Column::from_floats(coverage))?;
    Ok((fates, stats))
}

/// What became of a row, the allele that describes it (the number of
/// the entry in the library) and the differences of its sequence from
/// that allele. A row without a sequence, or without a nearest allele,
/// is described by the allele its reads were matched to.
fn fate_of(
    matched: usize,
    trimmed: Option<&Trimmed>,
    identified: &HashMap<&str, Option<Nearest>>,
    library: &Library,
) -> (Fate, usize, Option<i64>) {
    match trimmed {
        None if library.is_pseudogene(matched) => (Fate::Pseudogene, matched, None),
        None => (Fate::Untrimmed, matched, None),
        Some(trimmed) if !only_bases(&trimmed.sequence) => (Fate::NoBase, matched, None),
        Some(trimmed) => match identified[trimmed.sequence.as_str()] {
            None => (Fate::Far, matched, None),
            Some(found) if library.is_pseudogene(found.entry) => {
                (Fate::Pseudogene, found.entry, Some(found.distance as i64))
            }
            Some(found) => (Fate::Found, found.entry, Some(found.distance as i64)),
        },
    }
}

/// Say how many rows had their flanks cut off and why the others had
/// not.
fn report_cutting(
    stats: &AlignmentStats,
    rows: usize,
    subjects: &[Subject],
    library: &Library,
    params: &AllelesParams,
) {
    info!(
        "Flanks cut off: {} of {} {}",
        with_thousands(stats.successful),
        with_thousands(rows),
        if rows == 1 { "sequence" } else { "sequences" }
    );
    // Said when it happened, with the alleles it happened to: a warning
    // before the fact could name none.
    // The alleles that have the flanks of another gene, and whether a
    // read that holds one of them unchanged shows that it is there: not
    // so for an allele so short that it lies in reads by chance.
    let (entries, number_of) = (library.entries(), library.numbers());
    let mut limits = ChanceLimits::default();
    let of_another_gene: HashMap<&str, bool> = subjects
        .iter()
        .filter(|subject| subject.source == flanks::Source::Relative)
        .map(|subject| {
            let length = entries[number_of[subject.allele.as_str()]].sequence.len();
            let told_from_chance = limits.of(length).is_some_and(|limit| limit > 0);
            (subject.allele.as_str(), told_from_chance)
        })
        .collect();
    let report = stats.failure_report(
        rows,
        params.min_flank_identity,
        params.keep_untrimmed,
        &of_another_gene,
    );
    if let Some(report) = report {
        warn!("{report}");
    }
    if params.write_unfiltered {
        for failure in &stats.failures {
            info!("  Failed [{}]: {}", failure.subject, failure.message);
        }
    }
}
