//! The match of a read to a sequence of the search database: the part
//! of the read that matched, written like its allele, and the filters
//! on single matches.

use std::collections::HashMap;

use super::{Aligner, AssignSettings};
use crate::align::chance::ChanceLimits;
use crate::commands::discover::alleles::workdir::WorkLayout;
use crate::commands::discover::alleles::MATCHED_FROM;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::tsv::{write_work_table, WriteOptions};
use crate::seq::dna::reverse_complement;

/// The part of a read that matched, written like its allele, and the
/// number of read bases on the allele's 5' and 3' side of it.
///
/// `start` and `end` are the first base of the part in the read (0 for
/// the first base of the read) and the base after its last. For a match
/// on the other strand the part is reverse-complemented and the two
/// sides swap. `None` if the read has no such part. (A read holds
/// nothing but bases and N, which every one has a complement: reads with
/// other letters are left out when the reads are read, [`crate::commands::discover::alleles::plate`].)
pub(super) fn oriented_segment(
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
pub(super) struct Edges {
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

/// A match of a stretch of a read to a sequence of the search database,
/// as either aligner gives it.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Match {
    /// The name of the read.
    pub(super) read: String,
    /// The name of the sequence of the search database: an allele with
    /// one version of its flanks.
    pub(super) searched: String,
    /// Whether the read holds the sequence reverse-complemented.
    pub(super) minus_strand: bool,
    /// The bases of the read the match covers, as the read is written:
    /// the first (0 for the first base of the read) and the one after
    /// the last.
    pub(super) read_bases: (usize, usize),
    /// The bases of the searched sequence the match covers, whichever
    /// strand the read is of: the first (0 for its first base) and the
    /// one after the last.
    pub(super) searched_bases: (usize, usize),
    /// The bases of the searched sequence in all.
    pub(super) searched_length: usize,
    /// The columns of the alignment.
    pub(super) columns: usize,
    /// Of them, those that pair a base with the same base.
    pub(super) identical: usize,
}

/// The best matches of a portion of the reads and, for the tables of
/// `--write-unfiltered`, the same matches as the aligner reports them.
pub(super) struct Best {
    pub(super) matches: Vec<Match>,
    /// One row per match, in the order of `matches`.
    pub(super) table: Option<Frame>,
}

/// The reads of a portion that were assigned and passed the filters.
pub(super) struct Assigned {
    /// One row per place of a read: the columns of [`super::groups::GROUPED_BY`].
    pub(super) rows: Frame,
    /// The row of the read of every place in the portion.
    pub(super) read_rows: Vec<usize>,
    /// Places of reads that hold a sequence of the search database.
    pub(super) places: usize,
    /// Of them, those left after the edge filter, the coverage filter
    /// and the matches that chance could give.
    pub(super) kept: [usize; 3],
}

/// The fault of a match that does not fit the reads or the search
/// database, with the files that must have been changed while the run
/// went on: what an earlier run stored is compared with what was written
/// before it is used ([`super::super::workdir::Stored`]).
fn foreign(what: String, layout: &WorkLayout, aligner: &Aligner) -> Error {
    let files = match aligner {
        Aligner::Blast { .. } => format!(
            "{}, {} and {}",
            layout.hits.display(),
            layout.database_fasta.display(),
            layout.flanks.display()
        ),
        Aligner::Builtin { .. } => format!(
            "{} and {}",
            layout.database_fasta.display(),
            layout.flanks.display()
        ),
    };
    Error::invalid(format!(
        "{what}. The files of the work folder no longer belong together: {files}. Was one of them changed during the run? Run again with --ignore-cache to make them anew"
    ))
}

/// Join the best matches of a portion with its reads, orient the
/// segments like their alleles and apply the filters on single reads.
pub(super) fn assigned_reads(
    reads: &Frame,
    best: &Best,
    layout: &WorkLayout,
    settings: &AssignSettings,
) -> Result<Assigned> {
    let foreign = |what: String| foreign(what, layout, &settings.aligner);
    let matches = &best.matches;
    let rows = rows_of_reads(reads, matches, &foreign)?;
    let sequences = reads.written("genomic_sequence")?;
    let oriented = oriented_parts(matches, &rows, &sequences, &foreign)?;
    let edges = edges_of(matches, &oriented, settings, &foreign)?;
    let (keep, kept) = kept_matches(matches, &edges, settings);

    let kept_rows: Vec<usize> = (0..matches.len()).filter(|&r| keep[r]).collect();
    let read_rows: Vec<usize> = kept_rows.iter().map(|&r| rows[r]).collect();
    let assigned = Frame::from_columns([
        ("well", reads.column("well")?.take(&read_rows)),
        ("case", reads.column("case")?.take(&read_rows)),
        (
            "sseqid",
            Column::from_strings(kept_rows.iter().map(|&r| matches[r].searched.as_str())),
        ),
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
                    .map(|&r| matches[r].searched_bases.0 as i64),
            ),
        ),
    ])?;
    if let (true, Some(table)) = (settings.write_unfiltered, &best.table) {
        let kept = Kept {
            matches: &kept_rows,
            reads: &read_rows,
        };
        write_assigned_reads(layout, table, reads, &assigned, matches, &edges, &kept)?;
    }

    Ok(Assigned {
        rows: assigned,
        read_rows,
        places: matches.len(),
        kept,
    })
}

/// The row of the read of every match.
fn rows_of_reads(
    reads: &Frame,
    matches: &[Match],
    foreign: &dyn Fn(String) -> Error,
) -> Result<Vec<usize>> {
    let read_row: HashMap<String, usize> = reads
        .written("name")?
        .into_iter()
        .enumerate()
        .map(|(row, name)| (name, row))
        .collect();
    matches
        .iter()
        .map(|found| {
            read_row.get(&found.read).copied().ok_or_else(|| {
                foreign(format!(
                    "A match names the read '{}', which is not among the reads",
                    found.read
                ))
            })
        })
        .collect()
}

/// The matched part of every read, written like its allele, with the
/// bases of the read on either side of it.
fn oriented_parts(
    matches: &[Match],
    rows: &[usize],
    sequences: &[String],
    foreign: &dyn Fn(String) -> Error,
) -> Result<Vec<(String, usize, usize)>> {
    matches
        .iter()
        .zip(rows)
        .map(|(found, &row)| {
            let (start, end) = found.read_bases;
            oriented_segment(&sequences[row], start, end, found.minus_strand).ok_or_else(|| {
                foreign(format!(
                    "A match names bases {}..{} of the read '{}', which has {}",
                    start + 1,
                    end,
                    found.read,
                    sequences[row].len()
                ))
            })
        })
        .collect()
}

/// The bases of every read beyond each end of its allele ([`Edges`]).
fn edges_of(
    matches: &[Match],
    oriented: &[(String, usize, usize)],
    settings: &AssignSettings,
    foreign: &dyn Fn(String) -> Error,
) -> Result<Vec<Edges>> {
    matches
        .iter()
        .zip(oriented)
        .map(|(found, (_, five, three))| {
            let flanks = settings
                .flanks
                .get(&found.searched)
                .copied()
                .ok_or_else(|| {
                    foreign(format!(
                        "A match names '{}', which is not a sequence of the search database",
                        found.searched
                    ))
                })?;
            Ok(Edges::of(
                (*five, *three),
                found.searched_bases,
                flanks,
                found.searched_length,
            ))
        })
        .collect()
}

/// Which matches pass the filters on single reads, and how many are
/// left after each: the edge filter, the coverage filter and the
/// matches that chance could give.
fn kept_matches(
    matches: &[Match],
    edges: &[Edges],
    settings: &AssignSettings,
) -> (Vec<bool>, [usize; 3]) {
    let mut keep: Vec<bool> = edges
        .iter()
        .map(|edges| edges.reach(settings.min_edge))
        .collect();
    let count = |keep: &[bool]| keep.iter().filter(|k| **k).count();
    let mut counts = [count(&keep), 0, 0];

    // Coverage of the searched sequence.
    for (flag, found) in keep.iter_mut().zip(matches) {
        *flag &= coverage(found) >= settings.min_coverage;
    }
    counts[1] = count(&keep);

    // A match that chance alone could give is no match: so many bases of
    // the allele and its flanks, with so many differences, lie somewhere
    // in a read whatever the read is.
    let mut limits = ChanceLimits::default();
    for (flag, found) in keep.iter_mut().zip(matches) {
        let (from, to) = found.searched_bases;
        let differences = found.columns.saturating_sub(found.identical);
        *flag &= limits
            .of(to - from)
            .is_some_and(|limit| differences <= limit);
    }
    counts[2] = count(&keep);
    (keep, counts)
}

/// The columns of the alignment relative to the bases of the searched
/// sequence.
fn coverage(found: &Match) -> f64 {
    found.columns as f64 / found.searched_length as f64
}

/// The matches that passed the filters, and the rows of their reads.
struct Kept<'a> {
    matches: &'a [usize],
    reads: &'a [usize],
}

/// The table for troubleshooting (`--write-unfiltered`): the matches
/// that passed, as the aligner reports them, joined with their reads.
fn write_assigned_reads(
    layout: &WorkLayout,
    table: &Frame,
    reads: &Frame,
    assigned: &Frame,
    matches: &[Match],
    edges: &[Edges],
    kept: &Kept,
) -> Result<()> {
    let mut detail = table.take(kept.matches);
    detail.set_column("qseq", assigned.column("qseq")?.clone())?;
    for name in reads.names().iter().filter(|n| n.as_str() != "name") {
        detail.set_column(name, reads.column(name)?.take(kept.reads))?;
    }
    detail.set_column(
        "five_prime_edge",
        Column::from_ints(kept.matches.iter().map(|&r| edges[r].five as i64)),
    )?;
    detail.set_column(
        "three_prime_edge",
        Column::from_ints(kept.matches.iter().map(|&r| edges[r].three as i64)),
    )?;
    detail.set_column(
        "scov",
        Column::from_floats(kept.matches.iter().map(|&r| coverage(&matches[r]))),
    )?;
    write_work_table(
        &layout.run_dir.join("assigned-reads.tsv"),
        &detail,
        WriteOptions::tsv(),
    )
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
}
