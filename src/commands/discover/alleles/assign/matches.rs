//! The match of a read to a sequence of the search database: the part
//! of the read that matched, written like its allele, and the filters
//! on single matches.

use std::collections::HashMap;

use super::{numbers, text_cells, Aligner, AssignSettings};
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

/// Join the best hits of a portion with its reads, orient the segments
/// like their alleles and apply the filters on single reads.
pub(super) fn assigned_reads(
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
        *flag &= length[row] / subject_length[row] >= settings.min_coverage;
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
    if settings.write_unfiltered {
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
