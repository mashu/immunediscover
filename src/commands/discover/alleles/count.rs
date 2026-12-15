//! The reads of every sequence in a donor: `count`, `ratio`,
//! `full_count`, `full_ratio` and `flank_index`, and the reads counted
//! with the sequence they come from.

use std::collections::HashSet;
use std::path::Path;

use super::absorb::{self, AbsorbSettings};
use super::flank_split;
use super::messages::numbered;
use super::ALLELE_KEY;
use crate::columns::counts::CountThresholds;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::columns::flank_versions::{self, Relation};
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::tsv::write_tsv_gz;
use crate::logging::with_thousands;

/// How `discover alleles` tables name donor, gene and allele.
pub(super) const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "sseqid",
    sequence: ALLELE_KEY,
};

/// Add `count` and `ratio`: the reads of a sequence in a donor, summed
/// over the rows that differ only in their flanks, and that count
/// relative to the sequence with most reads of the gene. Same meaning as
/// in `search exact`.
pub(super) fn add_allele_counts(clusters: &mut Frame) -> Result<()> {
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

/// Set `full_ratio`: the reads of every row relative to the row with the
/// most reads of the same gene in the donor.
pub(super) fn add_full_ratio(clusters: &mut Frame) -> Result<()> {
    let full_count: Vec<i64> = clusters
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let full_ratio: Vec<f64> = clusters
        .group_by(&["well", "case", "gene"])?
        .map_rows(|rows| {
            let max = rows.iter().map(|&r| full_count[r]).max().unwrap_or(1) as f64;
            rows.iter().map(|&r| full_count[r] as f64 / max).collect()
        });
    clusters.set_column("full_ratio", Column::from_floats(full_ratio))
}

/// Count the reads that show a sequence with one base of its flanks read
/// wrongly, or not read at all, with the version of the flanks they come
/// from ([`columns::flank_versions`]), and work out `full_ratio` anew.
/// The reads of a sequence (`count`) are not changed by this.
///
/// Two rows are versions of the flanks of one sequence when the sequence
/// with the flanks cut off is the same. A row whose flanks could not be
/// cut off is left as it is.
pub(super) fn count_with_their_flanks(clusters: &mut Frame) -> Result<()> {
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(clusters.column(name)?.iter().map(|v| v.text()).collect())
    };
    let (segments, cores) = (text("qseq")?, text("aln_qseq")?);
    let counted = flank_versions::count_with_their_version(
        clusters,
        &["well", "case", "gene", ALLELE_KEY],
        &segments,
        |first, second| {
            if cores[first].is_empty() || cores[first] != cores[second] {
                return Relation::Apart;
            }
            let (large, small) = (segments[first].as_str(), segments[second].as_str());
            match flank_versions::relation_of(&[large], &[small]) {
                Relation::Unread => Relation::Unread,
                // One base that is another, missing or in addition.
                _ if flank_versions::one_difference(large.as_bytes(), small.as_bytes())
                    .is_some() =>
                {
                    Relation::OneBase
                }
                _ => Relation::Apart,
            }
        },
    )?;
    if counted.any() {
        add_full_ratio(clusters)?;
    }
    if counted.unread_versions > 0 {
        info!(
            "Reads with a base of their flanks that was not read (an N), counted with the flanks they agree with: {}",
            numbered(counted.unread_reads as usize, "read", "reads")
        );
    }
    if counted.versions > 0 {
        info!(
            "Reads with one base of their flanks read differently, counted with the flanks they come from: {}",
            numbered(counted.reads as usize, "read", "reads")
        );
    }
    Ok(())
}

/// `--absorb-errors`: give the reads one difference away from a sequence
/// back to it ([`absorb`]), count per allele anew, and write what was
/// taken in beside the output.
pub(super) fn count_reads_with_one_error(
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
        "Reads one difference from a more abundant sequence, counted with it: {} in {} of {}; listed in {}",
        numbered(reads as usize, "read", "reads"),
        with_thousands(taken.nrows()),
        numbered(rows_before, "group of identical reads", "groups of identical reads"),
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
pub(super) fn stands_by_itself(
    clusters: &Frame,
    thresholds: &CountThresholds,
) -> Result<Vec<bool>> {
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

/// Order the rows by donor, gene and allele, number the flank versions
/// of every sequence by their reads (`flank_index`) and keep the first
/// `top`.
pub(super) fn rank_clusters(clusters: &Frame, top: usize) -> Result<Frame> {
    let ranked = rank_variants(&sort_variants(clusters, &COLUMNS)?, &COLUMNS, top)?;
    let columns: Vec<String> = ranked
        .names()
        .iter()
        .filter(|name| name.as_str() != ALLELE_KEY)
        .cloned()
        .collect();
    ranked.select(&columns)
}
