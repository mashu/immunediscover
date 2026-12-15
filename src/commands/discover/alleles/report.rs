//! The rows of the result as they are named and written.

use super::count::{add_allele_counts, rank_clusters};
use super::identity::Library;
use super::WORKING_COLUMNS;
use crate::columns;
use crate::columns::counts::{CountThresholds, VariantColumns};
use crate::error::Result;
use crate::frame::{Column, Frame, SortKey};
use crate::seq::Names;

/// The name of every row. A sequence of the database has the name of its
/// allele; any other sequence is named after its nearest allele, and one
/// name stands for one sequence ([`Names`]). A row whose flanks could not
/// be cut off (`--keep-untrimmed`) has no sequence to name: it is called
/// after the allele it was matched to, with `_untrimmed`.
pub(super) fn allele_names(clusters: &Frame, library: &Library) -> Result<Vec<String>> {
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(clusters.column(name)?.iter().map(|v| v.text()).collect())
    };
    let (nearest, sequences) = (text("sseqid")?, text("aln_qseq")?);
    let cut: Vec<usize> = (0..clusters.nrows())
        .filter(|&row| !sequences[row].is_empty())
        .collect();
    let mut names = Names::of_database(library.entries());
    let given = names.name_all(
        cut.iter()
            .map(|&row| (nearest[row].as_str(), sequences[row].as_str())),
    );
    let mut all: Vec<String> = nearest
        .iter()
        .map(|nearest| format!("{nearest}_untrimmed"))
        .collect();
    for (row, name) in cut.into_iter().zip(given) {
        all[row] = name;
    }
    Ok(all)
}

/// The rows whose flanks could not be cut off, as they are written with
/// `--keep-untrimmed`: every matched part of a donor once, with its
/// reads, named after the allele the reads were matched to with
/// `_untrimmed`. Such a row is no sequence of a gene, so it has no ratio
/// to the sequences of the gene.
pub(super) fn untrimmed_rows(failed: &Frame, library: &Library) -> Result<Frame> {
    let mut rows = failed.clone();
    add_allele_counts(&mut rows)?;
    let none = vec![None; rows.nrows()];
    rows.set_column("ratio", Column::Float(none.clone()))?;
    rows.set_column("full_ratio", Column::Float(none))?;
    // Of one allele in a donor, the matched part with most reads first.
    let mut rows = rank_clusters(&rows, usize::MAX)?.sorted(&[
        SortKey::asc("well"),
        SortKey::asc("case"),
        SortKey::asc("gene"),
        SortKey::asc("sseqid"),
        SortKey::desc("full_count"),
        SortKey::asc("qseq"),
    ])?;
    let names = allele_names(&rows, library)?;
    rows.set_column("allele_name", Column::from_strings(names))?;
    Ok(rows)
}

/// Of the rows of [`untrimmed_rows`], those with enough reads to be
/// worth a look: the thresholds that are asked of the reads of a
/// sequence and of one version of its flanks. A matched part is both.
pub(super) fn kept_for_a_look(untrimmed: &Frame, thresholds: &CountThresholds) -> Result<Frame> {
    let enough = thresholds.min_count.max(thresholds.min_full_count);
    let keep: Vec<bool> = untrimmed
        .ints("full_count")?
        .iter()
        .map(|reads| reads.unwrap_or(0) >= enough)
        .collect();
    Ok(untrimmed.filter(&keep))
}

/// `below` written under `table`: the columns of `table`, in its order.
/// A column that `below` lacks is empty in its rows.
pub(super) fn under(table: &Frame, below: &Frame) -> Result<Frame> {
    let none = vec![None; below.nrows()];
    let mut columns = Vec::with_capacity(table.ncols());
    for name in table.names() {
        let column = match below.has_column(name) {
            true => below.column(name)?.clone(),
            false => table.column(name)?.take_optional(&none),
        };
        columns.push((name.clone(), column));
    }
    Frame::vcat(vec![table.clone(), Frame::from_columns(columns)?])
}

/// The reported rows once they are named: one allele is one name and one
/// sequence in a donor.
pub(super) const REPORTED: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "allele_name",
    sequence: "aln_qseq",
};

/// The working names of the clusters and the names they are written
/// under ([`crate::columns`]).
pub(super) const WRITTEN_NAMES: [(&str, &str); 6] = [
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
pub(super) fn written(clusters: &Frame, library: &Library) -> Result<Frame> {
    let mut clusters = clusters.clone();
    let alleles: Vec<(&str, &str)> = library
        .entries()
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    columns::add_differences(
        &mut clusters,
        &alleles,
        ("sseqid", "aln_qseq", "aln_mismatch"),
    )?;
    let mut table = columns::published(&clusters, &WRITTEN_NAMES, &WORKING_COLUMNS)?;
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
