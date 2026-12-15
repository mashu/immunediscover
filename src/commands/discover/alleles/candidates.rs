//! The rows that cannot be reported, whatever their reads, removed
//! before anything is counted.

use super::cut::Fate;
use super::messages::numbered;
use super::params::AllelesParams;
use crate::error::Result;
use crate::frame::{format_float, Frame};
use crate::info;

/// Remove the rows that cannot be reported, whatever their reads: they
/// are not sequences of a gene of the database, so they are neither
/// counted nor compared with. Returns what is left after every step, for
/// the chart of the thresholds.
pub(super) fn keep_candidates(
    clusters: &mut Frame,
    fates: &[Fate],
    params: &AllelesParams,
) -> Result<Vec<(String, usize)>> {
    let reads: Vec<i64> = clusters
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let coverage = clusters.floats("corecov")?;
    let too_short = |row: usize| {
        fates[row] == Fate::Found && coverage[row].is_none_or(|c| c < params.min_relative_length)
    };
    let mut keep = vec![true; fates.len()];
    let mut steps: Vec<(String, usize)> = Vec::new();
    // Rows and reads that a step removes.
    let mut step = |label: &str, removes: &dyn Fn(usize) -> bool| -> (usize, usize) {
        let (mut rows, mut removed_reads) = (0usize, 0usize);
        for row in 0..keep.len() {
            if keep[row] && removes(row) {
                keep[row] = false;
                rows += 1;
                removed_reads += reads[row].max(0) as usize;
            }
        }
        steps.push((label.to_string(), keep.iter().filter(|k| **k).count()));
        (rows, removed_reads)
    };
    let said = |rows: usize, reads: usize| {
        format!(
            "{} ({})",
            numbered(rows, "sequence", "sequences"),
            numbered(reads, "read", "reads")
        )
    };

    // The warning about flanks that could not be cut off was given. With
    // --keep-untrimmed these rows are written under the sequences
    // ([`kept_for_a_look`]); they are no candidates either way.
    step("cutting off the flanks", &|row| {
        fates[row] == Fate::Untrimmed
    });
    let (rows, removed) = step("only A, C, G and T", &|row| fates[row] == Fate::NoBase);
    if rows > 0 {
        info!(
            "Left out: {} that hold a letter other than A, C, G and T where the allele lies (N: a base that was not read)",
            said(rows, removed)
        );
    }
    let (rows, removed) = step("--max-distance", &|row| fates[row] == Fate::Far);
    info!(
        "Further than --max-distance ({}) from every allele: {}, left out",
        params.max_distance,
        said(rows, removed)
    );
    if params.pseudogenes.is_some() {
        let (rows, removed) = step("--pseudogenes", &|row| fates[row] == Fate::Pseudogene);
        info!(
            "A pseudogene, or nearest to one: {}, left out",
            said(rows, removed)
        );
    }
    let (rows, removed) = step("--min-relative-length", &too_short);
    info!(
        "Shorter than --min-relative-length ({}) of the nearest allele: {}, left out",
        format_float(params.min_relative_length),
        said(rows, removed)
    );
    *clusters = clusters.filter(&keep);
    Ok(steps)
}
