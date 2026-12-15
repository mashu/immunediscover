//! The chart of `search exact`: the reads of every gene.

use std::collections::{BTreeMap, HashSet};

use crate::error::Result;
use crate::frame::Frame;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::seq::name_order;

/// A gene with less than this share of the median number of reads is
/// marked as low.
pub(super) const LOW_SHARE: f64 = 0.1;

/// Reads per gene, summed over the donors, as a chart in the order of
/// the gene names. All genes should amplify about alike; a gene far
/// below the others points to its primers, or to a deletion when few
/// donors have it.
pub(super) fn reads_per_gene(counts: &Frame) -> Result<Bars> {
    let genes = counts.strs("gene")?;
    let cases = counts.strs("case")?;
    let gene_counts = counts.ints("gene_count")?;
    let donors: HashSet<&str> = cases.iter().flatten().map(String::as_str).collect();
    // `gene_count` is repeated on every row of a donor and gene.
    let mut seen: HashSet<(&str, &str)> = HashSet::new();
    let mut per_gene: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for row in 0..counts.nrows() {
        let (Some(gene), Some(case)) = (genes[row].as_deref(), cases[row].as_deref()) else {
            continue;
        };
        if seen.insert((case, gene)) {
            let entry = per_gene.entry(gene).or_default();
            entry.0 += gene_counts[row].unwrap_or(0).max(0) as usize;
            entry.1 += 1;
        }
    }
    let reads: usize = per_gene.values().map(|(reads, _)| reads).sum();
    let mut per_gene: Vec<(&str, (usize, usize))> = per_gene.into_iter().collect();
    per_gene.sort_by(|(a, _), (b, _)| name_order(a, b));
    let bars = per_gene
        .iter()
        .map(|(gene, (reads, with_gene))| {
            Bar::new(*gene, *reads).note(format!("in {with_gene} of {} donors", donors.len()))
        })
        .collect();
    Ok(Bars::new(
        format!(
            "Reads per gene, all donors together ({} genes, {} reads)",
            per_gene.len(),
            with_thousands(reads)
        ),
        bars,
    )
    .mark_low(LOW_SHARE))
}
