//! The chart of `search exact`: the reads of every gene.

use std::collections::{BTreeMap, HashSet};

use super::rows::CountRow;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::seq::name_order;

/// A gene with less than this share of the median number of reads is
/// marked as low.
pub(super) const LOW_SHARE: f64 = 0.1;

/// Reads per gene, summed over the donors, as a chart in the order of
/// the gene names. All genes should amplify about alike; a gene far
/// below the others points to its primers, or to a deletion when few
/// donors have it. `gene_count` is that of every row
/// ([`super::plate::Plate`]).
pub(super) fn reads_per_gene(rows: &[CountRow], gene_count: &[i64]) -> Bars {
    let donors: HashSet<&str> = rows.iter().map(|row| row.donor.as_str()).collect();
    // `gene_count` is repeated on every row of a well and gene.
    let mut seen: HashSet<(&str, &str, &str)> = HashSet::new();
    let mut per_gene: BTreeMap<&str, (usize, HashSet<&str>)> = BTreeMap::new();
    for (row, reads) in rows.iter().zip(gene_count) {
        let entry = per_gene.entry(&row.gene).or_default();
        if seen.insert((&row.well, &row.donor, &row.gene)) {
            entry.0 += (*reads).max(0) as usize;
        }
        entry.1.insert(&row.donor);
    }
    let reads: usize = per_gene.values().map(|(reads, _)| reads).sum();
    let mut per_gene: Vec<(&str, (usize, HashSet<&str>))> = per_gene.into_iter().collect();
    per_gene.sort_by(|(a, _), (b, _)| name_order(a, b));
    let bars = per_gene
        .iter()
        .map(|(gene, (reads, with_gene))| {
            Bar::new(*gene, *reads).note(format!(
                "in {} of {} donors",
                with_gene.len(),
                donors.len()
            ))
        })
        .collect();
    Bars::new(
        format!(
            "Reads per gene, all donors together ({} genes, {} reads)",
            per_gene.len(),
            with_thousands(reads)
        ),
        bars,
    )
    .mark_low(LOW_SHARE)
}
