//! What is known of the genes before the reads are counted: the number
//! of bases reported beside their alleles, where it is chosen gene by
//! gene, and the spacers of their signals, where the reads show them.

use std::collections::HashMap;

use rayon::prelude::*;

use super::border::{safe_quantile, PerGeneExtension, Room};
use super::flanks::{FlankMode, GeneSides, Layout, Side};
use super::scan::ScanSettings;
use super::searched::Searched;
use super::signal::{Evidence, SpacerEvidence, SpacerRule};
use crate::error::Result;
use crate::info;
use crate::seq::dna::other_letter;
use crate::seq::{gene_of, Allele, Reads};

/// Go through the reads once before they are counted: `seen` is what one
/// read shows of an allele at `start..end` (it gets the read, the allele
/// and the two places), `keep` takes it, read by read in their order. A
/// read that cannot be compared shows nothing, as when the reads are
/// counted.
pub(super) fn first_pass<T: Send>(
    table: &Reads,
    searched: &Searched,
    seen: impl Fn(&str, usize, usize) -> T + Sync,
    mut keep: impl FnMut(usize, T),
) -> Result<()> {
    table.for_each_portion(|_, reads| {
        let per_read: Vec<Vec<(usize, T)>> = reads
            .par_iter()
            .map(|read| {
                if other_letter(read).is_some() {
                    return Vec::new();
                }
                searched
                    .in_read(read)
                    .map(|(allele, start, end)| (allele, seen(read, start, end)))
                    .collect()
            })
            .collect();
        for (allele, shown) in per_read.into_iter().flatten() {
            keep(allele, shown);
        }
        Ok(())
    })
}

/// Choose per-gene numbers of bases so that the share `share` of the
/// matches of a gene stays clear of the read borders with them.
pub(super) fn calibrate(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
    asked: usize,
    share: f64,
) -> Result<PerGeneExtension> {
    info!(
        "Calibrating per-gene extension targeting ≥ {}% safe reads",
        (share * 100.0).round() as i64
    );
    let signal = Side::with_signal(settings.gene);
    let mut before: HashMap<String, Vec<usize>> = HashMap::new();
    let mut after: HashMap<String, Vec<usize>> = HashMap::new();
    first_pass(
        table,
        searched,
        |read, start, end| {
            Room::of(start, end, read.len()).clear_bases(asked, settings.read_border)
        },
        |allele, clear| {
            let gene = gene_of(&db[allele].name);
            for (side, of_side, clear) in [
                (Side::Before, &mut before, clear.0),
                (Side::After, &mut after, clear.1),
            ] {
                if signal.contains(&side) {
                    of_side.entry(gene.to_string()).or_default().push(clear);
                }
            }
        },
    )?;
    let quantiles = |lengths: HashMap<String, Vec<usize>>| -> HashMap<String, usize> {
        lengths
            .into_iter()
            .map(|(gene, values)| (gene, safe_quantile(&values, share, asked)))
            .collect()
    };
    let calibrated = PerGeneExtension {
        before: quantiles(before),
        after: quantiles(after),
    };
    info!(
        "Per-gene extension calibrated for {} genes",
        calibrated.n_genes()
    );
    Ok(calibrated)
}

/// What the reads show of the spacers on `sides` of every gene
/// ([`super::signal`]).
pub(super) fn spacer_evidence(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    sides: &[Side],
) -> Result<SpacerEvidence> {
    let mut evidence = SpacerEvidence::default();
    first_pass(
        table,
        searched,
        |read, start, end| -> Vec<Evidence> {
            sides
                .iter()
                .map(|&side| Evidence::of(read, start, end, side))
                .collect()
        },
        |allele, shown| {
            let gene = gene_of(&db[allele].name);
            for (side, shown) in sides.iter().zip(&shown) {
                evidence.add(gene, *side, shown);
            }
        },
    )?;
    Ok(evidence)
}

/// What has to be known of the genes before a read can be counted:
/// the number of bases, where it is adjusted gene by gene, and the
/// spacers, where the reads are to show them and a part of the signal
/// behind the spacer is reported.
pub(super) fn known_of_genes(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
    layout: &Layout,
) -> Result<(Known, Option<SpacerEvidence>)> {
    let mut spacers = None;
    let known = match (settings.rss_side, settings.spacer_bases) {
        (FlankMode::Extension(asked), _) => {
            let asked = *asked;
            let mut known = Known::same(GeneSides {
                bases: (asked, asked),
                ..GeneSides::default()
            });
            if let (Some(share), true) = (settings.adjust_rss_side, settings.read_border > 0) {
                let chosen = calibrate(table, db, searched, settings, asked, share)?;
                let genes: Vec<&String> = chosen.before.keys().chain(chosen.after.keys()).collect();
                for gene in genes {
                    known.by_gene.insert(
                        gene.clone(),
                        GeneSides {
                            bases: chosen.bases_for(gene, asked),
                            ..GeneSides::default()
                        },
                    );
                }
            }
            known
        }
        (FlankMode::Rss(_), SpacerRule::Given(given)) => Known::same(GeneSides {
            spacers: given,
            ..GeneSides::default()
        }),
        (FlankMode::Rss(_), SpacerRule::FromReads) => {
            let mut known = Known::same(GeneSides::default());
            let sides = layout.sides_by_spacer();
            if !sides.is_empty() {
                let evidence = spacer_evidence(table, db, searched, &sides)?;
                for (gene, _, _) in evidence.iter() {
                    known.by_gene.entry(gene.to_string()).or_insert(GeneSides {
                        spacers: evidence.spacers(gene),
                        ..GeneSides::default()
                    });
                }
                spacers = Some(evidence);
            }
            known
        }
    };
    Ok((known, spacers))
}

/// What is known of the genes for cutting what stands next to their
/// alleles: of the genes that have something of their own, and of all
/// others.
pub(super) struct Known {
    pub(super) by_gene: HashMap<String, GeneSides>,
    pub(super) other: GeneSides,
}

impl Known {
    pub(super) fn same(sides: GeneSides) -> Self {
        Known {
            by_gene: HashMap::new(),
            other: sides,
        }
    }

    pub(super) fn sides(&self, gene: &str) -> GeneSides {
        self.by_gene.get(gene).copied().unwrap_or(self.other)
    }
}
