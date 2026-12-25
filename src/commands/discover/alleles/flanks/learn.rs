//! Learning the flanks of the alleles from the reads ([`learn_flanks`]).

use std::collections::HashMap;

use rayon::prelude::*;

use super::contexts::Contexts;
use super::seen::{see_near, see_unchanged, Near, Seen, Targets};
use super::versions::{versions, Version, VersionSettings, MIN_READS};
use super::{ExtensionSettings, Flanks, Source, Subject, ERROR_RATIO};
use crate::commands::discover::alleles::junction::{Junctions, Starts, TwoEnds};
use crate::commands::discover::alleles::messages::flanks::*;
use crate::commands::discover::alleles::plate::EachRead;
use crate::commands::discover::alleles::said::Note;
use crate::distance::levenshtein_within;
use crate::error::Result;
use crate::seq::{gene_of, Allele};

/// Learn the flanks of every allele from the reads.
///
/// The reads come in portions. `pass` goes through all reads once: it is
/// given a function to call with every portion. It is called a second
/// time, and must then give the same reads in the same order, when some
/// alleles are to be learned from the reads near them: which alleles
/// those are is known only when every read was seen once.
pub fn learn_flanks(
    db: &[Allele],
    settings: &ExtensionSettings,
    mut pass: impl FnMut(&mut EachRead) -> Result<()>,
) -> Result<Flanks> {
    let targets = Targets::new(db, settings);
    let locator = targets.locator()?;
    let rules = &settings.versions;
    let genes = genes_of(db);

    // First, the reads that hold an allele unchanged: those that count.
    let mut seen = see_unchanged(&targets, &locator, &mut pass)?;
    let errors_of_others = leave_out_errors_of_others(db, &mut seen, &targets.watched, rules);
    let starts = Starts::of(&genes, &seen.unchanged);
    let mut two_ends = leave_out_longer(&genes, &mut seen.unchanged, &starts, rules);
    let unchanged = &seen.unchanged;

    // 1. What the reads that hold an allele unchanged show.
    let own = versions_of_each(unchanged, rules);
    // 2. What the reads show around any allele of a gene.
    let of_gene = gene_versions(&genes, &own, unchanged, settings);

    // 3. The reads near the alleles that are still without flanks.
    let wanted = wanted_near(&genes, &of_gene, &own, &targets.tolerance, settings.lend);
    let mut notes: Vec<Note> = Vec::new();
    let mut near = vec![Contexts::default(); db.len()];
    let mut near_reads = 0usize;
    if locator.has_tolerance() && wanted.iter().any(|&w| w) {
        notes.extend(what_is_not_looked_for(
            db,
            &wanted,
            &targets.chance,
            settings,
        ));
        let looked_for = Near {
            wanted: &wanted,
            settled: &seen.settled,
        };
        (near, near_reads) = see_near(&targets, &locator, &looked_for, &mut pass)?;
        two_ends.extend(leave_out_longer(&genes, &mut near, &starts, rules));
    }
    let found = Found {
        own: &own,
        of_gene: &of_gene,
        near: &near,
    };
    let mut flanks = first_way(&genes, &found, settings);
    // 4. What is still without takes the flanks of its nearest relative
    // among the alleles the reads gave flanks.
    if settings.lend {
        lend_from_relatives(db, &genes, &mut flanks);
    }

    let mut result = Flanks {
        errors_of_others,
        two_ends,
        no_agreement: without_agreement(db, &targets.watched, &flanks, unchanged),
        ..Flanks::default()
    };
    add_subjects(&mut result, db, &flanks);
    notes.extend(what_was_learned(db, &result, near_reads, settings));
    result.notes = notes;
    Ok(result)
}

/// Every allele in every version of its flanks, or among those left out.
fn add_subjects(result: &mut Flanks, db: &[Allele], flanks: &[Chosen]) {
    for (allele, found) in db.iter().zip(flanks) {
        match found {
            Some((found, source)) => {
                for (number, version) in found.iter().enumerate() {
                    result
                        .subjects
                        .push(Subject::new(allele, number + 1, version, *source));
                }
            }
            None => result.left_out.push(allele.name.clone()),
        }
    }
}

/// Of the reads that hold a watched allele unchanged only those count
/// that show it in flanks in which it stands ([`stands`]); the others
/// are taken out of `seen`. Returns the names of the watched alleles of
/// which no read counts because all were taken for reads of another
/// sequence with an error.
fn leave_out_errors_of_others(
    db: &[Allele],
    seen: &mut Seen,
    watched: &[bool],
    rules: &VersionSettings,
) -> Vec<String> {
    let judged: Vec<Option<(Contexts, bool)>> = (0..db.len())
        .into_par_iter()
        .map(|a| {
            if !watched[a] {
                return None;
            }
            let (unchanged, beside) = (&seen.unchanged[a], &seen.beside[a]);
            let shown = versions(unchanged, rules);
            let standing: Vec<&Version> = shown
                .iter()
                .filter(|version| stands(version, unchanged, beside, rules.max_variation))
                .collect();
            let counting = unchanged.filtered(|context| {
                standing
                    .iter()
                    .any(|version| version.is_shown_by(context, rules.max_variation))
            });
            Some((counting, standing.is_empty() && !shown.is_empty()))
        })
        .collect();
    let mut errors_of_others = Vec::new();
    for (a, judged) in judged.into_iter().enumerate() {
        if let Some((counting, only_errors)) = judged {
            seen.unchanged[a] = counting;
            if only_errors {
                errors_of_others.push(db[a].name.clone());
            }
        }
    }
    errors_of_others
}

/// Whether the reads that hold a watched allele unchanged in the flanks
/// of `version` are reads of the allele, and not reads of a sequence one
/// difference away with an error. An error is made in a small share of
/// the reads of every donor alike. So the reads are the allele's if at
/// least [`MIN_READS`] of them are at least one in [`ERROR_RATIO`] of
/// the reads beside them, in all donors together or in any one donor:
/// that an allele is rare on the plate says nothing against the donor
/// that carries it.
fn stands(version: &Version, own: &Contexts, beside: &Contexts, max_variation: f64) -> bool {
    let of_donors = |contexts: &Contexts| {
        contexts.reads_of_donors(|context| version.is_shown_by(context, max_variation))
    };
    let (own, beside) = (of_donors(own), of_donors(beside));
    let enough = |own: u64, beside: u64| own >= u64::from(MIN_READS) && own * ERROR_RATIO >= beside;
    enough(own.values().sum(), beside.values().sum())
        || own
            .iter()
            .any(|(donor, &reads)| enough(reads, beside.get(donor).copied().unwrap_or(0)))
}

/// Take the reads that go on beyond the end of their gene out of what
/// the reads show around every allele ([`crate::commands::discover::alleles::junction`]).
/// Returns the genes that end in two places by their reads.
fn leave_out_longer(
    genes: &[(&str, Vec<usize>)],
    contexts: &mut [Contexts],
    starts: &Starts,
    rules: &VersionSettings,
) -> Vec<TwoEnds> {
    let junctions = Junctions::of(genes, contexts, starts, rules);
    junctions.leave_out_longer(contexts);
    junctions.two_ends()
}

/// The versions of the flanks of every allele in `contexts`.
fn versions_of_each(contexts: &[Contexts], rules: &VersionSettings) -> Vec<Vec<Version>> {
    contexts
        .par_iter()
        .map(|contexts| versions(contexts, rules))
        .collect()
}

/// The alleles of every gene (their numbers), in the order of the
/// database.
fn genes_of(db: &[Allele]) -> Vec<(&str, Vec<usize>)> {
    let mut genes: Vec<(&str, Vec<usize>)> = Vec::new();
    let mut gene_number: HashMap<&str, usize> = HashMap::new();
    for (a, allele) in db.iter().enumerate() {
        let gene = gene_of(&allele.name);
        let number = *gene_number.entry(gene).or_insert_with(|| {
            genes.push((gene, Vec::new()));
            genes.len() - 1
        });
        genes[number].1.push(a);
    }
    genes
}

/// Of every gene with an allele without flanks of its own: what the reads
/// show around any allele of the gene, if flanks are lent.
fn gene_versions(
    genes: &[(&str, Vec<usize>)],
    own: &[Vec<Version>],
    unchanged: &[Contexts],
    settings: &ExtensionSettings,
) -> Vec<Vec<Version>> {
    genes
        .par_iter()
        .map(|(_, members)| {
            if !settings.lend || members.iter().all(|&a| !own[a].is_empty()) {
                return Vec::new();
            }
            pooled(members, unchanged, &settings.versions)
        })
        .collect()
}

/// The alleles whose near reads are wanted: those still without flanks,
/// and, where flanks are lent, the other alleles of their genes. No
/// other allele needs the reads near it.
fn wanted_near(
    genes: &[(&str, Vec<usize>)],
    of_gene: &[Vec<Version>],
    own: &[Vec<Version>],
    tolerance: &[usize],
    lend: bool,
) -> Vec<bool> {
    let mut wanted = vec![false; own.len()];
    for (number, (_, members)) in genes.iter().enumerate() {
        if !of_gene[number].is_empty() {
            continue;
        }
        let some_without = members.iter().any(|&a| own[a].is_empty());
        for &a in members {
            let needed = if lend {
                some_without
            } else {
                own[a].is_empty()
            };
            wanted[a] = needed && tolerance[a] > 0;
        }
    }
    wanted
}

/// What the reads gave: the versions of every allele's own reads and of
/// its gene's, and what the reads near every allele show around it.
struct Found<'a> {
    own: &'a [Vec<Version>],
    of_gene: &'a [Vec<Version>],
    near: &'a [Contexts],
}

/// The flanks of an allele and where they come from; none for an allele
/// that got none.
type Chosen = Option<(Vec<Version>, Source)>;

/// The flanks of every allele from the first of the ways 1 to 3 that
/// gives any: its own reads, its gene, the reads near it, the reads
/// near its gene.
fn first_way(
    genes: &[(&str, Vec<usize>)],
    found: &Found,
    settings: &ExtensionSettings,
) -> Vec<Chosen> {
    let rules = &settings.versions;
    let near = versions_of_each(found.near, rules);
    let of_gene_near: Vec<Vec<Version>> = genes
        .par_iter()
        .map(|(_, members)| {
            if !settings.lend {
                return Vec::new();
            }
            pooled(members, found.near, rules)
        })
        .collect();

    let mut flanks: Vec<Chosen> = vec![None; near.len()];
    for (number, (_, members)) in genes.iter().enumerate() {
        for &a in members {
            let ways = [
                (&found.own[a], Source::Reads),
                (&found.of_gene[number], Source::Gene),
                (&near[a], Source::NearReads),
                (&of_gene_near[number], Source::GeneNearReads),
            ];
            flanks[a] = ways
                .into_iter()
                .find(|(found, _)| !found.is_empty())
                .map(|(found, source)| (found.clone(), source));
        }
    }
    flanks
}

/// Of every gene with alleles that have no flanks: the alleles without
/// take the version most reads show around the nearest relative of the
/// first of them, among the alleles the reads gave flanks.
fn lend_from_relatives(db: &[Allele], genes: &[(&str, Vec<usize>)], flanks: &mut [Chosen]) {
    let with_flanks: Vec<usize> = (0..flanks.len()).filter(|&a| flanks[a].is_some()).collect();
    // Of every gene with alleles that have none: the first of them.
    let without: Vec<(usize, &Vec<usize>)> = genes
        .iter()
        .filter_map(|(_, members)| {
            let first = members.iter().copied().find(|&a| flanks[a].is_none())?;
            Some((first, members))
        })
        .collect();
    let relatives: Vec<Option<usize>> = without
        .par_iter()
        .map(|(first, _)| nearest_relative(db, *first, &with_flanks))
        .collect();
    let mut lent: Vec<(usize, Version)> = Vec::new();
    for ((_, members), relative) in without.into_iter().zip(relatives) {
        // The version most reads show around the relative.
        let most = relative
            .and_then(|relative| flanks[relative].as_ref())
            .and_then(|(found, _)| found.first());
        let Some(version) = most.cloned() else {
            continue;
        };
        lent.extend(
            members
                .iter()
                .filter(|&&a| flanks[a].is_none())
                .map(|&a| (a, version.clone())),
        );
    }
    for (a, version) in lent {
        flanks[a] = Some((vec![version], Source::Relative));
    }
}

/// The alleles that reads enough hold unchanged, and that their own
/// gene still gave no flanks, each with the number of those reads.
fn without_agreement(
    db: &[Allele],
    watched: &[bool],
    flanks: &[Chosen],
    unchanged: &[Contexts],
) -> Vec<(String, usize)> {
    (0..db.len())
        .filter(|&a| !watched[a])
        .filter(|&a| match &flanks[a] {
            None => true,
            Some((_, source)) => *source == Source::Relative,
        })
        .filter_map(|a| {
            let reads = unchanged[a].reads();
            (reads >= u64::from(MIN_READS)).then(|| (db[a].name.clone(), reads as usize))
        })
        .collect()
}

/// The versions of the flanks that the alleles of a gene show together.
fn pooled(members: &[usize], contexts: &[Contexts], rules: &VersionSettings) -> Vec<Version> {
    let mut pool = Contexts::default();
    for &a in members {
        pool.add_all(&contexts[a]);
    }
    versions(&pool, rules)
}

/// The allele with flanks that is nearest to allele `of`: fewest
/// differences per base of the longer of the two, the first of the
/// database among equally near ones.
pub(super) fn nearest_relative(db: &[Allele], of: usize, with_flanks: &[usize]) -> Option<usize> {
    let sequence = db[of].sequence.as_bytes();
    // (differences, length of the longer, allele)
    let mut nearest: Option<(usize, usize, usize)> = None;
    for &other in with_flanks {
        let candidate = db[other].sequence.as_bytes();
        let longer = sequence.len().max(candidate.len());
        // Nearer than the nearest so far: d / longer < held / held_longer.
        let limit = match nearest {
            Some((held, held_longer, _)) => {
                let bound = held * longer;
                if bound == 0 {
                    continue;
                }
                (bound - 1) / held_longer
            }
            None => longer,
        };
        if let Some(distance) = levenshtein_within(sequence, candidate, limit) {
            nearest = Some((distance, longer, other));
        }
    }
    nearest.map(|(_, _, allele)| allele)
}
