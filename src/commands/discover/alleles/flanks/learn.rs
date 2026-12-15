//! Learning the flanks of the alleles from the reads ([`learn_flanks`]).

use std::collections::HashMap;

use rayon::prelude::*;

use super::locate::{Locator, Scratch};
use super::versions::{reads_in, versions, Context, Contexts, Version, VersionSettings, MIN_READS};
use super::{tolerance_of, ExtensionSettings, Flanks, Source, Subject, ERROR_RATIO};
use crate::align::chance::ChanceLimits;
use crate::commands::discover::alleles::messages::flanks::*;
use crate::commands::discover::alleles::plate::changed_while_running;
use crate::commands::discover::alleles::said::Note;
use crate::distance::levenshtein_within;
use crate::error::Result;
use crate::seq::dna::reverse_complement;
use crate::seq::{gene_of, Allele};

const CHUNK: usize = 50_000;

/// What the reads show around one allele.
#[derive(Debug, Clone, Default)]
struct Seen {
    /// Reads that hold the allele unchanged.
    unchanged: Contexts,
    /// Reads that hold no allele unchanged and are nearest to this one.
    near: Contexts,
    /// Places one difference from the allele, if it is watched.
    beside: Contexts,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Unchanged,
    Beside,
}

/// An allele met in a read: its number, the bases around it and how it
/// was met.
type Sighting = (usize, Context, Kind);

/// Which reads of a table hold an allele unchanged: one bit for a read.
#[derive(Debug, Default)]
struct Marks {
    bits: Vec<u64>,
    reads: usize,
}

impl Marks {
    fn push(&mut self, mark: bool) {
        let (word, bit) = (self.reads / 64, self.reads % 64);
        if word == self.bits.len() {
            self.bits.push(0);
        }
        self.bits[word] |= u64::from(mark) << bit;
        self.reads += 1;
    }

    /// The mark of a read; none for a read that was not pushed.
    fn of(&self, read: usize) -> bool {
        self.bits
            .get(read / 64)
            .is_some_and(|word| word >> (read % 64) & 1 == 1)
    }
}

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
    mut pass: impl FnMut(&mut dyn FnMut(&[&str]) -> Result<()>) -> Result<()>,
) -> Result<Flanks> {
    let targets = Targets::new(db, settings);
    let locator = targets.locator()?;
    // First, the reads that hold an allele unchanged.
    let (mut seen, settled) = see_unchanged(&targets, &locator, &mut pass)?;

    let rules = &settings.versions;
    // 1. What the reads that hold an allele unchanged show.
    let (own, errors_of_others) = own_versions(db, &seen, &targets.watched, rules);
    // 2. What the reads show around any allele of a gene.
    let genes = genes_of(db);
    let of_gene = gene_versions(&genes, &own, &seen, &targets.watched, settings);

    // 3. The reads near the alleles that are still without flanks.
    let wanted = wanted_near(&genes, &of_gene, &own, &targets.tolerance, settings.lend);
    let mut notes: Vec<Note> = Vec::new();
    let mut near_reads = 0usize;
    if locator.has_tolerance() && wanted.iter().any(|&w| w) {
        notes.extend(what_is_not_looked_for(
            db,
            &wanted,
            &targets.chance,
            settings,
        ));
        let near = Near {
            wanted: &wanted,
            settled: &settled,
        };
        near_reads = see_near(&targets, &locator, &near, &mut seen, &mut pass)?;
    }
    let found = Found {
        own: &own,
        of_gene: &of_gene,
        seen: &seen,
    };
    let mut flanks = first_way(&genes, &found, settings);
    // 4. What is still without takes the flanks of its nearest relative
    // among the alleles the reads gave flanks.
    if settings.lend {
        lend_from_relatives(db, &genes, &mut flanks);
    }

    let mut result = Flanks {
        errors_of_others,
        no_agreement: without_agreement(db, &targets.watched, &flanks, &seen),
        ..Flanks::default()
    };
    for (allele, found) in db.iter().zip(&flanks) {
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
    notes.extend(what_was_learned(db, &result, near_reads, settings));
    result.notes = notes;
    Ok(result)
}

/// A value of every allele, for every target ([`Targets`]).
fn of_targets<T: Copy>(of_allele: &[T]) -> Vec<T> {
    of_allele.iter().chain(of_allele).copied().collect()
}

/// What is looked for in the reads: every allele as it is written and
/// reverse-complemented, and how near a read must be to count.
struct Targets {
    /// Targets `0..n` are the alleles, `n..2n` their reverse complements
    /// (an allele that cannot be complemented is only searched forward).
    sequences: Vec<String>,
    /// The number of alleles (`n`).
    alleles: usize,
    /// Of every allele: the differences chance allows at its length.
    chance: Vec<Option<usize>>,
    /// Of every allele: the most differences at which a read counts for
    /// it ([`tolerance_of`]).
    tolerance: Vec<usize>,
    /// Of every allele: whether it is watched (chance allows it no
    /// difference).
    watched: Vec<bool>,
    /// Of every target: whether its allele is watched.
    both: Vec<bool>,
    /// The bases looked at before and after an allele.
    before: usize,
    after: usize,
}

impl Targets {
    fn new(db: &[Allele], settings: &ExtensionSettings) -> Targets {
        let sequences: Vec<String> = db
            .iter()
            .map(|a| a.sequence.clone())
            .chain(
                db.iter()
                    .map(|a| reverse_complement(&a.sequence).unwrap_or_else(|| a.sequence.clone())),
            )
            .collect();
        let mut limits = ChanceLimits::default();
        let chance: Vec<Option<usize>> = db.iter().map(|a| limits.of(a.sequence.len())).collect();
        let tolerance: Vec<usize> = db
            .iter()
            .zip(&chance)
            .map(|(allele, chance)| {
                tolerance_of(allele.sequence.len(), settings.max_distance, *chance)
            })
            .collect();
        let watched: Vec<bool> = chance.iter().map(|c| c.is_none_or(|l| l == 0)).collect();
        Targets {
            sequences,
            alleles: db.len(),
            both: of_targets(&watched),
            chance,
            tolerance,
            watched,
            before: settings.forward,
            after: settings.reverse,
        }
    }

    fn locator(&self) -> Result<Locator<'_>> {
        Locator::new(&self.sequences, &of_targets(&self.tolerance), &self.both)
    }

    /// The allele a target stands for, and what `read` shows around
    /// `start..end`, written like the allele.
    fn context(
        &self,
        read: &str,
        target: usize,
        start: usize,
        end: usize,
    ) -> Option<(usize, Context)> {
        let (n, before, after) = (self.alleles, self.before, self.after);
        let prefix = &read[start.saturating_sub(before)..start];
        let suffix = &read[end..(end + after).min(read.len())];
        if target < n {
            return Some((target, Context::around(prefix, suffix)));
        }
        let allele = target - n;
        if self.sequences[target] == self.sequences[allele] {
            return None; // already counted as written
        }
        // What follows the match in the read precedes the allele, and
        // the other way round.
        let (prefix, suffix) = (
            reverse_complement(&read[end..(end + before).min(read.len())])?,
            reverse_complement(&read[start.saturating_sub(after)..start])?,
        );
        Some((allele, Context::around(&prefix, &suffix)))
    }
}

/// What the reads that hold an allele unchanged show around it, and
/// around the places one difference from a watched allele; which reads
/// hold an allele unchanged.
fn see_unchanged(
    targets: &Targets,
    locator: &Locator,
    pass: &mut impl FnMut(&mut dyn FnMut(&[&str]) -> Result<()>) -> Result<()>,
) -> Result<(Vec<Seen>, Marks)> {
    let mut seen: Vec<Seen> = vec![Seen::default(); targets.alleles];
    let mut settled = Marks::default();
    pass(&mut |reads: &[&str]| {
        for chunk in reads.chunks(CHUNK) {
            let per_read: Vec<(Vec<Sighting>, bool)> = chunk
                .par_iter()
                .map_init(Scratch::default, |scratch, read| {
                    sightings(targets, locator, read, scratch)
                })
                .collect();
            for (found, is_settled) in per_read {
                settled.push(is_settled);
                for (allele, context, kind) in found {
                    let contexts = match kind {
                        Kind::Unchanged => &mut seen[allele].unchanged,
                        Kind::Beside => &mut seen[allele].beside,
                    };
                    *contexts.entry(context).or_default() += 1;
                }
            }
        }
        Ok(())
    })?;
    Ok((seen, settled))
}

/// The alleles a read holds unchanged, and the places one difference
/// from a watched allele, with what the read shows around them; and
/// whether the read is settled: it holds an allele unchanged that is not
/// watched.
fn sightings(
    targets: &Targets,
    locator: &Locator,
    read: &str,
    scratch: &mut Scratch,
) -> (Vec<Sighting>, bool) {
    let unchanged = locator.unchanged(read);
    let mut found: Vec<Sighting> = Vec::new();
    for hit in &unchanged {
        if let Some((allele, context)) = targets.context(read, hit.target, hit.start, hit.end) {
            found.push((allele, context, Kind::Unchanged));
        }
    }
    for hit in locator.neighbours(read, &unchanged, scratch) {
        if let Some((allele, context)) = targets.context(read, hit.target, hit.start, hit.end) {
            found.push((allele, context, Kind::Beside));
        }
    }
    // A read that holds an allele unchanged is a read of
    // that allele and near no other; but a watched allele
    // lies in reads of anything, by chance.
    let settled = unchanged.iter().any(|hit| !targets.both[hit.target]);
    (found, settled)
}

/// The versions of the flanks of every allele in the reads that hold it
/// unchanged, and the names of the watched alleles whose reads were
/// taken for reads of another sequence with an error.
fn own_versions(
    db: &[Allele],
    seen: &[Seen],
    watched: &[bool],
    rules: &VersionSettings,
) -> (Vec<Vec<Version>>, Vec<String>) {
    let n = db.len();
    let mut errors_of_others = Vec::new();
    let own: Vec<Vec<Version>> = (0..n)
        .into_par_iter()
        .map(|a| {
            let mut found = versions(&seen[a].unchanged, rules);
            if watched[a] {
                found.retain(|version| {
                    let beside = reads_in(version, &seen[a].beside, rules.max_variation);
                    u64::from(version.reads) * ERROR_RATIO >= beside
                });
            }
            found
        })
        .collect();
    for a in 0..n {
        if watched[a] && own[a].is_empty() && !versions(&seen[a].unchanged, rules).is_empty() {
            errors_of_others.push(db[a].name.clone());
        }
    }
    (own, errors_of_others)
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
/// show around any allele of the gene, if flanks are lent. The reads of
/// a watched allele count only if they stood the test of
/// [`own_versions`].
fn gene_versions(
    genes: &[(&str, Vec<usize>)],
    own: &[Vec<Version>],
    seen: &[Seen],
    watched: &[bool],
    settings: &ExtensionSettings,
) -> Vec<Vec<Version>> {
    genes
        .par_iter()
        .map(|(_, members)| {
            if !settings.lend || members.iter().all(|&a| !own[a].is_empty()) {
                return Vec::new();
            }
            let trusted = members
                .iter()
                .filter(|&&a| !watched[a] || !own[a].is_empty())
                .map(|&a| &seen[a].unchanged);
            pooled(trusted, &settings.versions)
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

/// What the second pass looks for: the alleles whose near reads are
/// wanted, and the reads that are settled already.
struct Near<'a> {
    wanted: &'a [bool],
    settled: &'a Marks,
}

/// What the reads that hold no allele unchanged show around the wanted
/// allele they are nearest to; returns the number of such reads.
fn see_near(
    targets: &Targets,
    locator: &Locator,
    near: &Near,
    seen: &mut [Seen],
    pass: &mut impl FnMut(&mut dyn FnMut(&[&str]) -> Result<()>) -> Result<()>,
) -> Result<usize> {
    let mut near_reads = 0usize;
    let wanted: Vec<bool> = of_targets(near.wanted);
    let settled = near.settled;
    let mut first = 0usize;
    pass(&mut |reads: &[&str]| {
        if first + reads.len() > settled.reads {
            return Err(changed_while_running());
        }
        for chunk in reads.chunks(CHUNK) {
            let per_read: Vec<Vec<(usize, Context)>> = chunk
                .par_iter()
                .enumerate()
                .map_init(Scratch::default, |scratch, (at, read)| {
                    let read: &str = read;
                    if settled.of(first + at) {
                        return Vec::new();
                    }
                    locator
                        .nearest(read, &wanted, scratch)
                        .into_iter()
                        .filter_map(|hit| targets.context(read, hit.target, hit.start, hit.end))
                        .collect()
                })
                .collect();
            first += chunk.len();
            for found in per_read {
                near_reads += usize::from(!found.is_empty());
                for (allele, context) in found {
                    *seen[allele].near.entry(context).or_default() += 1;
                }
            }
        }
        Ok(())
    })?;
    if first != settled.reads {
        return Err(changed_while_running());
    }
    Ok(near_reads)
}

/// What the reads gave: the versions of every allele's own reads and of
/// its gene's, and what the reads show around every allele.
struct Found<'a> {
    own: &'a [Vec<Version>],
    of_gene: &'a [Vec<Version>],
    seen: &'a [Seen],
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
    let (seen, rules) = (found.seen, &settings.versions);
    let near: Vec<Vec<Version>> = (0..seen.len())
        .into_par_iter()
        .map(|a| versions(&seen[a].near, rules))
        .collect();
    let of_gene_near: Vec<Vec<Version>> = genes
        .par_iter()
        .map(|(_, members)| {
            if !settings.lend {
                return Vec::new();
            }
            pooled(members.iter().map(|&a| &seen[a].near), rules)
        })
        .collect();

    let mut flanks: Vec<Chosen> = vec![None; seen.len()];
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
    seen: &[Seen],
) -> Vec<(String, usize)> {
    (0..db.len())
        .filter(|&a| !watched[a])
        .filter(|&a| match &flanks[a] {
            None => true,
            Some((_, source)) => *source == Source::Relative,
        })
        .filter_map(|a| {
            let reads: usize = seen[a]
                .unchanged
                .values()
                .map(|&reads| reads as usize)
                .sum();
            (reads >= MIN_READS as usize).then(|| (db[a].name.clone(), reads))
        })
        .collect()
}

/// The versions of the flanks that several alleles show together.
fn pooled<'a>(
    contexts: impl Iterator<Item = &'a Contexts>,
    rules: &VersionSettings,
) -> Vec<Version> {
    let mut pool = Contexts::new();
    for of_allele in contexts {
        for (context, &reads) in of_allele {
            *pool.entry(context.clone()).or_default() += reads;
        }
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
