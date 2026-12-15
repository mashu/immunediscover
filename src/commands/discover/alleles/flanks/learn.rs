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
    let n = db.len();
    // Targets `0..n` are the alleles, `n..2n` their reverse complements
    // (an allele that cannot be complemented is only searched forward).
    let targets: Vec<String> = db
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
        .map(|(allele, chance)| tolerance_of(allele.sequence.len(), settings.max_distance, *chance))
        .collect();
    let watched: Vec<bool> = chance.iter().map(|c| c.is_none_or(|l| l == 0)).collect();
    // A value of every allele, for every target.
    fn of_targets<T: Copy>(of_allele: &[T]) -> Vec<T> {
        of_allele.iter().chain(of_allele).copied().collect()
    }
    let both: Vec<bool> = of_targets(&watched);
    let locator = Locator::new(&targets, &of_targets(&tolerance), &both)?;

    let (before, after) = (settings.forward, settings.reverse);
    // The allele a target stands for, and what `read` shows around
    // `start..end`, written like the allele.
    let context = |read: &str, target: usize, start: usize, end: usize| {
        let prefix = &read[start.saturating_sub(before)..start];
        let suffix = &read[end..(end + after).min(read.len())];
        if target < n {
            return Some((target, Context::around(prefix, suffix)));
        }
        let allele = target - n;
        if targets[target] == targets[allele] {
            return None; // already counted as written
        }
        // What follows the match in the read precedes the allele, and
        // the other way round.
        let (prefix, suffix) = (
            reverse_complement(&read[end..(end + before).min(read.len())])?,
            reverse_complement(&read[start.saturating_sub(after)..start])?,
        );
        Some((allele, Context::around(&prefix, &suffix)))
    };

    // First, the reads that hold an allele unchanged.
    let mut seen: Vec<Seen> = vec![Seen::default(); n];
    let mut settled = Marks::default();
    pass(&mut |reads: &[&str]| {
        for chunk in reads.chunks(CHUNK) {
            let per_read: Vec<(Vec<Sighting>, bool)> = chunk
                .par_iter()
                .map_init(Scratch::default, |scratch, read| {
                    let read: &str = read;
                    let unchanged = locator.unchanged(read);
                    let mut found: Vec<Sighting> = Vec::new();
                    for hit in &unchanged {
                        if let Some((allele, context)) =
                            context(read, hit.target, hit.start, hit.end)
                        {
                            found.push((allele, context, Kind::Unchanged));
                        }
                    }
                    for hit in locator.neighbours(read, &unchanged, scratch) {
                        if let Some((allele, context)) =
                            context(read, hit.target, hit.start, hit.end)
                        {
                            found.push((allele, context, Kind::Beside));
                        }
                    }
                    // A read that holds an allele unchanged is a read of
                    // that allele and near no other; but a watched allele
                    // lies in reads of anything, by chance.
                    let settled = unchanged.iter().any(|hit| !both[hit.target]);
                    (found, settled)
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

    let rules = &settings.versions;
    // 1. What the reads that hold an allele unchanged show.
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

    // The alleles of every gene, in the order of the database.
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
    // 2. What the reads show around any allele of a gene. The reads of a
    // watched allele count only if they stood the test above.
    let of_gene: Vec<Vec<Version>> = genes
        .par_iter()
        .map(|(_, members)| {
            if !settings.lend || members.iter().all(|&a| !own[a].is_empty()) {
                return Vec::new();
            }
            let trusted = members
                .iter()
                .filter(|&&a| !watched[a] || !own[a].is_empty())
                .map(|&a| &seen[a].unchanged);
            pooled(trusted, rules)
        })
        .collect();

    // 3. The reads near the alleles that are still without flanks, and,
    // where flanks are lent, near the other alleles of their genes. No
    // other allele needs the reads near it.
    let mut wanted = vec![false; n];
    for (number, (_, members)) in genes.iter().enumerate() {
        if !of_gene[number].is_empty() {
            continue;
        }
        let some_without = members.iter().any(|&a| own[a].is_empty());
        for &a in members {
            let needed = if settings.lend {
                some_without
            } else {
                own[a].is_empty()
            };
            wanted[a] = needed && tolerance[a] > 0;
        }
    }
    let mut notes: Vec<Note> = Vec::new();
    let mut near_reads = 0usize;
    if locator.has_tolerance() && wanted.iter().any(|&w| w) {
        notes.extend(what_is_not_looked_for(db, &wanted, &chance, settings));
        let wanted: Vec<bool> = of_targets(&wanted);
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
                            .filter_map(|hit| context(read, hit.target, hit.start, hit.end))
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
    }
    let near: Vec<Vec<Version>> = (0..n)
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

    let mut flanks: Vec<Option<(Vec<Version>, Source)>> = vec![None; n];
    for (number, (_, members)) in genes.iter().enumerate() {
        for &a in members {
            let ways = [
                (&own[a], Source::Reads),
                (&of_gene[number], Source::Gene),
                (&near[a], Source::NearReads),
                (&of_gene_near[number], Source::GeneNearReads),
            ];
            flanks[a] = ways
                .into_iter()
                .find(|(found, _)| !found.is_empty())
                .map(|(found, source)| (found.clone(), source));
        }
    }
    // 4. What is still without takes the flanks of its nearest relative
    // among the alleles the reads gave flanks.
    if settings.lend {
        let with_flanks: Vec<usize> = (0..n).filter(|&a| flanks[a].is_some()).collect();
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

    // The alleles that reads enough hold unchanged, and that their own
    // gene still gave no flanks.
    let no_agreement: Vec<(String, usize)> = (0..n)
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
        .collect();

    let mut result = Flanks {
        errors_of_others,
        no_agreement,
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
