//! The flanks of the alleles: what the reads show before and after them.
//!
//! An allele is never looked for by itself. It is looked for together
//! with the bases the reads show around it, which says where it starts
//! and ends, and, for a short allele, that the place is its gene at all:
//! a D allele of sixteen bases lies somewhere in most reads by chance,
//! the same allele between its recombination signals does not.
//!
//! Every allele comes by its flanks in the first of these ways that
//! gives any:
//!
//! 1. **Its own reads.** The reads that hold the allele unchanged are
//!    sorted into versions of its flanks ([`super::versions`]).
//! 2. **Its gene.** The versions over the reads that hold any allele of
//!    its gene unchanged: an allele that no donor of the plate carries
//!    lies where the other alleles of its gene lie.
//! 3. **Reads that are near it.** A read that holds no allele unchanged
//!    counts for the allele nearest to it ([`super::locate`]), within
//!    [`ExtensionSettings::max_distance`] and within what chance allows
//!    for an allele of that length. Then, again, the reads near the
//!    other alleles of its gene.
//! 4. **Its nearest relative.** The flanks most reads show around the
//!    allele that is nearest in sequence, among the alleles the reads
//!    gave flanks, to the first allele of the gene that has none.
//!
//! Ways 2 and 4 lend an allele flanks that no read was seen to give it;
//! they can be switched off ([`ExtensionSettings::lend`]). An allele
//! without flanks is not searched.
//!
//! An entry that is a piece of a longer entry of its gene
//! ([`super::pieces`]) learns nothing from the reads: what follows it in
//! a read is the gene, which the longer entry shows to go on, and not a
//! flank. No read is looked at for it, so a read that holds it counts
//! for what it shows of the whole gene. The piece takes the flanks of
//! its gene, where flanks are lent, like any allele that the reads gave
//! none.
//!
//! Reads that hold an allele unchanged but agree on no bases beside it
//! (reads cut to the gene, or reads in which every molecule has other
//! bases there) give it no flanks either. Such an allele is named
//! ([`Flanks::no_agreement`]): the flanks of another gene need not fit
//! its reads, and what helps is a run without flanks.
//!
//! **What guards the flanks.** A flank learned from reads that do not
//! show the allele is a flank of something else, so the reads that count
//! are limited by what chance can do ([`crate::align::chance`]):
//!
//! * A read near an allele counts only with one difference fewer than
//!   chance allows at the length of the allele. One sequencing error in
//!   a read of another sequence does then not bring it within reach.
//! * An allele so short that a single error can turn another sequence
//!   into it (chance allows it no difference) is *watched*: the reads
//!   that hold it unchanged in some flanks count only if the reads that
//!   show, in the same flanks, a sequence one difference away are not
//!   more than [`ERROR_RATIO`] times as many. Otherwise they are those
//!   reads with an error, and say nothing about where the allele lies.
//!
//! The result does not depend on the order of the reads.

use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::Path;

use rayon::prelude::*;

use super::locate::{Locator, Scratch};
use super::plate::changed_while_running;
use super::said::Note;
use super::versions::{reads_in, versions, Context, Contexts, Version, VersionSettings, MIN_READS};
use super::{first_names, numbered};
use crate::align::chance::ChanceLimits;
use crate::distance::levenshtein_within;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress;
use crate::io::tsv::{read_table, write_tsv, ReadOptions};
use crate::logging::with_thousands;
use crate::seq::dna::reverse_complement;
use crate::seq::{gene_of, Allele};

const CHUNK: usize = 50_000;

/// A read near an allele counts, unless told otherwise, with one
/// difference in so many bases of the allele.
pub const BASES_PER_DIFFERENCE: usize = 20;

/// A read further from an allele than one difference in so many of its
/// bases is not looked for, whatever is asked for. The search cuts an
/// allele into one piece more than the differences allowed and looks for
/// the pieces unchanged ([`super::locate`]). Pieces shorter than this
/// lie in every read by chance, and every read then has to be laid
/// against every allele: on the example plate the search took 1 s with
/// one difference in 10 bases and 238 s with one in 7.
pub const FEWEST_BASES_PER_DIFFERENCE: usize = 10;

/// The most differences at which a read that holds no allele unchanged
/// counts for an allele of `length` bases: what was asked for (one
/// difference in [`BASES_PER_DIFFERENCE`] bases if nothing was), never
/// more than one difference in [`FEWEST_BASES_PER_DIFFERENCE`] bases,
/// and one fewer than chance allows at that length (`chance`; none
/// where chance allows nothing).
fn tolerance_of(length: usize, asked: Option<usize>, chance: Option<usize>) -> usize {
    asked
        .unwrap_or(length / BASES_PER_DIFFERENCE)
        .min(length / FEWEST_BASES_PER_DIFFERENCE)
        .min(within_chance(chance))
}

/// One difference fewer than chance produces (`chance`); none where
/// chance allows nothing.
fn within_chance(chance: Option<usize>) -> usize {
    chance.map_or(0, |limit| limit.saturating_sub(1))
}

/// Whether reads near an allele of `length` bases are looked for with
/// fewer differences than were asked for because more is not looked for
/// ([`FEWEST_BASES_PER_DIFFERENCE`]), and not because chance allows no
/// more.
fn held_back(length: usize, asked: Option<usize>, chance: Option<usize>) -> bool {
    asked.is_some_and(|asked| {
        asked.min(within_chance(chance)) > length / FEWEST_BASES_PER_DIFFERENCE
    })
}

/// Reads that hold a watched allele unchanged are taken for reads of
/// another sequence with an error when that sequence has more than this
/// many times their number, in the same flanks. One given error is seen
/// in about one read of a thousand; a second allele of a gene in far
/// more than one of fifty.
pub const ERROR_RATIO: u64 = 50;

/// How the flanks of the alleles are learned.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtensionSettings {
    /// Bases taken before an allele.
    pub forward: usize,
    /// Bases taken after an allele.
    pub reverse: usize,
    /// Largest number of differences at which a read that holds no allele
    /// unchanged still counts for the allele nearest to it. `None`: one
    /// difference in [`BASES_PER_DIFFERENCE`] bases of the allele. Never
    /// more than one difference in [`FEWEST_BASES_PER_DIFFERENCE`] bases,
    /// and never more than chance allows.
    pub max_distance: Option<usize>,
    /// How the reads of an allele are sorted into versions of its flanks.
    pub versions: VersionSettings,
    /// Give an allele that the reads gave no flanks those of its gene,
    /// or of its nearest relative.
    pub lend: bool,
}

/// How an allele came by its flanks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Source {
    /// Reads hold it unchanged.
    Reads,
    /// Reads hold another allele of its gene unchanged.
    Gene,
    /// Reads that hold no allele unchanged are nearest to it.
    NearReads,
    /// Such reads are nearest to another allele of its gene.
    GeneNearReads,
    /// Its nearest relative in another gene has flanks.
    Relative,
    /// The run records no flanks.
    NoFlanks,
}

impl Source {
    const ALL: [Source; 6] = [
        Source::Reads,
        Source::Gene,
        Source::NearReads,
        Source::GeneNearReads,
        Source::Relative,
        Source::NoFlanks,
    ];

    /// The word written to the table of flanks.
    pub fn word(self) -> &'static str {
        match self {
            Source::Reads => "reads",
            Source::Gene => "gene",
            Source::NearReads => "near reads",
            Source::GeneNearReads => "near reads of the gene",
            Source::Relative => "relative",
            Source::NoFlanks => "none",
        }
    }

    fn of_word(word: &str) -> Option<Source> {
        Source::ALL.into_iter().find(|source| source.word() == word)
    }
}

/// An allele in one version of its flanks: one sequence of the search
/// database.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Subject {
    /// The name in the search database: the name of the allele, `.f` and
    /// the number of the version.
    pub name: String,
    /// The name of the allele.
    pub allele: String,
    pub prefix: String,
    pub suffix: String,
    /// Number of reads that show these flanks (around the allele itself,
    /// its gene or its relative).
    pub reads: u32,
    pub source: Source,
}

impl Subject {
    fn new(allele: &Allele, number: usize, version: &Version, source: Source) -> Self {
        Subject {
            name: format!("{}.f{number}", allele.name),
            allele: allele.name.clone(),
            prefix: version.prefix.clone(),
            suffix: version.suffix.clone(),
            reads: version.reads,
            source,
        }
    }

    /// `prefix + allele + suffix`.
    pub fn sequence(&self, allele: &str) -> String {
        format!("{}{allele}{}", self.prefix, self.suffix)
    }
}

/// The alleles with their flanks, and what there is to say about how
/// they were found.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Flanks {
    /// In the order of the alleles; the versions of one allele follow
    /// one another, the one with most reads first.
    pub subjects: Vec<Subject>,
    /// Names of the alleles that are not searched: nothing gave them
    /// flanks.
    pub left_out: Vec<String>,
    /// Names of the watched alleles whose own reads were taken for reads
    /// of another sequence with an error.
    pub errors_of_others: Vec<String>,
    /// The alleles that at least [`MIN_READS`] reads hold unchanged and
    /// that are nonetheless searched with the flanks of another gene, or
    /// not at all: the reads that hold one of them do not agree on the
    /// bases beside it. Each with the number of those reads. A read that
    /// holds an allele so short that it lies in reads by chance says
    /// nothing, so such alleles are not among them.
    pub no_agreement: Vec<(String, usize)>,
    /// What there is to say about how the flanks were found, in the
    /// order in which it is said.
    pub notes: Vec<Note>,
}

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

/// The subjects of a run that records no flanks: every allele by itself.
pub fn without_flanks(db: &[Allele]) -> Flanks {
    let bare = Version {
        prefix: String::new(),
        suffix: String::new(),
        reads: 0,
    };
    Flanks {
        subjects: db
            .iter()
            .map(|allele| Subject::new(allele, 1, &bare, Source::NoFlanks))
            .collect(),
        notes: vec![Note::info(
            "No flanks asked for (--flank-before 0 --flank-after 0): the alleles are searched as they are",
        )],
        ..Flanks::default()
    }
}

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

/// Learn the flanks of every allele from the reads. `is_piece` says of
/// every allele whether it is a piece of a longer entry of its gene
/// ([`super::pieces`]): such an allele learns nothing from the reads.
///
/// The reads come in portions. `pass` goes through all reads once: it is
/// given a function to call with every portion. It is called a second
/// time, and must then give the same reads in the same order, when some
/// alleles are to be learned from the reads near them: which alleles
/// those are is known only when every read was seen once.
pub fn learn_flanks(
    db: &[Allele],
    is_piece: &[bool],
    settings: &ExtensionSettings,
    mut pass: impl FnMut(&mut dyn FnMut(&[&str]) -> Result<()>) -> Result<()>,
) -> Result<Flanks> {
    let n = db.len();
    // The alleles that are looked for in the reads: all but the pieces.
    let learners: Vec<usize> = (0..n)
        .filter(|&a| !is_piece.get(a).copied().unwrap_or(false))
        .collect();
    let learns = |a: usize| learners.binary_search(&a).is_ok();
    let m = learners.len();
    // Targets `0..m` are these alleles, `m..2m` their reverse complements
    // (an allele that cannot be complemented is only searched forward).
    let targets: Vec<String> = learners
        .iter()
        .map(|&a| db[a].sequence.clone())
        .chain(learners.iter().map(|&a| {
            reverse_complement(&db[a].sequence).unwrap_or_else(|| db[a].sequence.clone())
        }))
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
    fn of_targets<T: Copy>(of_allele: &[T], learners: &[usize]) -> Vec<T> {
        let once = learners.iter().map(|&a| of_allele[a]);
        once.clone().chain(once).collect()
    }
    let both: Vec<bool> = of_targets(&watched, &learners);
    let locator = Locator::new(&targets, &of_targets(&tolerance, &learners), &both)?;

    let (before, after) = (settings.forward, settings.reverse);
    // The allele a target stands for, and what `read` shows around
    // `start..end`, written like the allele.
    let context = |read: &str, target: usize, start: usize, end: usize| {
        let prefix = &read[start.saturating_sub(before)..start];
        let suffix = &read[end..(end + after).min(read.len())];
        if target < m {
            return Some((learners[target], Context::around(prefix, suffix)));
        }
        let forward = target - m;
        let allele = learners[forward];
        if targets[target] == targets[forward] {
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
            wanted[a] = needed && tolerance[a] > 0 && learns(a);
        }
    }
    let mut notes: Vec<Note> = Vec::new();
    let mut near_reads = 0usize;
    if locator.has_tolerance() && wanted.iter().any(|&w| w) {
        notes.extend(what_is_not_looked_for(db, &wanted, &chance, settings));
        let wanted: Vec<bool> = of_targets(&wanted, &learners);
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
        // A piece stands for its gene only where every allele without
        // flanks is one, which the longest entry of a gene never is.
        let without: Vec<(usize, &Vec<usize>)> = genes
            .iter()
            .filter_map(|(_, members)| {
                let bare = || members.iter().copied().filter(|&a| flanks[a].is_none());
                let first = bare().find(|&a| learns(a)).or_else(|| bare().next())?;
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
fn nearest_relative(db: &[Allele], of: usize, with_flanks: &[usize]) -> Option<usize> {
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

/// The first names of a list, for a message.
fn names(alleles: &[String]) -> String {
    first_names(alleles, 8, ", ")
}

/// What there is to say when reads are looked for with fewer differences
/// than were asked for, because the search would not end: for the
/// alleles that need reads near them and are held to one difference in
/// [`FEWEST_BASES_PER_DIFFERENCE`] bases.
fn what_is_not_looked_for(
    db: &[Allele],
    wanted: &[bool],
    chance: &[Option<usize>],
    settings: &ExtensionSettings,
) -> Option<Note> {
    let asked = settings.max_distance?;
    let held: Vec<usize> = (0..db.len())
        .filter(|&a| wanted[a] && held_back(db[a].sequence.len(), Some(asked), chance[a]))
        .collect();
    // The longest of them, and of equally long ones the first.
    let longest = *held
        .iter()
        .max_by_key(|&&a| (db[a].sequence.len(), std::cmp::Reverse(a)))?;
    Some(Note::warning(format!(
        "--flank-max-distance {asked} is more than is looked for. A read that holds no allele unchanged counts for an allele with at most one difference in {FEWEST_BASES_PER_DIFFERENCE} of its bases: {} for {} (alleles held to fewer differences than {asked}: {}). Looking for more would take hours. If the reads of a gene are further from all its alleles than that, the gene takes the flanks of another gene and its reads are named below among those whose flanks could not be cut off: it needs a database that is nearer to the donors",
        db[longest].sequence.len() / FEWEST_BASES_PER_DIFFERENCE,
        db[longest].name,
        with_thousands(held.len()),
    )))
}

/// What there is to say about how the alleles came by their flanks.
fn what_was_learned(
    db: &[Allele],
    flanks: &Flanks,
    near_reads: usize,
    settings: &ExtensionSettings,
) -> Vec<Note> {
    let mut notes: Vec<Note> = Vec::new();
    let mut alleles: HashMap<Source, usize> = HashMap::new();
    let mut versions = 0usize;
    for subject in &flanks.subjects {
        if subject.name.ends_with(".f1") {
            *alleles.entry(subject.source).or_default() += 1;
        } else {
            versions += 1;
        }
    }
    let count = |source: Source| alleles.get(&source).copied().unwrap_or(0);
    let own = count(Source::Reads);
    notes.push(Note::info(format!(
        "Flanks: {} of {} {} in the reads unchanged and {} the flanks the reads show",
        with_thousands(own),
        numbered(db.len(), "allele", "alleles"),
        if own == 1 { "is" } else { "are" },
        if own == 1 { "has" } else { "have" },
    )));
    if versions > 0 {
        notes.push(Note::info(format!(
            "  {} of the flanks {} searched as well (other bases around the same allele in part of its reads)",
            numbered(versions, "further version", "further versions"),
            if versions == 1 { "is" } else { "are" },
        )));
    }
    let near = count(Source::NearReads) + count(Source::GeneNearReads);
    if near > 0 {
        notes.push(Note::info(format!(
            "  {} of genes that no read holds unchanged {} ({})",
            numbered(near, "allele", "alleles"),
            if near == 1 {
                "has the flanks of the reads nearest to it"
            } else {
                "have the flanks of the reads nearest to them"
            },
            numbered(near_reads, "read", "reads")
        )));
    }
    let (gene, relative) = (count(Source::Gene), count(Source::Relative));
    if gene + relative > 0 {
        notes.push(Note::info(format!(
            "  {} that the reads gave no flanks {}, {} those of the allele nearest to them",
            numbered(gene, "allele", "alleles"),
            if gene == 1 {
                "takes those of the other alleles of its gene"
            } else {
                "take those of the other alleles of their gene"
            },
            with_thousands(relative)
        )));
    }
    if relative > 0 {
        // The genes are named: a gene of the plate that is among them is
        // one whose reads were not found, and nothing else would say so
        // where the reads of a short gene do not fit the flanks of
        // another gene at all.
        let lengths: HashMap<&str, usize> = db
            .iter()
            .map(|allele| (allele.name.as_str(), allele.sequence.len()))
            .collect();
        let mut limits = ChanceLimits::default();
        let mut looked_for: BTreeMap<&str, usize> = BTreeMap::new();
        for subject in &flanks.subjects {
            if subject.source != Source::Relative {
                continue;
            }
            let length = lengths.get(subject.allele.as_str()).copied().unwrap_or(0);
            let differences = tolerance_of(length, settings.max_distance, limits.of(length));
            let most = looked_for.entry(gene_of(&subject.allele)).or_insert(0);
            *most = (*most).max(differences);
        }
        let listed: Vec<String> = looked_for
            .iter()
            .map(|(gene, differences)| format!("{gene} ({differences})"))
            .collect();
        notes.push(Note::info(format!(
            "  {} of which no read shows an allele, unchanged or with the differences in brackets at most, {} the flanks of another gene: {}. A gene that is not on the plate is rightly among them. A gene that is on the plate, in alleles further from the database than that, is found only where the flanks of the other gene fit its reads, and a short gene (D) then not at all: --flank-max-distance looks for reads with more differences",
            numbered(looked_for.len(), "gene", "genes"),
            if looked_for.len() == 1 { "takes" } else { "take" },
            names(&listed)
        )));
    }
    // When nothing can be searched the run ends, and says this then.
    if !flanks.no_agreement.is_empty() && !flanks.subjects.is_empty() {
        let then = if settings.lend {
            "Such an allele takes the flanks of the allele of another gene that is nearest to it, which need not fit its reads: the reads are matched, and those whose flanks cannot be cut off are counted below."
        } else {
            "Such an allele is not searched (--no-borrowed-flanks)."
        };
        notes.push(Note::warning(format!(
            "{} {then} If the reads have no bases beside the gene that are the same in every read (reads cut to the gene), search such alleles as they are, in a run of their own: {AS_THEY_ARE}",
            no_agreement_message(&flanks.no_agreement)
        )));
    }
    if !flanks.errors_of_others.is_empty() {
        let one = flanks.errors_of_others.len() == 1;
        notes.push(Note::info(format!(
            "  The reads that hold {} unchanged are far fewer than reads that show a sequence one base away in the same place. They were taken for those reads with a sequencing error and not used: {}",
            if one { "this short allele" } else { "these short alleles" },
            names(&flanks.errors_of_others)
        )));
    }
    if !flanks.left_out.is_empty() {
        let one = flanks.left_out.len() == 1;
        let it = if one { "it" } else { "them" };
        let why = if settings.lend {
            format!("the reads gave {it} no flanks, and no allele has flanks to lend {it}")
        } else {
            format!("the reads gave {it} no flanks, and --no-borrowed-flanks keeps {it} from taking the flanks of other alleles")
        };
        notes.push(Note::info(format!(
            "  {} {} not searched ({why}): {}",
            numbered(flanks.left_out.len(), "allele", "alleles"),
            if one { "is" } else { "are" },
            names(&flanks.left_out)
        )));
    }
    notes
}

/// The options of a run that searches the alleles as they are, as every
/// message proposes them for reads that were cut to the gene. Such a
/// read ends where the allele ends, so the run cannot ask for bases
/// between the two (`--min-edge`, which the preset for D genes sets).
pub const AS_THEY_ARE: &str = "--flank-before 0 --flank-after 0 --min-edge 0 (a read that was cut to the gene ends where the allele ends, so --min-edge has to be 0)";

/// What the reads show of the alleles of `no_agreement`: that at least
/// [`MIN_READS`] reads hold each of them unchanged, and that these reads
/// do not agree on the bases beside it. The alleles with most reads are
/// named first.
pub fn no_agreement_message(no_agreement: &[(String, usize)]) -> String {
    let mut ordered: Vec<&(String, usize)> = no_agreement.iter().collect();
    ordered.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let listed: Vec<String> = ordered
        .iter()
        .map(|(name, reads)| format!("{name} ({})", numbered(*reads, "read", "reads")))
        .collect();
    let (alleles, hold) = match no_agreement.len() {
        1 => ("1 allele".to_string(), "it"),
        several => (
            format!("{} alleles", with_thousands(several)),
            "one of them",
        ),
    };
    format!(
        "Reads hold {alleles} unchanged, but the reads that hold {hold} do not agree on the bases beside it: no {MIN_READS} of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: {}.",
        names(&listed),
    )
}

/// Write the search database (FASTA) and the table of its flanks.
pub fn save_subjects(
    subjects: &[Subject],
    db: &[Allele],
    fasta: &Path,
    table: &Path,
) -> Result<()> {
    let sequence_of: HashMap<&str, &str> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    let mut out = compress::create(fasta, false)?;
    for subject in subjects {
        let allele = sequence_of.get(subject.allele.as_str()).ok_or_else(|| {
            Error::invalid(format!(
                "The allele '{}' has flanks but is not among the known alleles",
                subject.allele
            ))
        })?;
        writeln!(out, ">{}\n{}", subject.name, subject.sequence(allele))
            .map_err(|e| Error::io(fasta, e))?;
    }
    out.finish()?;
    write_subjects(table, subjects)
}

/// Write the table of flanks: one row per sequence of the search
/// database.
pub fn write_subjects(path: &Path, subjects: &[Subject]) -> Result<()> {
    let table = Frame::from_columns([
        (
            "name",
            Column::from_strings(subjects.iter().map(|s| s.name.as_str())),
        ),
        (
            "allele",
            Column::from_strings(subjects.iter().map(|s| s.allele.as_str())),
        ),
        (
            "prefix",
            Column::from_strings(subjects.iter().map(|s| s.prefix.as_str())),
        ),
        (
            "suffix",
            Column::from_strings(subjects.iter().map(|s| s.suffix.as_str())),
        ),
        (
            "reads",
            Column::from_ints(subjects.iter().map(|s| i64::from(s.reads))),
        ),
        (
            "source",
            Column::from_strings(subjects.iter().map(|s| s.source.word())),
        ),
    ])?;
    write_tsv(path, &table)
}

/// Read a table of flanks.
pub fn load_subjects(path: &Path) -> Result<Vec<Subject>> {
    let options = ReadOptions::tsv()
        .text_column("name")
        .text_column("allele")
        .text_column("prefix")
        .text_column("suffix")
        .text_column("source");
    let table = read_table(path, &options)?;
    let text = |column: &str, row: usize| -> Result<String> {
        let value = table.value(row, column)?;
        Ok(if value.is_missing() {
            String::new()
        } else {
            value.text()
        })
    };
    let reads = table.ints("reads")?;
    let mut subjects = Vec::with_capacity(table.nrows());
    for (row, reads) in reads.iter().enumerate() {
        let source = text("source", row)?;
        subjects.push(Subject {
            name: text("name", row)?,
            allele: text("allele", row)?,
            prefix: text("prefix", row)?,
            suffix: text("suffix", row)?,
            reads: reads.unwrap_or(0).max(0) as u32,
            source: Source::of_word(&source).ok_or_else(|| {
                Error::parse(
                    path,
                    format!(
                        "the table of flanks names a source that is not known: '{source}'. Run again with --ignore-cache to write the table anew"
                    ),
                )
            })?,
        });
    }
    Ok(subjects)
}

#[cfg(test)]
mod tests {
    use super::*;

    const RULES: VersionSettings = VersionSettings {
        max_variation: 0.15,
        min_share: 0.05,
    };

    fn settings(flank: usize) -> ExtensionSettings {
        ExtensionSettings {
            forward: flank,
            reverse: flank,
            max_distance: None,
            versions: RULES,
            lend: true,
        }
    }

    /// Two genes of forty bases; `A` has two alleles one base apart.
    fn db() -> Vec<Allele> {
        vec![
            Allele::new("A*01", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATGCA"),
            Allele::new("A*02", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATCCA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ]
    }

    const BEFORE_A: &str = "ACGTTGCAAG";
    const AFTER_A: &str = "TTGACCATGG";
    const BEFORE_B: &str = "CCTGAAGTCC";
    const AFTER_B: &str = "GGATACTTGA";

    fn read(before: &str, allele: &str, after: &str) -> String {
        format!("TT{before}{allele}{after}GG")
    }

    /// The flanks of a database without pieces, from reads held at once.
    fn learn_flanks(
        db: &[Allele],
        reads: &[String],
        settings: &ExtensionSettings,
    ) -> Result<Flanks> {
        learn_with_pieces(db, &vec![false; db.len()], reads, settings)
    }

    fn learn_with_pieces(
        db: &[Allele],
        is_piece: &[bool],
        reads: &[String],
        settings: &ExtensionSettings,
    ) -> Result<Flanks> {
        let texts: Vec<&str> = reads.iter().map(String::as_str).collect();
        super::learn_flanks(db, is_piece, settings, |each| each(&texts))
    }

    fn flanks_of<'a>(flanks: &'a Flanks, allele: &str) -> Vec<(&'a str, &'a str, Source)> {
        flanks
            .subjects
            .iter()
            .filter(|s| s.allele == allele)
            .map(|s| (s.prefix.as_str(), s.suffix.as_str(), s.source))
            .collect()
    }

    #[test]
    fn an_allele_has_the_flanks_its_reads_show() {
        let db = db();
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 5];
        // On the other strand.
        reads.push(reverse_complement(&reads[0]).unwrap());
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_A, AFTER_A, Source::Reads)]
        );
        assert_eq!(
            flanks_of(&flanks, "B*01"),
            [(BEFORE_B, AFTER_B, Source::Reads)]
        );
        let first = &flanks.subjects[0];
        assert_eq!((first.name.as_str(), first.reads), ("A*01.f1", 6));
        assert_eq!(
            first.sequence(&db[0].sequence),
            format!("{BEFORE_A}{}{AFTER_A}", db[0].sequence)
        );
        // The result does not depend on the order of the reads.
        reads.reverse();
        assert_eq!(flanks, learn_flanks(&db, &reads, &settings(10)).unwrap());
    }

    #[test]
    fn an_allele_no_read_shows_takes_the_flanks_of_its_gene() {
        let db = db();
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 5];
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_A, AFTER_A, Source::Gene)]
        );
        assert!(flanks.left_out.is_empty());
        // Not when flanks are not lent.
        let own = ExtensionSettings {
            lend: false,
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &own).unwrap();
        assert_eq!(flanks_of(&flanks, "A*02"), []);
        assert_eq!(flanks.left_out, ["A*02"]);
    }

    #[test]
    fn a_gene_no_read_holds_unchanged_is_learned_from_the_reads_near_it() {
        let db = db();
        // The donors carry an allele of A that is one base from A*01 and
        // two from A*02.
        let carried = db[0].sequence.replacen("GTTAGC", "GTTTGC", 1);
        let mut reads = vec![read(BEFORE_A, &carried, AFTER_A); 5];
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        // Forty bases allow two differences by their length.
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_A, AFTER_A, Source::NearReads)]
        );
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_A, AFTER_A, Source::GeneNearReads)]
        );
        // With exact reads only, the gene takes the flanks of its nearest
        // relative.
        let exact = ExtensionSettings {
            max_distance: Some(0),
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &exact).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert_eq!(
            flanks_of(&flanks, "A*02"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
    }

    #[test]
    fn reads_that_agree_on_no_flanks_give_none_and_the_allele_is_named() {
        let db = db();
        // Five reads hold A*01, every one of them between other bases.
        let other = [
            "AAAAAAAAAA",
            "CCCCCCCCCC",
            "GGGGGGGGGG",
            "TTTTTTTTTT",
            "ACACACACAC",
        ];
        let between = |reads: usize| -> Vec<String> {
            (0..reads)
                .map(|i| read(other[i], &db[0].sequence, other[(i + 2) % 5]))
                .collect()
        };
        let mut reads = between(5);
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        // The gene takes the flanks of its relative; that reads hold its
        // allele is known, and how many.
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert_eq!(flanks.no_agreement, [("A*01".to_string(), 5)]);
        // The order of the reads decides nothing.
        reads.reverse();
        assert_eq!(flanks, learn_flanks(&db, &reads, &settings(10)).unwrap());

        // Two reads may show anything: that they agree on nothing says
        // nothing.
        let mut reads = between(2);
        reads.extend(vec![read(BEFORE_B, &db[2].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(
            flanks_of(&flanks, "A*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        assert!(flanks.no_agreement.is_empty());

        // Reads that were cut to the gene: no allele has flanks, none is
        // searched, and the reads that hold them are counted.
        let mut reads = vec![db[0].sequence.clone(); 4];
        reads.extend(vec![db[2].sequence.clone(); 3]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.subjects.is_empty());
        assert_eq!(flanks.left_out, ["A*01", "A*02", "B*01"]);
        assert_eq!(
            flanks.no_agreement,
            [("A*01".to_string(), 4), ("B*01".to_string(), 3)]
        );
        assert_eq!(
            no_agreement_message(&flanks.no_agreement),
            "Reads hold 2 alleles unchanged, but the reads that hold one of them do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: A*01 (4 reads), B*01 (3 reads)."
        );
        assert_eq!(
            no_agreement_message(&flanks.no_agreement[1..]),
            "Reads hold 1 allele unchanged, but the reads that hold it do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: B*01 (3 reads)."
        );
    }

    #[test]
    fn a_read_near_an_allele_counts_within_what_is_asked_for_and_what_can_be_looked_for() {
        // Nothing asked for: one difference in 20 bases.
        assert_eq!(tolerance_of(296, None, Some(97)), 14);
        assert_eq!(tolerance_of(40, None, Some(7)), 2);
        // What is asked for, to one difference in 10 bases at most.
        assert_eq!(tolerance_of(296, Some(3), Some(97)), 3);
        assert_eq!(tolerance_of(296, Some(29), Some(97)), 29);
        assert_eq!(tolerance_of(296, Some(40), Some(97)), 29);
        assert_eq!(tolerance_of(296, Some(0), Some(97)), 0);
        // And always one fewer than chance allows: a short allele
        // learns from unchanged reads only.
        assert_eq!(tolerance_of(21, Some(5), Some(1)), 0);
        assert_eq!(tolerance_of(24, Some(5), Some(2)), 1);
        assert_eq!(tolerance_of(16, Some(5), Some(0)), 0);
        assert_eq!(tolerance_of(12, Some(5), None), 0);

        // An allele is held back when more was asked for than is looked
        // for, and chance would have allowed it.
        assert!(held_back(296, Some(40), Some(97)));
        assert!(!held_back(296, Some(29), Some(97)));
        assert!(!held_back(296, None, Some(97)));
        // Where chance allows no more than is looked for, chance is the
        // reason and nothing is said.
        assert!(!held_back(24, Some(5), Some(2)));
        assert!(!held_back(12, Some(5), None));
        assert!(!held_back(9, Some(5), None));
    }

    #[test]
    fn the_nearest_relative_is_the_nearest_in_sequence() {
        let db = vec![
            Allele::new("A*01", "GATTACAGATTACACCGTTAGCTAGGCTAACGGTCATGCA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
            // Three bases from A*01.
            Allele::new("C*01", "GATTACAGATTAGACCGTTAGGTAGGCTAACGGTGATGCA"),
            Allele::new("D*01", "GATTACAGATTAGACCGTTAGGTAGGCTAACGGTGATGCA"),
        ];
        assert_eq!(nearest_relative(&db, 0, &[1, 2, 3]), Some(2));
        assert_eq!(nearest_relative(&db, 0, &[1]), Some(1));
        assert_eq!(nearest_relative(&db, 0, &[]), None);
    }

    #[test]
    fn a_short_allele_does_not_learn_from_reads_near_it() {
        // Sixteen bases: chance allows no difference.
        let db = vec![
            Allele::new("D1*01", "GGTATAACTGGAACTA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ];
        let carried = "GGTATAACCGGAACTA";
        let mut reads = vec![read(BEFORE_A, carried, AFTER_A); 50];
        reads.extend(vec![read(BEFORE_B, &db[1].sequence, AFTER_B); 4]);
        let wide = ExtensionSettings {
            max_distance: Some(3),
            ..settings(10)
        };
        let flanks = learn_flanks(&db, &reads, &wide).unwrap();
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
    }

    #[test]
    fn reads_of_another_sequence_with_an_error_give_a_short_allele_no_flanks() {
        let db = vec![
            Allele::new("D1*01", "GGTATAACTGGAACTA"),
            Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGCGCTAGTCGATGGACTC"),
        ];
        // Somewhere else on the plate lies a sequence one base from the
        // allele, in many reads; a few of them show the allele itself.
        let elsewhere = "GGTATAACCGGAACTA";
        let mut reads = vec![read(BEFORE_A, elsewhere, AFTER_A); 400];
        reads.extend(vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 4]);
        reads.extend(vec![read(BEFORE_B, &db[1].sequence, AFTER_B); 4]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert_eq!(flanks.errors_of_others, ["D1*01"]);
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_B, AFTER_B, Source::Relative)]
        );
        // Where the allele itself is what most reads show, its reads count.
        let mut reads = vec![read(BEFORE_A, &db[0].sequence, AFTER_A); 400];
        reads.extend(vec![read(BEFORE_A, elsewhere, AFTER_A); 40]);
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.errors_of_others.is_empty());
        assert_eq!(
            flanks_of(&flanks, "D1*01"),
            [(BEFORE_A, AFTER_A, Source::Reads)]
        );
    }

    #[test]
    fn nothing_is_searched_by_itself() {
        let db = db();
        // No read shows anything of the database.
        let reads = vec!["ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_string(); 9];
        let flanks = learn_flanks(&db, &reads, &settings(10)).unwrap();
        assert!(flanks.subjects.is_empty());
        assert_eq!(flanks.left_out, ["A*01", "A*02", "B*01"]);
        // A run that records no flanks searches the alleles as they are.
        let bare = without_flanks(&db);
        assert_eq!(bare.subjects.len(), 3);
        assert_eq!(bare.subjects[1].name, "A*02.f1");
        assert_eq!(bare.subjects[1].sequence(&db[1].sequence), db[1].sequence);
    }

    #[test]
    fn the_table_of_flanks_is_read_as_it_was_written() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.flanks.tsv");
        let subjects = vec![
            Subject {
                name: "A*01.f1".into(),
                allele: "A*01".into(),
                prefix: "ACG".into(),
                suffix: String::new(),
                reads: 12,
                source: Source::Reads,
            },
            Subject {
                name: "007.f1".into(),
                allele: "007".into(),
                prefix: String::new(),
                suffix: "TTT".into(),
                reads: 0,
                source: Source::Relative,
            },
        ];
        write_subjects(&path, &subjects).unwrap();
        assert_eq!(load_subjects(&path).unwrap(), subjects);
    }
}
