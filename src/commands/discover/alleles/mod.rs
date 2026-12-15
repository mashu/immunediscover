//! `discover alleles`: the alleles of the donors of a plate, known and new.
//!
//! 1. Every allele of the database is given flanks: the bases the reads
//!    show around it ([`affixes`]). No allele is searched by itself. An
//!    entry that is a piece of a longer entry of its gene ([`pieces`])
//!    does not say where the gene ends: it learns no flanks, and a read
//!    that holds it and goes on as the gene is matched to the longer
//!    entries.
//! 2. Every read is matched to the allele with flanks it is nearest to
//!    ([`assign`]). Reads of a donor that show the same matched part are
//!    one row.
//! 3. The flanks are cut off again ([`trim`]), and the sequence that is
//!    left is looked up in the database by itself ([`identity`]): what a
//!    sequence is does not depend on the flanks it stood in.
//! 4. Rows that cannot be reported, whatever their reads, are removed:
//!    flanks that could not be cut off, a letter that is no base, a
//!    sequence too far from every allele, a pseudogene, a sequence too
//!    short. The reads of the others are counted per sequence and donor,
//!    and relative to the sequence with most reads of the gene. Rows
//!    whose flanks could not be cut off can be written under the
//!    sequences for a look (`--keep-untrimmed`); they change no cell of
//!    the rows above them.
//! 5. What passes the thresholds is named ([`crate::seq::Names`]) and
//!    written with the evidence for it.

pub mod absorb;
pub mod affixes;
pub mod assign;
pub mod flank_split;
pub mod identity;
pub mod locate;
pub mod pieces;
pub mod plate;
pub mod runner;
pub mod said;
pub mod trim;
pub mod versions;
pub mod workdir;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use rayon::prelude::*;

pub use self::absorb::{AbsorbSettings, DEFAULT_ABSORB_SHARE};
use self::affixes::{ExtensionSettings, Subject};
pub use self::assign::{Aligner, AssignSettings, DEFAULT_BUILTIN_IDENTITY};
use self::identity::{Library, Nearest, Neighbours};
use self::pieces::{Flanking, Piece};
use self::plate::Plate;
use self::said::Note;
use self::trim::{trim, AlignmentStats, Flanked, Trimmed};
pub use self::versions::VersionSettings;
use self::workdir::{content_of, Fingerprint, RunLock, WorkLayout};
use crate::align::chance::ChanceLimits;
use crate::align::gotoh::Workspace;
use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::columns::flank_versions::{self, Relation};
use crate::error::{Error, Result};
use crate::evidence::observations::{from_clusters_with_donors, WORKING};
use crate::filters::{GermlineFilter, MinStringLength, MinThreshold};
use crate::frame::{format_float, Column, Frame, SortKey};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;
use crate::logging::chart::{Bar, Bars};
use crate::logging::{with_thousands, Progress};
use crate::seq::dna::only_bases;
use crate::seq::reads_input;
use crate::seq::{gene_of, load_database, Allele, Names};
use crate::{info, warn};

/// The share of the bases of a flank in which two reads may differ and
/// still show the same version of it, unless told otherwise: three bases
/// in twenty.
pub const DEFAULT_FLANK_VARIATION: f64 = 0.15;

/// The share of the reads of an allele that a further version of its
/// flanks must have, unless told otherwise.
pub const DEFAULT_FLANK_SHARE: f64 = 0.05;

/// Parameters of the `discover alleles` command (after preset resolution).
#[derive(Debug, Clone)]
pub struct AllelesParams {
    pub input: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    /// FASTA of pseudogenes; sequences nearest to one are left out.
    pub pseudo: Option<PathBuf>,
    /// Minimum reads and ratios, for a sequence and for its flank versions.
    pub thresholds: CountThresholds,
    pub subject_coverage: f64,
    /// Largest number of differences between a sequence and its nearest
    /// allele.
    pub max_distance: i64,
    /// Minimum length of the matched part of a read (allele plus flanks,
    /// before the flanks are cut off).
    pub min_length: usize,
    pub edge: i64,
    /// Which program compares the reads with the database (with the
    /// arguments for `blastn`, if it is BLAST).
    pub aligner: Aligner,
    pub overwrite: bool,
    /// Bases recorded before and after an allele. With both at 0 the
    /// alleles are searched as they are.
    pub forward_extension: usize,
    pub reverse_extension: usize,
    /// Largest number of differences at which a read that holds no allele
    /// unchanged still counts for the allele nearest to it when the flanks
    /// are learned. `None`: one difference in twenty bases of the allele.
    pub flank_max_distance: Option<usize>,
    /// How the reads of an allele are sorted into versions of its flanks.
    pub flank_versions: VersionSettings,
    /// Give an allele that the reads gave no flanks those of its gene,
    /// or of its nearest relative.
    pub lend_flanks: bool,
    pub min_quality: f64,
    /// Keep rows whose flanks could not be cut off; they have no sequence
    /// and are exempt from the filters that need one.
    pub keep_failed: bool,
    pub min_core_coverage: f64,
    /// Maximum number of flank versions reported per sequence.
    pub top: usize,
    pub verbose: bool,
    /// Add the evidence columns (copies, evidence, donors, ...) to the
    /// output.
    pub evidence: bool,
    /// Count the reads one difference away from a sequence with it
    /// (`--absorb-errors`); `None` leaves the reads as they are grouped.
    pub absorb: Option<AbsorbSettings>,
    pub work_dir: String,
}

/// Working column: the sequence that identifies a row's allele. The
/// sequence without flanks, or the matched part where the flanks could
/// not be cut off (such rows stay on their own).
const ALLELE_KEY: &str = "__allele";

/// Working column: where the sequence starts in the matched part (0: at
/// its first base).
pub(super) const CORE_START: &str = "__core_start";

/// Working column: the base of the sequence of the search database at
/// which the match starts (0: its first).
pub(super) const MATCHED_FROM: &str = "__matched_from";

/// How far around an allele its neighbours are looked up before the
/// sequences are identified ([`Library::neighbours`]). A sequence that
/// is further than half of this from the allele its reads were matched
/// to is compared with every allele instead.
const WIDEST_NEIGHBOURHOOD: usize = 32;

/// The working columns that are not written.
const WORKING_COLUMNS: [&str; 3] = [ALLELE_KEY, CORE_START, MATCHED_FROM];

/// The fewest bases that say where a sequence lies in another. Fewer
/// agree by chance too often: seven bases are the same at a given place
/// of two unrelated sequences once in 16,384 times.
const TELLING_BASES: usize = 7;

fn warn_if_short(option: &str, flank: usize) {
    if flank > 0 && flank < TELLING_BASES {
        warn!("{option} {flank}: a flank of fewer than {TELLING_BASES} bases says little about where an allele lies, and may let chance matches through");
    }
}

/// The first `most` of `names` with `between` between them, and how many
/// more there are: a list in a message stays short.
fn first_names<S: AsRef<str>>(names: &[S], most: usize, between: &str) -> String {
    let mut text = names
        .iter()
        .take(most)
        .map(AsRef::as_ref)
        .collect::<Vec<_>>()
        .join(between);
    if names.len() > most {
        text.push_str(&format!(" and {} more", names.len() - most));
    }
    text
}

/// A number with what it counts, the number written as the other
/// numbers of the messages are: `1 allele`, `1,204 alleles`.
fn numbered(number: usize, one: &str, many: &str) -> String {
    format!(
        "{} {}",
        with_thousands(number),
        if number == 1 { one } else { many }
    )
}

/// Whether two letters of two sequences are the same base. `None` where
/// one of them is an N: a base that was not read says nothing, neither
/// that the two agree nor that they differ. Upper and lower case are one
/// letter, and any other letter agrees only with itself.
fn same_base(a: u8, b: u8) -> Option<bool> {
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    (a != b'N' && b != b'N').then_some(a == b)
}

/// The first letter of `sequence` that is no base: anything but A, C, G
/// and T, and N for a base that was not read, in upper or lower case.
/// A sequence that holds such a letter cannot be compared base by base,
/// and has no other strand: no read and no allele with one is used.
fn letter_that_is_no_base(sequence: &str) -> Option<char> {
    sequence
        .chars()
        .find(|letter| !matches!(letter.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'T' | 'N'))
}

/// Refuse a database entry that holds a letter that is no base: it
/// cannot be compared with the reads base by base, and has no other
/// strand. The same holds for the reads, which leave out such a read
/// ([`plate`]); an entry is refused, because it stands for what is
/// reported, and is named, with the file it is in.
fn refuse_letters_that_are_no_bases(library: &Library, params: &AllelesParams) -> Result<()> {
    for (number, entry) in library.entries().iter().enumerate() {
        let Some(letter) = letter_that_is_no_base(&entry.sequence) else {
            continue;
        };
        let file = match (&params.pseudo, library.is_pseudogene(number)) {
            (Some(pseudo), true) => pseudo,
            _ => &params.fasta,
        };
        return Err(Error::parse(
            file,
            format!(
                "the entry '{}' holds '{letter}', which is no base. An entry is compared with the reads base by base, on either strand, so it can hold A, C, G and T, and N for a base that is not known, and nothing else: write its bases out, or take it out of the file",
                entry.name
            ),
        ));
    }
    Ok(())
}

/// The sequences of the search database of this run: every allele that
/// is searched, in every version of its flanks.
///
/// They are learned from the reads, or taken from an earlier run on the
/// same reads, alleles and settings. The search database, the table of
/// its flanks and what the learning had to say are written together and
/// are valid together: all carry the key of everything they were made
/// from. What was said when they were learned is said again whenever
/// they are used.
fn searched_sequences(
    params: &AllelesParams,
    library: &Library,
    pieces: &[Option<Piece>],
    layout: &WorkLayout,
    in_portions: bool,
    plate: &mut Option<Plate>,
) -> Result<Vec<Subject>> {
    let with_flanks = params.forward_extension != 0 || params.reverse_extension != 0;
    // Everything the search database depends on: what the reads hold,
    // every sequence of the library and what it is, and how flanks are
    // learned.
    let mut parts = vec![
        "search database 3".to_string(),
        content_of(&params.input)?,
        params.forward_extension.to_string(),
        params.reverse_extension.to_string(),
        format!("{:?}", params.flank_max_distance),
        params.flank_versions.max_variation.to_string(),
        params.flank_versions.min_share.to_string(),
        params.lend_flanks.to_string(),
    ];
    let is_piece: Vec<bool> = pieces.iter().map(Option::is_some).collect();
    for (number, entry) in library.entries().iter().enumerate() {
        parts.push(library.is_pseudogene(number).to_string());
        parts.push(is_piece[number].to_string());
        parts.push(entry.name.clone());
        parts.push(entry.sequence.clone());
    }
    let key = Fingerprint::of(&parts);
    drop(parts);
    // A piece learns no flanks: what follows it in a read is the gene,
    // not a flank, and a read that holds it is compared with the longer
    // entries of its gene ([`pieces`]).
    let searched_entries: Vec<Allele> = library
        .entries()
        .iter()
        .zip(&is_piece)
        .filter(|(_, &piece)| !piece)
        .map(|(entry, _)| entry.clone())
        .collect();
    let said_of = |searched: usize| {
        format!(
            "Search database: {} ({}); {} listed in {}",
            numbered(searched, "sequence", "sequences"),
            layout.database_fasta.display(),
            if searched == 1 {
                "its flanks are"
            } else {
                "their flanks are"
            },
            layout.flanks.display()
        )
    };
    let files = [&layout.database_fasta, &layout.flanks, &layout.notes];
    if !params.overwrite && files.iter().all(|file| key.matches(file)) {
        info!(
            "Using the flanks an earlier run learned from these reads and alleles ({})",
            layout.flanks.display()
        );
        let searched = affixes::load_subjects(&layout.flanks)?;
        said::say(&said::read_notes(&layout.notes)?);
        info!("{}", said_of(searched.len()));
        return Ok(searched);
    }

    let flanks = if with_flanks {
        info!(
            "Learning the flanks of the alleles: up to {} bases before and {} after",
            params.forward_extension, params.reverse_extension
        );
        let settings = ExtensionSettings {
            forward: params.forward_extension,
            reverse: params.reverse_extension,
            max_distance: params.flank_max_distance,
            versions: params.flank_versions,
            lend: params.lend_flanks,
        };
        if !in_portions {
            *plate = Some(Plate::whole(&params.input)?);
        }
        // A table that stays in its file is opened by going through it;
        // a second time, it is gone through as it was opened.
        affixes::learn_flanks(&searched_entries, &settings, |each| match &*plate {
            Some(opened) => opened.each_bases(each),
            None => {
                *plate = Some(Plate::open(&params.input, each)?);
                Ok(())
            }
        })?
    } else {
        affixes::without_flanks(&searched_entries)
    };
    let mut notes = flanks.notes;
    said::say(&notes);
    let mut subjects = flanks.subjects;
    if flanking_of_pieces(params) == Flanking::OfLongerEntry {
        subjects.extend(flanks_of_pieces(library.entries(), pieces, &subjects));
    }

    // What is so short that it lies in reads by chance is not searched.
    let length_of: HashMap<&str, usize> = library
        .entries()
        .iter()
        .map(|entry| (entry.name.as_str(), entry.sequence.len()))
        .collect();
    let mut limits = ChanceLimits::default();
    let (searched, too_short): (Vec<Subject>, Vec<Subject>) =
        subjects.into_iter().partition(|subject| {
            let allele = length_of.get(subject.allele.as_str()).copied().unwrap_or(0);
            let length = subject.prefix.len() + allele + subject.suffix.len();
            limits.of(length).is_some()
        });
    if !too_short.is_empty() {
        let mut alleles: Vec<&str> = too_short.iter().map(|s| s.allele.as_str()).collect();
        alleles.dedup();
        let note = Note::warning(too_short_message(&alleles, with_flanks));
        said::say(std::slice::from_ref(&note));
        notes.push(note);
    }
    if searched.is_empty() {
        let why = if !flanks.no_agreement.is_empty() {
            // The reads hold alleles, without flanks to search them with.
            format!(
                ". {} An allele is searched together with the bases beside it, so that it is not found by chance. If the reads of {} have no bases beside the genes that are the same in every read (reads cut to the gene), search the alleles as they are: {}",
                affixes::no_agreement_message(&flanks.no_agreement),
                params.input.display(),
                affixes::AS_THEY_ARE
            )
        } else if !too_short.is_empty() {
            ": the alleles that could be searched are so short that they lie in reads by chance (they are named above)".to_string()
        } else {
            format!(
                ": the reads of {} gave none of them flanks. An allele gets its flanks from at least {} reads that show it, or something near it, with the same bases beside it. Check that the reads and the alleles belong together (gene type, species)",
                params.input.display(),
                versions::MIN_READS
            )
        };
        return Err(Error::invalid(format!(
            "No allele of {} can be searched{why}",
            params.fasta.display()
        )));
    }

    // The keys go first: files without a key are never taken for valid.
    for file in files {
        Fingerprint::forget(file)?;
    }
    affixes::save_subjects(
        &searched,
        library.entries(),
        &layout.database_fasta,
        &layout.flanks,
    )?;
    said::write_notes(&layout.notes, &notes)?;
    for file in files {
        key.record(file)?;
    }
    info!("{}", said_of(searched.len()));
    Ok(searched)
}

/// How a piece of a longer entry of its gene is searched in a run with
/// these options.
fn flanking_of_pieces(params: &AllelesParams) -> Flanking {
    let with_flanks = params.forward_extension != 0 || params.reverse_extension != 0;
    if with_flanks && params.lend_flanks {
        Flanking::OfLongerEntry
    } else {
        Flanking::NotSearched
    }
}

/// The sequences of the search database for the pieces: every piece
/// between the flanks of the longer entry it lies in, in every version
/// of them, never with flanks the reads showed beside the piece itself.
/// A read in which the gene ends where the piece ends fits them; a read
/// that goes on as the gene fits the longer entry better.
fn flanks_of_pieces(
    entries: &[Allele],
    pieces: &[Option<Piece>],
    subjects: &[Subject],
) -> Vec<Subject> {
    let mut of_pieces = Vec::new();
    for (entry, piece) in entries.iter().zip(pieces) {
        let Some(piece) = piece else { continue };
        let inside = entries[piece.inside].name.as_str();
        let versions = subjects.iter().filter(|subject| subject.allele == inside);
        for (number, version) in versions.enumerate() {
            of_pieces.push(Subject {
                name: format!("{}.f{}", entry.name, number + 1),
                allele: entry.name.clone(),
                source: affixes::Source::Gene,
                ..version.clone()
            });
        }
    }
    of_pieces
}

/// Which entries of the database are pieces of longer entries of their
/// gene ([`pieces`]). It is said on every run that finds some, and they
/// are listed in a table of the work folder; a run that finds none takes
/// the table of an earlier run away.
fn pieces_of(
    params: &AllelesParams,
    library: &Library,
    layout: &WorkLayout,
) -> Result<Vec<Option<Piece>>> {
    let entries = library.entries();
    let found = pieces::pieces(entries, params.max_distance.max(0) as usize);
    if found.iter().all(Option::is_none) {
        return match std::fs::remove_file(&layout.pieces) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(Error::io(&layout.pieces, e)),
            _ => Ok(found),
        };
    }
    pieces::write_pieces(&layout.pieces, entries, &found)?;
    let database = match &params.pseudo {
        Some(pseudo) => format!("{} and {}", params.fasta.display(), pseudo.display()),
        None => params.fasta.display().to_string(),
    };
    let flanking = flanking_of_pieces(params);
    if let Some(said) = pieces::describe(entries, &found, &database, &layout.pieces, flanking) {
        warn!("{said}");
    }
    Ok(found)
}

/// What is said of the alleles that are not searched because they, with
/// what flanks they have, are so short that they lie in reads by chance.
fn too_short_message(alleles: &[&str], with_flanks: bool) -> String {
    let one = alleles.len() == 1;
    let (it, lies) = if one { ("it", "lies") } else { ("they", "lie") };
    let what = format!(
        "{} not searched: {it} {} so short that {it} {lies} in reads by chance",
        if one {
            "1 allele is".to_string()
        } else {
            format!("{} alleles are", with_thousands(alleles.len()))
        },
        if one { "is" } else { "are" },
    );
    let names = first_names(alleles, 8, ", ");
    if with_flanks {
        format!(
            "{what}, and the reads show too little around {}: {names}",
            if one { "it" } else { "them" }
        )
    } else {
        format!(
            "{what}, and without flanks {it} cannot be told from chance: {names}. Such an allele can only be searched with its flanks (--flank-before and --flank-after above 0), in reads that show the bases beside the gene"
        )
    }
}

/// What became of a row when its flanks were cut off and its sequence
/// was looked up.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fate {
    /// It has a sequence, and that has a nearest allele.
    Found,
    /// The flanks could not be cut off.
    Untrimmed,
    /// The sequence holds a letter other than A, C, G and T.
    NoBase,
    /// The sequence is further than `--max-distance` from every allele.
    Far,
    /// The sequence is a pseudogene or nearest to one.
    Pseudogene,
}

/// Cut the flanks off every row and find out what its sequence is.
///
/// On entry `sseqid` names the sequence of the search database the reads
/// of the row were matched to. On return it names the allele the sequence
/// of the row is nearest to, and the table has `aln_qseq` (the sequence),
/// `aln_mismatch` (its differences from that allele; -1 where the flanks
/// could not be cut off), `gene`, `db_length`, `corecov`, `mismatch` (the
/// differences of the matched part from the allele with flanks it was
/// matched to) and [`CORE_START`].
fn cut_and_identify(
    clusters: &mut Frame,
    library: &Library,
    subjects: &[Subject],
    params: &AllelesParams,
) -> Result<Vec<Fate>> {
    /// A sequence of the search database.
    struct Searched {
        /// Its allele: the number of the entry in the library.
        entry: usize,
        bases: String,
        /// Length of the flank before the allele.
        prefix: usize,
    }
    let entries = library.entries();
    let number_of = library.numbers();
    let stale = |what: String| {
        Error::invalid(format!(
            "{what}; the files of an earlier run do not fit this one. Run again with --ignore-cache"
        ))
    };
    let searched: HashMap<&str, Searched> = subjects
        .iter()
        .map(|subject| {
            let entry = *number_of.get(subject.allele.as_str()).ok_or_else(|| {
                stale(format!(
                    "The table of flanks names the allele '{}', which is not among the known alleles",
                    subject.allele
                ))
            })?;
            let searched = Searched {
                entry,
                bases: subject.sequence(&entries[entry].sequence),
                prefix: subject.prefix.len(),
            };
            Ok((subject.name.as_str(), searched))
        })
        .collect::<Result<_>>()?;

    let text = |name: &str| -> Result<Vec<String>> {
        Ok(clusters
            .column(name)?
            .iter()
            .map(|v| v.text().trim().to_string())
            .collect())
    };
    let (matched_to, segments) = (text("sseqid")?, text("qseq")?);
    let matched_from = clusters.ints(MATCHED_FROM)?;
    let rows = matched_to.len();

    let progress = Progress::new(
        "Cutting off flanks",
        "Cut the flanks off",
        "sequences",
        rows,
    );
    let cut: Result<Vec<(usize, Option<Trimmed>, AlignmentStats)>> = (0..rows)
        .into_par_iter()
        .map_init(Workspace::default, |workspace, row| {
            let subject = searched.get(matched_to[row].as_str()).ok_or_else(|| {
                stale(format!(
                    "A read was matched to '{}', which is not a sequence of the search database",
                    matched_to[row]
                ))
            })?;
            let allele = &entries[subject.entry];
            let flanked = Flanked {
                sequence: subject.bases.as_bytes(),
                prefix: subject.prefix,
                allele: allele.sequence.len(),
            };
            let from = matched_from[row].unwrap_or(0).max(0) as usize;
            let mut stats = AlignmentStats::default();
            let trimmed = trim(
                segments[row].as_bytes(),
                &flanked,
                from,
                params.min_quality,
                &allele.name,
                &mut stats,
                workspace,
            );
            progress.add(1);
            Ok((subject.entry, trimmed, stats))
        })
        .collect();
    progress.finish();
    let cut = cut?;

    // What every sequence is, found once for each. The allele its reads
    // were matched to is compared first; it decides nothing.
    let mut compared_first: HashMap<&str, usize> = HashMap::new();
    for (entry, trimmed, _) in &cut {
        if let Some(trimmed) = trimmed.as_ref().filter(|t| only_bases(&t.sequence)) {
            compared_first
                .entry(trimmed.sequence.as_str())
                .or_insert(*entry);
        }
    }
    let limit = params.max_distance.max(0) as usize;
    let distinct: Vec<(&str, usize)> = compared_first.into_iter().collect();
    // What lies near the alleles the reads were matched to: a sequence
    // is compared with that, not with every allele of the database.
    let mut matched: Vec<usize> = distinct.iter().map(|&(_, first)| first).collect();
    matched.sort_unstable();
    matched.dedup();
    let radius = (2 * limit).min(WIDEST_NEIGHBOURHOOD);
    let neighbours: HashMap<usize, Neighbours> = matched
        .par_iter()
        .map(|&entry| (entry, library.neighbours(entry, radius)))
        .collect();
    let identified: HashMap<&str, Option<Nearest>> = distinct
        .par_iter()
        .map(|&(sequence, first)| {
            let found = library.nearest_among(sequence, &neighbours[&first], limit);
            (sequence, found)
        })
        .collect();

    let mut stats = AlignmentStats::default();
    let mut fates = Vec::with_capacity(rows);
    let mut nearest: Vec<&str> = Vec::with_capacity(rows);
    let mut sequences: Vec<&str> = Vec::with_capacity(rows);
    let mut starts: Vec<Option<i64>> = Vec::with_capacity(rows);
    let mut with_flanks: Vec<Option<i64>> = Vec::with_capacity(rows);
    let mut distances: Vec<i64> = Vec::with_capacity(rows);
    let mut db_lengths: Vec<i64> = Vec::with_capacity(rows);
    let mut coverage: Vec<f64> = Vec::with_capacity(rows);
    for (matched, trimmed, local) in &cut {
        stats.merge(local.clone());
        // A row without a sequence, or without a nearest allele, is
        // described by the allele its reads were matched to.
        let (fate, entry, distance) = match trimmed {
            None if library.is_pseudogene(*matched) => (Fate::Pseudogene, *matched, -1),
            None => (Fate::Untrimmed, *matched, -1),
            Some(trimmed) if !only_bases(&trimmed.sequence) => (Fate::NoBase, *matched, -1),
            Some(trimmed) => match identified[trimmed.sequence.as_str()] {
                None => (Fate::Far, *matched, -1),
                Some(found) if library.is_pseudogene(found.entry) => {
                    (Fate::Pseudogene, found.entry, found.distance as i64)
                }
                Some(found) => (Fate::Found, found.entry, found.distance as i64),
            },
        };
        let sequence = trimmed.as_ref().map_or("", |t| t.sequence.as_str());
        let db_length = entries[entry].sequence.len();
        fates.push(fate);
        nearest.push(entries[entry].name.as_str());
        sequences.push(sequence);
        starts.push(trimmed.as_ref().map(|t| t.start as i64));
        with_flanks.push(trimmed.as_ref().map(|t| t.differences as i64));
        distances.push(distance);
        db_lengths.push(db_length as i64);
        coverage.push(sequence.len() as f64 / db_length as f64);
    }
    clusters.set_column("sseqid", Column::from_strings(nearest.iter().copied()))?;
    let genes = Column::from_strings(nearest.iter().map(|name| gene_of(name)));
    clusters.push_column("gene", genes)?;
    clusters.push_column("aln_qseq", Column::from_strings(sequences))?;
    clusters.push_column(CORE_START, Column::Int(starts))?;
    clusters.push_column("mismatch", Column::Int(with_flanks))?;
    clusters.push_column("aln_mismatch", Column::from_ints(distances))?;
    clusters.push_column("db_length", Column::from_ints(db_lengths))?;
    clusters.push_column("corecov", Column::from_floats(coverage))?;

    info!(
        "Flanks cut off: {} of {} {}",
        with_thousands(stats.successful),
        with_thousands(rows),
        if rows == 1 { "sequence" } else { "sequences" }
    );
    // Said when it happened, with the alleles it happened to: a warning
    // before the fact could name none.
    // The alleles that have the flanks of another gene, and whether a
    // read that holds one of them unchanged shows that it is there: not
    // so for an allele so short that it lies in reads by chance.
    let mut limits = ChanceLimits::default();
    let of_another_gene: HashMap<&str, bool> = subjects
        .iter()
        .filter(|subject| subject.source == affixes::Source::Relative)
        .map(|subject| {
            let length = entries[number_of[subject.allele.as_str()]].sequence.len();
            let told_from_chance = limits.of(length).is_some_and(|limit| limit > 0);
            (subject.allele.as_str(), told_from_chance)
        })
        .collect();
    let report = stats.failure_report(
        rows,
        params.min_quality,
        params.keep_failed,
        &of_another_gene,
    );
    if let Some(report) = report {
        warn!("{report}");
    }
    if params.verbose {
        for failure in &stats.failures {
            info!("  Failed [{}]: {}", failure.subject, failure.message);
        }
    }
    Ok(fates)
}

/// Remove the rows that cannot be reported, whatever their reads: they
/// are not sequences of a gene of the database, so they are neither
/// counted nor compared with. Returns what is left after every step, for
/// the chart of the thresholds.
fn keep_candidates(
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
        fates[row] == Fate::Found && coverage[row].is_none_or(|c| c < params.min_core_coverage)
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
    if params.pseudo.is_some() {
        let (rows, removed) = step("--pseudogenes", &|row| fates[row] == Fate::Pseudogene);
        info!(
            "A pseudogene, or nearest to one: {}, left out",
            said(rows, removed)
        );
    }
    let (rows, removed) = step("--min-relative-length", &too_short);
    info!(
        "Shorter than --min-relative-length ({}) of the nearest allele: {}, left out",
        format_float(params.min_core_coverage),
        said(rows, removed)
    );
    *clusters = clusters.filter(&keep);
    Ok(steps)
}

/// How `discover alleles` tables name donor, gene and allele.
const COLUMNS: VariantColumns<'static> = VariantColumns {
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
fn add_allele_counts(clusters: &mut Frame) -> Result<()> {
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
fn count_with_their_flanks(clusters: &mut Frame) -> Result<()> {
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
fn count_reads_with_one_error(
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
fn stands_by_itself(clusters: &Frame, thresholds: &CountThresholds) -> Result<Vec<bool>> {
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
fn rank_clusters(clusters: &Frame, top: usize) -> Result<Frame> {
    let ranked = rank_variants(&sort_variants(clusters, &COLUMNS)?, &COLUMNS, top)?;
    let columns: Vec<String> = ranked
        .names()
        .iter()
        .filter(|name| name.as_str() != ALLELE_KEY)
        .cloned()
        .collect();
    ranked.select(&columns)
}

/// The name of every row. A sequence of the database has the name of its
/// allele; any other sequence is named after its nearest allele, and one
/// name stands for one sequence ([`Names`]). A row whose flanks could not
/// be cut off (`--keep-untrimmed`) has no sequence to name: it is called
/// after the allele it was matched to, with `_untrimmed`.
fn allele_names(clusters: &Frame, library: &Library) -> Result<Vec<String>> {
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

/// Run the command.
impl AllelesParams {
    /// Check the files of the command line before any work starts.
    pub fn check_inputs(&self) -> Result<()> {
        let mut inputs = vec![
            reads_input(&self.input),
            Input::fasta(&self.fasta, "known alleles"),
        ];
        if let Some(pseudo) = &self.pseudo {
            inputs.push(Input::fasta(pseudo, "pseudogenes"));
        }
        inputs::check(&inputs)?;
        inputs::check_output_gz(&self.output, &[&self.input, &self.fasta])?;
        // The tables that may be written beside the result, by their names.
        for beside in [
            flank_split::sidecar_gz(&self.output, "absorbed"),
            flank_split::flank_split_sidecar(&self.output),
            flank_split::unfiltered_sidecar(&self.output),
        ] {
            inputs::check_written(&beside)?;
        }
        match self.aligner {
            // Before the reads are loaded, not after the first long step.
            Aligner::Blast { .. } => runner::verify_blastn_version(),
            Aligner::Builtin { .. } => Ok(()),
        }
    }
}

/// Said whenever the reads are assigned by BLAST.
pub const LEGACY_BLAST: &str = "Assigning the reads with BLAST is the legacy way, kept to repeat analyses that were made with it. BLAST may stop before the end of an allele and its flanks; a read whose match stops early is then cut where the match stops. The built-in aligner compares every allele from its first to its last base; leave out --assign-with blast to use it";

pub fn run(params: &AllelesParams) -> Result<()> {
    params.check_inputs()?;
    info!(
        "Discovery with read assignment by {}",
        params.aligner.label()
    );
    if matches!(params.aligner, Aligner::Blast { .. }) {
        warn!("{LEGACY_BLAST}");
    }
    let work_dir = workdir::resolve_work_dir(&params.work_dir)?;
    std::fs::create_dir_all(&work_dir).map_err(|e| Error::io(&work_dir, e))?;
    info!(
        "Work directory (caches, intermediates): {}",
        work_dir.display()
    );
    let layout = WorkLayout::new(
        &work_dir,
        &params.input,
        &params.fasta,
        params.pseudo.as_deref(),
    )?;
    layout.create_directories()?;
    // Held until the run ends: a second run on the same reads and
    // database would write the same intermediate files.
    let _lock = RunLock::acquire(&layout.run_dir)?;
    let pseudogenes = match &params.pseudo {
        Some(path) => load_database(path)?,
        None => Vec::new(),
    };
    let library = Library::new(
        pseudogenes,
        load_database(&params.fasta)?,
        params.pseudo.as_deref(),
        &params.fasta,
    )?;
    refuse_letters_that_are_no_bases(&library, params)?;
    // BLAST and the tables of --write-unfiltered need every read at
    // once; otherwise the reads stay in their file.
    let in_portions = matches!(params.aligner, Aligner::Builtin { .. }) && !params.verbose;
    let mut plate: Option<Plate> = None;
    warn_if_short("--flank-before", params.forward_extension);
    warn_if_short("--flank-after", params.reverse_extension);

    let pieces = pieces_of(params, &library, &layout)?;
    let subjects = searched_sequences(params, &library, &pieces, &layout, in_portions, &mut plate)?;
    let plate = match plate {
        Some(plate) => plate,
        None if in_portions => Plate::open(&params.input, &mut |_| Ok(()))?,
        None => Plate::whole(&params.input)?,
    };
    let mut clusters = assign::blast_discover(
        &params.input,
        &plate,
        &layout.database_fasta,
        &layout,
        &AssignSettings {
            aligner: params.aligner.clone(),
            min_edge: params.edge,
            flanks: subjects
                .iter()
                .map(|subject| {
                    let lengths = (subject.prefix.len(), subject.suffix.len());
                    (subject.name.clone(), lengths)
                })
                .collect(),
            min_subject_coverage: params.subject_coverage,
            verbose: params.verbose,
            overwrite: params.overwrite,
        },
    )?;
    drop(plate);

    let found = clusters.nrows();
    let fates = cut_and_identify(&mut clusters, &library, &subjects, params)?;
    // Matched parts whose flanks could not be cut off are no sequences:
    // nothing is counted with them or compared with them. With
    // --keep-untrimmed they are written under the sequences, for a look.
    let untrimmed = match params.keep_failed {
        true => {
            let failed: Vec<bool> = fates.iter().map(|fate| *fate == Fate::Untrimmed).collect();
            Some(untrimmed_rows(&clusters.filter(&failed), &library)?)
        }
        false => None,
    };
    let mut steps = keep_candidates(&mut clusters, &fates, params)?;
    drop(fates);
    // Counted and compared among what can be reported: a row that was
    // removed above is no sequence of the gene, however many reads it has.
    add_allele_counts(&mut clusters)?;
    add_full_ratio(&mut clusters)?;
    // The evidence is learned from every sequence the run saw, and from
    // the reads as they are: a read counts for what it shows.
    let all_clusters = params.evidence.then(|| clusters.clone());
    count_with_their_flanks(&mut clusters)?;
    if let Some(settings) = &params.absorb {
        count_reads_with_one_error(
            &mut clusters,
            settings,
            &params.thresholds,
            &always_gz(&params.output),
        )?;
    }

    let output = always_gz(&params.output);
    // Sequences that pass --min-count and --min-ratio but of which every
    // flank version fails --min-full-count or --min-full-ratio (their
    // reads are spread over several versions of the flanks).
    let flank_split = flank_split::find_flank_split_alleles(&clusters, &params.thresholds)?;
    flank_split::report_flank_split_losses(&flank_split, &params.thresholds, &output)?;

    if params.verbose {
        let unfiltered = flank_split::unfiltered_sidecar(&output);
        let export = match &untrimmed {
            Some(untrimmed) => written(&under(&clusters, untrimmed)?, &library)?,
            None => written(&clusters, &library)?,
        };
        write_tsv_gz(&unfiltered, &export)?;
        info!(
            "Unfiltered clusters (before abundance cuts) written to {}",
            unfiltered.display()
        );
    }

    let filter = GermlineFilter::new()
        .with(MinThreshold::new(
            "full_count",
            params.thresholds.min_full_count as f64,
            "--min-full-count",
        ))
        .with(MinThreshold::new(
            "full_ratio",
            params.thresholds.min_full_ratio,
            "--min-full-ratio",
        ))
        // The same thresholds at allele level, as in `search exact`.
        .with(MinThreshold::new(
            "count",
            params.thresholds.min_count as f64,
            "--min-count",
        ))
        .with(MinThreshold::new(
            "ratio",
            params.thresholds.min_ratio,
            "--min-ratio",
        ))
        .with(MinStringLength::new(
            "qseq",
            params.min_length,
            "--min-length",
        ));
    steps.extend(filter.apply_step_by_step(&mut clusters)?);
    thresholds_chart(found, &steps).show();
    let mut clusters = rank_clusters(&clusters, params.top)?;

    let names = allele_names(&clusters, &library)?;
    report_what_was_found(&names, clusters.strs("case")?, library.alleles());
    clusters.set_column("allele_name", Column::from_strings(names))?;
    // The reported sequences among those of the other donors.
    columns::plate::add_plate_context(&mut clusters, &REPORTED, None)?;
    if let Some(all_clusters) = &all_clusters {
        info!(
            "Adding evidence columns: {}",
            columns::evidence::COLUMNS.join(", ")
        );
        let (observations, donors) = from_clusters_with_donors(all_clusters, &WORKING)?;
        columns::evidence::add_evidence_columns(
            &mut clusters,
            observations,
            &donors,
            WORKING.sequence,
            &columns::evidence::COLUMNS,
        )?;
    }

    if let Some(untrimmed) = &untrimmed {
        let kept = kept_for_a_look(untrimmed, &params.thresholds)?;
        info!(
            "Kept for a look (--keep-untrimmed), of the rows whose flanks could not be cut off, those with at least {} reads (--min-count, --min-full-count): {}. They stand under the sequences, named after the allele their reads were matched to with _untrimmed, and without `sequence`, `db_distance` and ratios",
            params
                .thresholds
                .min_count
                .max(params.thresholds.min_full_count),
            with_thousands(kept.nrows())
        );
        clusters = under(&clusters, &kept)?;
    }
    let clusters = written(&clusters, &library)?;
    info!(
        "Saving discovered gene sequences in compressed {} file",
        output.display()
    );
    write_tsv_gz(&output, &clusters)
}

/// The rows whose flanks could not be cut off, as they are written with
/// `--keep-untrimmed`: every matched part of a donor once, with its
/// reads, named after the allele the reads were matched to with
/// `_untrimmed`. Such a row is no sequence of a gene, so it has no ratio
/// to the sequences of the gene.
fn untrimmed_rows(failed: &Frame, library: &Library) -> Result<Frame> {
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
fn kept_for_a_look(untrimmed: &Frame, thresholds: &CountThresholds) -> Result<Frame> {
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
fn under(table: &Frame, below: &Frame) -> Result<Frame> {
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

/// One line on the result: how many of the reported sequences are known
/// alleles and how many are not in the database.
fn report_what_was_found(names: &[String], cases: &[Option<String>], db: &[Allele]) {
    let known_names: HashSet<&str> = db.iter().map(|allele| allele.name.as_str()).collect();
    let reported: HashSet<&str> = names.iter().map(String::as_str).collect();
    let known = reported
        .iter()
        .filter(|name| known_names.contains(*name))
        .count();
    let donors: HashSet<&str> = cases.iter().flatten().map(String::as_str).collect();
    info!(
        "{}",
        what_was_found(donors.len(), known, reported.len() - known, names.len())
    );
}

/// The line on the result, in words that fit one as well as many.
fn what_was_found(donors: usize, known: usize, new: usize, rows: usize) -> String {
    format!(
        "Reported in {}: {} and {} ({})",
        numbered(donors, "donor", "donors"),
        numbered(known, "known allele", "known alleles"),
        numbered(
            new,
            "sequence that is not in the database",
            "sequences that are not in the database"
        ),
        numbered(rows, "row", "rows"),
    )
}

/// What every threshold leaves of the sequences found, as a chart: the
/// bar of a threshold is what is left after it, the note what it
/// removed. It shows at a glance which setting costs candidates.
fn thresholds_chart(found: usize, kept: &[(String, usize)]) -> Bars {
    let mut bars = vec![Bar::new("found", found)];
    let mut before = found;
    for (label, left) in kept {
        let removed = before - left;
        let bar = Bar::new(format!("after {label}"), *left);
        bars.push(if removed > 0 {
            bar.note(format!("{} removed", with_thousands(removed)))
        } else {
            bar
        });
        before = *left;
    }
    Bars::new(
        "Left after each threshold (rows: a sequence with its flanks in one donor)",
        bars,
    )
}

/// The reported rows once they are named: one allele is one name and one
/// sequence in a donor.
const REPORTED: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "allele_name",
    sequence: "aln_qseq",
};

/// The working names of the clusters and the names they are written
/// under ([`crate::columns`]).
const WRITTEN_NAMES: [(&str, &str); 6] = [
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
fn written(clusters: &Frame, library: &Library) -> Result<Frame> {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_line_on_the_result_fits_one_as_well_as_many() {
        assert_eq!(
            what_was_found(92, 11, 1, 867),
            "Reported in 92 donors: 11 known alleles and 1 sequence that is not in the database (867 rows)"
        );
        assert_eq!(
            what_was_found(1, 1, 0, 1),
            "Reported in 1 donor: 1 known allele and 0 sequences that are not in the database (1 row)"
        );
        assert_eq!(
            what_was_found(90, 48, 9, 2290),
            "Reported in 90 donors: 48 known alleles and 9 sequences that are not in the database (2,290 rows)"
        );
    }

    /// Donor D1, allele A*01: the same sequence in three versions of its
    /// flanks (6, 3 and 2 reads), a second sequence (4 reads), and two
    /// rows whose flanks could not be cut off.
    fn clusters() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1; 6])),
            ("case", Column::from_strings(["D1"; 6])),
            ("sseqid", Column::from_strings(["A*01"; 6])),
            (
                "qseq",
                Column::from_strings([
                    "ttACGTcc", "ttACGTca", "tgACGTcc", "ttACGAcc", "xxxx", "yyyy",
                ]),
            ),
            ("full_count", Column::from_ints([3, 6, 2, 4, 5, 1])),
            ("gene", Column::from_strings(["A"; 6])),
            (
                "aln_qseq",
                Column::from_strings(["ACGT", "ACGT", "ACGT", "ACGA", "", ""]),
            ),
            ("aln_mismatch", Column::from_ints([0, 0, 0, 1, -1, -1])),
        ])
        .unwrap()
    }

    #[test]
    fn count_is_the_total_of_a_sequence_over_its_flank_versions() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        // Rows without a sequence are not pooled.
        assert_eq!(
            frame.ints("count").unwrap(),
            [11, 11, 11, 4, 5, 1].map(Some)
        );
        let ratio: Vec<f64> = frame
            .floats("ratio")
            .unwrap()
            .iter()
            .map(|r| r.unwrap())
            .collect();
        assert_eq!(ratio[0], 1.0);
        assert_eq!(ratio[3], 4.0 / 11.0);
    }

    #[test]
    fn the_flank_version_with_most_reads_stands_for_the_sequence() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        let best = rank_clusters(&frame, 1).unwrap();
        assert!(!best.has_column(ALLELE_KEY));
        let segments = best.strs("qseq").unwrap();
        let segments: Vec<&str> = segments.iter().map(|s| s.as_deref().unwrap()).collect();
        // One row per sequence: ACGA, ACGT (its version of 6 reads), and
        // the two rows without a sequence, each on its own.
        assert_eq!(segments, ["ttACGAcc", "ttACGTca", "xxxx", "yyyy"]);
        assert_eq!(best.ints("flank_index").unwrap(), [Some(1); 4]);
        let all = rank_clusters(&frame, 10).unwrap();
        assert_eq!(all.nrows(), 6);
        assert_eq!(
            all.ints("flank_index").unwrap(),
            [1, 1, 2, 3, 1, 1].map(Some)
        );
    }

    fn library() -> Library {
        Library::new(
            vec![Allele::new("P*01", "TTTTGGGGCCCCAAAATTTTGGGG")],
            vec![
                Allele::new("A*01", "ACGTACGTACGTACGTACGTACGT"),
                Allele::new("A*02", "ACGTACGTACGAACGTACGTACGT"),
                Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGC"),
            ],
            Some(Path::new("pseudo.fasta")),
            Path::new("db.fasta"),
        )
        .unwrap()
    }

    fn params() -> AllelesParams {
        AllelesParams {
            input: PathBuf::from("reads.tsv.gz"),
            fasta: PathBuf::from("db.fasta"),
            output: PathBuf::from("out.tsv.gz"),
            pseudo: Some(PathBuf::from("pseudo.fasta")),
            thresholds: CountThresholds::same(1, 0.0),
            subject_coverage: 0.1,
            max_distance: 3,
            min_length: 1,
            edge: 0,
            aligner: Aligner::Builtin { min_identity: 0.7 },
            overwrite: false,
            forward_extension: 6,
            reverse_extension: 6,
            flank_max_distance: None,
            flank_versions: VersionSettings {
                max_variation: DEFAULT_FLANK_VARIATION,
                min_share: DEFAULT_FLANK_SHARE,
            },
            lend_flanks: true,
            min_quality: 0.75,
            keep_failed: false,
            min_core_coverage: 0.9,
            top: 1,
            verbose: false,
            evidence: false,
            absorb: None,
            work_dir: String::new(),
        }
    }

    fn subject(allele: &str, number: usize, prefix: &str, suffix: &str) -> Subject {
        Subject {
            name: format!("{allele}.f{number}"),
            allele: allele.to_string(),
            prefix: prefix.to_string(),
            suffix: suffix.to_string(),
            reads: 9,
            source: affixes::Source::Reads,
        }
    }

    /// Rows of one donor, each given as the sequence of the search
    /// database it was matched to, its matched part and its reads.
    fn matched(rows: &[(&str, &str, i64)]) -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|_| 1))),
            ("case", Column::from_strings(rows.iter().map(|_| "D1"))),
            ("sseqid", Column::from_strings(rows.iter().map(|r| r.0))),
            ("qseq", Column::from_strings(rows.iter().map(|r| r.1))),
            (MATCHED_FROM, Column::from_ints(rows.iter().map(|_| 0))),
            ("full_count", Column::from_ints(rows.iter().map(|r| r.2))),
        ])
        .unwrap()
    }

    #[test]
    fn what_a_sequence_is_does_not_depend_on_the_flanks_it_stood_in() {
        let library = library();
        let subjects = [
            subject("A*01", 1, "GGATCCGGAT", "CTGCAGCTGC"),
            subject("A*02", 1, "GGTTCCGGAT", "CTCCAGCTGC"),
            subject("B*01", 1, "CCATGGCCAT", "GAATTCGAAT"),
            subject("P*01", 1, "CATATGCATA", "GTCGACGTCG"),
        ];
        let (a1, a2) = ("ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT");
        // One base from A*01 and two from A*02.
        let new = "ACGTACCTACGTACGTACGTACGT";
        let in_a1 = |sequence: &str| format!("GGATCCGGAT{sequence}CTGCAGCTGC");
        let in_a2 = |sequence: &str| format!("GGTTCCGGAT{sequence}CTCCAGCTGC");
        let in_b1 = |sequence: &str| format!("CCATGGCCAT{sequence}GAATTCGAAT");
        let rows = [
            // A*02 in the flanks most reads of A*01 show.
            ("A*01.f1", in_a1(a2), 30),
            ("A*02.f1", in_a2(a2), 40),
            // A new sequence, matched to either allele.
            ("A*01.f1", in_a1(new), 7),
            ("A*02.f1", in_a2(new), 5),
            ("A*01.f1", in_a1(a1), 50),
            // Flanks that are not those of the allele.
            ("A*01.f1", format!("TTTTTTTTTT{a1}AAAAAAAAAA"), 9),
            // A base that was not read, and a pseudogene.
            ("A*01.f1", in_a1(&a1.replacen("GTA", "GNA", 1)), 3),
            (
                "P*01.f1",
                "CATATGCATATTTTGGGGCCCCAAAATTTTGGGGGTCGACGTCG".to_string(),
                8,
            ),
            // B*01 without its last three bases: near enough, too short.
            ("B*01.f1", in_b1("TTGCAGGCCATACGGATCTTA"), 2),
            // Something like B*01 that is far from every allele.
            ("B*01.f1", in_b1("TTGCAAAAAAAAAACGGATCTTAAGC"), 6),
        ];
        let rows: Vec<(&str, &str, i64)> = rows.iter().map(|r| (r.0, r.1.as_str(), r.2)).collect();
        let mut frame = matched(&rows);
        let params = params();
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params).unwrap();
        assert_eq!(
            fates,
            [
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Untrimmed,
                Fate::NoBase,
                Fate::Pseudogene,
                Fate::Found,
                Fate::Far,
            ]
        );
        let steps = keep_candidates(&mut frame, &fates, &params).unwrap();
        assert_eq!(
            steps,
            [
                ("cutting off the flanks".to_string(), 9),
                ("only A, C, G and T".to_string(), 8),
                ("--max-distance".to_string(), 7),
                ("--pseudogenes".to_string(), 6),
                ("--min-relative-length".to_string(), 5),
            ]
        );
        add_allele_counts(&mut frame).unwrap();
        add_full_ratio(&mut frame).unwrap();
        let text = |name: &str| -> Vec<String> {
            frame
                .column(name)
                .unwrap()
                .iter()
                .map(|v| v.text())
                .collect()
        };
        assert_eq!(text("sseqid"), ["A*02", "A*02", "A*01", "A*01", "A*01"]);
        assert_eq!(text("gene"), ["A"; 5]);
        assert_eq!(text("aln_qseq"), [a2, a2, new, new, a1]);
        assert_eq!(
            frame.ints("aln_mismatch").unwrap(),
            [0, 0, 1, 1, 0].map(Some)
        );
        // The reads of a sequence are counted together, whatever flanks
        // it stood in, and compared with the sequence of most reads.
        assert_eq!(frame.ints("count").unwrap(), [70, 70, 12, 12, 50].map(Some));
        assert_eq!(frame.floats("ratio").unwrap()[4], Some(50.0 / 70.0));
        assert_eq!(frame.floats("full_ratio").unwrap()[0], Some(30.0 / 50.0));
        // The differences of the matched part from what it was matched to.
        assert_eq!(frame.ints("mismatch").unwrap(), [1, 0, 1, 2, 0].map(Some));
        assert_eq!(frame.ints(CORE_START).unwrap(), [Some(10); 5]);

        let names = allele_names(&frame, &library).unwrap();
        assert_eq!(names[0], "A*02");
        assert_eq!(names[1], "A*02");
        assert_eq!(names[2], names[3]);
        assert!(names[2].starts_with("A*01_S"), "{}", names[2]);
        assert_eq!(names[4], "A*01");
    }

    /// Two donors' worth of one situation: the allele in its flanks (50
    /// reads) and in other surroundings that cannot be cut off (9 and 2
    /// reads).
    fn with_other_surroundings() -> (Library, [Subject; 1], Frame) {
        let a1 = "ACGTACGTACGTACGTACGTACGT";
        let rows = [
            ("A*01.f1", format!("GGATCC{a1}CTGCAG"), 50),
            ("A*01.f1", format!("TTTTTT{a1}AAAAAA"), 9),
            ("A*01.f1", format!("CCCCCC{a1}GGGGGG"), 2),
        ];
        let rows: Vec<(&str, &str, i64)> = rows.iter().map(|r| (r.0, r.1.as_str(), r.2)).collect();
        (
            library(),
            [subject("A*01", 1, "GGATCC", "CTGCAG")],
            matched(&rows),
        )
    }

    #[test]
    fn rows_without_a_sequence_are_no_candidates() {
        let (library, subjects, mut frame) = with_other_surroundings();
        for keep_failed in [false, true] {
            let params = AllelesParams {
                keep_failed,
                ..params()
            };
            let mut candidates = frame.clone();
            let fates = cut_and_identify(&mut candidates, &library, &subjects, &params).unwrap();
            assert_eq!(fates, [Fate::Found, Fate::Untrimmed, Fate::Untrimmed]);
            keep_candidates(&mut candidates, &fates, &params).unwrap();
            assert_eq!(candidates.nrows(), 1, "--keep-untrimmed {keep_failed}");
            assert_eq!(candidates.ints("aln_mismatch").unwrap(), [Some(0)]);
        }
        // What the candidates are counted and compared with is the same.
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params()).unwrap();
        keep_candidates(&mut frame, &fates, &params()).unwrap();
        add_allele_counts(&mut frame).unwrap();
        assert_eq!(frame.ints("count").unwrap(), [Some(50)]);
        assert_eq!(frame.floats("ratio").unwrap(), [Some(1.0)]);
    }

    #[test]
    fn rows_kept_for_a_look_stand_under_the_sequences_and_change_none() {
        let (library, subjects, mut frame) = with_other_surroundings();
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params()).unwrap();
        let failed: Vec<bool> = fates.iter().map(|f| *f == Fate::Untrimmed).collect();
        let untrimmed = untrimmed_rows(&frame.filter(&failed), &library).unwrap();
        assert_eq!(untrimmed.nrows(), 2);
        assert_eq!(
            untrimmed.strs("allele_name").unwrap(),
            [
                Some("A*01_untrimmed".to_string()),
                Some("A*01_untrimmed".to_string())
            ]
        );
        assert_eq!(untrimmed.ints("count").unwrap(), [Some(9), Some(2)]);
        assert_eq!(untrimmed.floats("ratio").unwrap(), [None, None]);
        assert_eq!(untrimmed.floats("full_ratio").unwrap(), [None, None]);

        // Of them, those with the reads that are asked of a sequence.
        let thresholds = CountThresholds::same(5, 0.1);
        let kept = kept_for_a_look(&untrimmed, &thresholds).unwrap();
        assert_eq!(kept.ints("full_count").unwrap(), [Some(9)]);

        // The sequences as a run without the flag has them.
        keep_candidates(&mut frame, &fates, &params()).unwrap();
        add_allele_counts(&mut frame).unwrap();
        add_full_ratio(&mut frame).unwrap();
        let mut sequences = rank_clusters(&frame, 1).unwrap();
        let names = allele_names(&sequences, &library).unwrap();
        sequences
            .set_column("allele_name", Column::from_strings(names))
            .unwrap();
        // A column only the sequences have: empty in the rows below.
        sequences
            .push_column("copies", Column::from_floats([2.0]))
            .unwrap();
        let alone = written(&sequences, &library).unwrap();
        let table = written(&under(&sequences, &kept).unwrap(), &library).unwrap();
        assert_eq!(table.nrows(), 2);
        assert_eq!(table.names(), alone.names());
        for name in alone.names() {
            assert_eq!(
                table.column(name).unwrap().get(0).text(),
                alone.column(name).unwrap().get(0).text(),
                "{name}"
            );
        }
        assert_eq!(
            table.strs("allele_name").unwrap()[1].as_deref(),
            Some("A*01_untrimmed")
        );
        assert_eq!(table.ints(columns::DB_DISTANCE).unwrap(), [Some(0), None]);
        assert_eq!(table.floats("ratio").unwrap(), [Some(1.0), None]);
        assert_eq!(table.floats("copies").unwrap(), [Some(2.0), None]);
        assert_eq!(
            table.strs(columns::SEQUENCE).unwrap()[1]
                .as_deref()
                .unwrap_or(""),
            ""
        );
        assert!(!table.has_column(CORE_START) && !table.has_column(MATCHED_FROM));
    }
}
