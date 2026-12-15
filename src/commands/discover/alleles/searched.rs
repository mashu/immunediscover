//! The search database of a run: every allele that is searched, in
//! every version of its flanks, learned from the reads or taken from an
//! earlier run on the same reads, alleles and settings.

use std::collections::HashMap;

use super::flanks::versions;
use super::flanks::{self, ExtensionSettings, Subject};
use super::identity::Library;
use super::messages::{numbered, too_short_message};
use super::params::AllelesParams;
use super::pieces::{self, Flanking, Piece};
use super::plate::Plate;
use super::said::{self, Note};
use super::workdir::{content_of, Fingerprint, WorkLayout};
use crate::align::chance::ChanceLimits;
use crate::error::{Error, Result};
use crate::seq::Allele;
use crate::{info, warn};

/// The sequences of the search database of this run: every allele that
/// is searched, in every version of its flanks.
///
/// They are learned from the reads, or taken from an earlier run on the
/// same reads, alleles and settings. The search database, the table of
/// its flanks and what the learning had to say are written together and
/// are valid together: all carry the key of everything they were made
/// from. What was said when they were learned is said again whenever
/// they are used.
pub(super) fn searched_sequences(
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
        let searched = flanks::load_subjects(&layout.flanks)?;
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
        flanks::learn_flanks(&searched_entries, &settings, |each| match &*plate {
            Some(opened) => opened.each_bases(each),
            None => {
                *plate = Some(Plate::open(&params.input, each)?);
                Ok(())
            }
        })?
    } else {
        flanks::without_flanks(&searched_entries)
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
                super::messages::flanks::no_agreement_message(&flanks.no_agreement),
                params.input.display(),
                super::messages::flanks::AS_THEY_ARE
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
    flanks::save_subjects(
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
pub(super) fn flanking_of_pieces(params: &AllelesParams) -> Flanking {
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
pub(super) fn flanks_of_pieces(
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
                source: flanks::Source::Gene,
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
pub(super) fn pieces_of(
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
