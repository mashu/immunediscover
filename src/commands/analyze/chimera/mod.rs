//! `analyze chimera`: which of the reported sequences are chimeras.
//!
//! While the fragments of a well are amplified, a copy that was left
//! unfinished can be finished on another fragment. The result starts like
//! one sequence of the well and ends like another: a chimera. It is made
//! in the well, from two sequences that are there, and in small amounts.
//!
//! That gives the four questions asked here of every sequence:
//!
//! 1. Is it, in a well, the start of one sequence with more reads joined
//!    to the end of another, with a stretch between them where the two
//!    are alike (the place where the copying can have changed over)? The
//!    two may be of any gene.
//! 2. Do all donors that have the sequence also have two such sequences?
//!    A donor that has it without them shows that it exists on its own,
//!    unless its reads there are so few that they can have come from
//!    another well ([`super::wells`]).
//! 3. How many reads does it have beside the rarer of the two? A chimera
//!    has a small share; an allele has about as many as other alleles.
//! 4. Do its bases say chimera? Two alleles of a gene differ at few
//!    bases, so a sequence that is one base from an allele is also the
//!    start of that allele joined to the end of another that has the
//!    base. The model of CHMMera ([`hmm`]) weighs a join of
//!    two sequences of the well against copying errors in one of them.
//!
//! Every sequence gets one answer, `yes`, `no` or `unclear`, with the
//! numbers behind it and a sentence that says why. A sequence that
//! exists on its own in some donors can still be a chimera in others, so
//! every row also says what holds in its well.
//!
//! One file for each job: the wells and their sequences, every sequence
//! of a well once ([`plate`]); a sequence as two others joined
//! ([`join`]); the model of CHMMera ([`hmm`]) and the error rate of the
//! plate ([`errors`]) behind the fourth question; the answer and the
//! sentence that says why ([`verdict`]); and the columns ([`table`]). A
//! donor is a name of the column `donor`: one in two wells is counted once.

pub mod errors;
pub mod hmm;
pub mod join;
pub mod plate;
pub mod table;
pub mod verdict;
mod words;

use std::collections::HashMap;
use std::path::PathBuf;

use self::errors::{CopySettings, MIN_COPIES};
use self::hmm::{Mutation, BASE_MUTATION};
use self::plate::Plate;
use self::verdict::{Answer, Bases, Rules, Verdict};
use self::words::{chance, donors, percent};
use super::results::{self, Needs, Row, COUNT, SEQUENCE, WELL};
use super::wells::{self, Holder};
use crate::error::Result;
use crate::frame::Frame;
use crate::info;
use crate::io::index_sheet::{read_sheet, sheet_input};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;

#[derive(Debug, Clone)]
pub struct ChimeraParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Bases that the two sequences must have in common where they join.
    pub min_overlap: usize,
    /// A chimera has at most this share of the reads of the rarer of its
    /// two sequences; with twice the share or more it is none.
    pub max_parent_ratio: f64,
    /// A chimera has at least this probability of being one from its
    /// bases alone.
    pub min_probability: f64,
    /// Take the mutation rate of the model from the errors of the plate
    /// instead of estimating it per sequence as CHMMera does.
    pub error_rate_from_plate: bool,
    /// The index sheet of the plate. With it the table also says of
    /// every row whether its reads could have come from another well
    /// ([`super::wells`]), and the answers take it into account.
    pub indices: Option<PathBuf>,
}

/// Make sure that everything that is read can be, and the result
/// written, before anything is done.
fn check(params: &ChimeraParams, needs: &Needs<'_>) -> Result<()> {
    let mut needed = vec![needs.donor, needs.allele, SEQUENCE, COUNT];
    if needs.numbered_wells {
        needed.push(WELL);
    }
    let mut read = vec![Input::table(&params.input, "sequences per donor").columns(&needed)];
    if let Some(indices) = &params.indices {
        read.push(sheet_input(indices));
    }
    inputs::check(&read)?;
    inputs::check_output_gz(&params.output, &[&params.input])
}

/// Where the model takes its mutation rates from when the error rate of
/// the plate is asked for: that rate, or CHMMera's own estimate per
/// sequence when it cannot be measured.
fn measured(plate: &Plate, table: &Frame, params: &ChimeraParams) -> Result<Mutation> {
    let copies = CopySettings {
        max_share: params.max_parent_ratio,
        min_overlap: params.min_overlap,
    };
    let rate = plate.error_rate(table, &params.input, copies)?;
    Ok(match rate {
        Ok(rate) => {
            info!(
                "Error rate of the plate: {} of the bases of a copy are wrong, measured on {} copies with one error in {}. The model takes this as its mutation rate",
                percent(rate.per_base),
                rate.copies,
                donors(rate.donors)
            );
            Mutation::Given(rate.per_base)
        }
        Err(copies) => {
            info!(
                "The error rate of the plate cannot be measured: that takes at least {MIN_COPIES} sequences with one copying error, and the table holds {copies} (they differ at one base from a sequence with more reads in the same well, could not be two sequences of the well joined, and have reads enough to be reported for certain). The mutation rates of CHMMera are used instead"
            );
            Mutation::Estimated(BASE_MUTATION)
        }
    })
}

/// Say how many sequences are chimeras, and what makes one.
fn say_answers(
    params: &ChimeraParams,
    mutation: Mutation,
    rows: &[Row],
    judged: &[(Verdict, Answer)],
) {
    // One count per different sequence, not per row.
    let by_sequence: HashMap<&str, Answer> = rows
        .iter()
        .zip(judged)
        .map(|(row, (verdict, _))| (row.sequence.as_str(), verdict.cause.answer()))
        .collect();
    let count = |answer: Answer| by_sequence.values().filter(|held| **held == answer).count();
    info!(
        "{} different sequences: {} chimeras, {} unclear, {} that are none",
        by_sequence.len(),
        count(Answer::Yes),
        count(Answer::Unclear),
        count(Answer::No)
    );
    info!(
        "A chimera starts like one sequence with more reads in the well and ends like another, with at least {} bases where the two are alike; no donor has it without two such sequences, but for a few reads that can have come from another well; it has at most {} of the reads of the rarer of the two; and from its bases alone the probability of a chimera is at least {}",
        params.min_overlap,
        percent(params.max_parent_ratio),
        chance(params.min_probability)
    );
    info!(
        "The probability from the bases is that of the model of CHMMera (Chernyshev et al., Bioinformatics 2025, doi:10.1093/bioinformatics/btaf576), with the sequences that have more reads in the well as references{}",
        if matches!(mutation, Mutation::Given(_)) {
            " and the error rate of the plate as its mutation rate"
        } else {
            ""
        }
    );
}

/// Say of how many rows the reads could have come from another well.
fn say_spread(holders: &[Option<&Holder>]) {
    let rows_with = |holds: fn(&Holder) -> bool| {
        holders
            .iter()
            .flatten()
            .filter(|holder| holds(holder))
            .count()
    };
    info!(
        "Reads from other wells: of {} rows, {} have a sequence of which another well has at least {} times the reads; in {} of them such a well shares an index with the well of the row or lies beside it, so that the reads could have come from there",
        holders.len(),
        rows_with(|holder| holder.with_more > 0),
        wells::MUCH_MORE,
        rows_with(|holder| !holder.tied.is_empty())
    );
}

/// Run the command: the table with the answer for every sequence.
pub fn run(params: &ChimeraParams) -> Result<()> {
    let needs = Needs {
        numbered_wells: params.indices.is_some(),
        ..Plate::NEEDS
    };
    check(params, &needs)?;
    info!(
        "Chimeras: which sequences were joined from two others while the fragments were amplified?"
    );
    // Everything that is read is read and checked before any work.
    let (mut table, rows) = results::read(&params.input, &needs)?;
    let sheet = params.indices.as_deref().map(read_sheet).transpose()?;
    if let Some((sheet, file)) = sheet.as_deref().zip(params.indices.as_deref()) {
        wells::check_donors(&rows, &params.input, sheet, file)?;
    }
    let plate = Plate::of(&rows);
    let mutation = if params.error_rate_from_plate {
        measured(&plate, &table, params)?
    } else {
        Mutation::Estimated(BASE_MUTATION)
    };
    let rules = Rules {
        max_ratio: params.max_parent_ratio,
        bases: Bases::new(params.min_probability, mutation),
    };
    let spread = sheet.as_deref().map(|sheet| plate.spread(sheet));
    let judged = plate.judge(&rules, params.min_overlap, mutation, spread.as_ref());

    table::add_columns(&mut table, &judged)?;
    if params.error_rate_from_plate {
        let per_base = match mutation {
            Mutation::Given(rate) => Some(rate),
            Mutation::Estimated(_) => None,
        };
        table::add_error_rate(&mut table, per_base)?;
    }
    say_answers(params, mutation, &rows, &judged);
    if let Some(spread) = &spread {
        let holders = plate.holders(spread);
        wells::add_columns(&mut table, &holders)?;
        say_spread(&holders);
    }
    let output = always_gz(&params.output);
    write_tsv_gz(&output, &table)?;
    info!("Result saved in {}", output.display());
    Ok(())
}
