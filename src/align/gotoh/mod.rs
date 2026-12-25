//! Alignment of a database sequence inside a read, with affine gaps.
//!
//! The *subject* (an allele, usually with the bases recorded around it) is
//! aligned from its first to its last base. The *read* is longer and only
//! the part that matches takes part: the bases before and after it cost
//! nothing. This is the semi-global alignment of Gotoh's algorithm, the
//! right model for a gene sitting somewhere inside a read.
//!
//! A read may also start or end in the middle of the subject. With
//! [`Ends::ReadMayEndInside`] the part of the subject that hangs over an
//! end of the read is left out, but only there: a subject is never cut
//! short while the read still goes on, so differences near the ends of an
//! allele are reported instead of being clipped away.
//!
//! Of all the ways to lay the subject on the read, one is the alignment.
//! The rules that single it out, in this order:
//!
//! 1. the least cost: a mismatch and a base in a gap cost the same, a pair
//!    with a base that was not read costs nothing, and a base of the
//!    subject beyond an end of the read costs less than a difference
//!    ([`Scoring::difference_cost`], [`Scoring::beyond_cost`]);
//! 2. the best score, so that the bases of a gap lie together and a
//!    mismatch is shown rather than a gap where both cost the same;
//! 3. the end that comes first: the lowest diagonal on which such a layout
//!    ends, which puts the end of the subject inside the read rather than
//!    beyond it;
//! 4. the fewest bases of the subject before the start of the read;
//! 5. the fewest pairs with a base that was not read;
//! 6. the gaps as far to the left as that allows.
//!
//! An alignment therefore never shows more differences than the two
//! sequences need, and what is counted without an alignment
//! ([`super::edits`]) is what the alignment costs.
//!
//! A subject may be a *core* between two flanks, and the question which
//! bases of the read stand in place of the core
//! ([`align_core_between_flanks`]). Where core and flank meet, several
//! layouts often cost the same: a base the read lacks may be the last of
//! the flank or the first of the core. Two rules more then single out the
//! layout: right after the least cost, the fewest differences in the
//! flanks; right after the best score, the fewest bases of the read in the
//! flanks. What differs is the core's wherever it can be, and so is what
//! core and flank both claim, at both ends of the core alike. (The rules
//! after these know a left and a right.)
//!
//! Only the cells of a [`Band`] of diagonals are computed. A read position
//! `j` paired with subject position `i` lies on diagonal `j - i`.
//!
//! One file for each job: the scores and what they cost ([`scoring`]),
//! where the read may end and which diagonals are computed ([`band`]), the
//! rules as numbers that are added up ([`weights`]), and the alignment that
//! comes out ([`path`]). Here is the table that is gone through.

mod band;
mod path;
mod scoring;
mod weights;

#[cfg(test)]
pub(crate) mod tests;

use std::ops::Range;

pub use self::band::{Band, Ends};
pub use self::path::{Op, Path};
pub use self::scoring::Scoring;
use self::weights::{Value, Weights, START, UNREACHABLE};
use crate::distance::same_base;

/// Memory reused between alignments.
#[derive(Debug, Default)]
pub struct Workspace {
    best: Vec<Value>,
    deletion: Vec<Value>,
    trace: Vec<u8>,
}

/// Where the best value of a cell comes from (two lowest trace bits).
const FROM_PAIR: u8 = 0;
const FROM_INSERTION: u8 = 1;
const FROM_DELETION: u8 = 2;
const FROM_START: u8 = 3;
const SOURCE: u8 = 0b11;
/// The insertion ending here continues one that was already open.
const INSERTION_EXTENDS: u8 = 0b0100;
/// The deletion ending here continues one that was already open.
const DELETION_EXTENDS: u8 = 0b1000;

/// Align `subject` inside `read` within `band`: the alignment that the
/// rules at the top of this file single out among those that start on
/// one of the diagonals `band.starts` and stay on the diagonals
/// `band.cells`.
///
/// `None` if the band holds no alignment at all, or if its table has
/// more cells than can be counted.
pub fn align(
    subject: &[u8],
    read: &[u8],
    scoring: &Scoring,
    band: Band,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let whole = 0..subject.len();
    align_in_band(subject, whole, read, scoring, band, ends, workspace)
}

/// [`align`] for a subject of which the bases `core` stand between two
/// flanks.
fn align_in_band(
    subject: &[u8],
    core: Range<usize>,
    read: &[u8],
    scoring: &Scoring,
    band: Band,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let m = subject.len();
    let n = read.len();
    if m == 0 || n == 0 {
        return None;
    }
    let (rows, columns) = (isize::try_from(m).ok()?, isize::try_from(n).ok()?);
    let overhang = ends == Ends::ReadMayEndInside;
    // Diagonals beyond the corners of the table hold no cell.
    let lowest = band.cells.0.max(-rows);
    let highest = band.cells.1.min(columns);
    if lowest > highest {
        return None;
    }
    let width = (highest - lowest) as usize + 1;
    let cells = (m + 1).checked_mul(width)?;
    let may_start = |diagonal: isize| (band.starts.0..=band.starts.1).contains(&diagonal);
    // Read position of band column `c` in row `i` (may be out of range).
    let read_position = |i: usize, c: usize| i as isize + lowest + c as isize;

    let weights = Weights::new(scoring, &core, m, n)?;

    workspace.best.clear();
    workspace.best.resize(width, UNREACHABLE);
    workspace.deletion.clear();
    workspace.deletion.resize(width, UNREACHABLE);
    workspace.trace.clear();
    workspace.trace.resize(cells, FROM_START);
    let best = &mut workspace.best;
    let deletion = &mut workspace.deletion;
    let trace = &mut workspace.trace;

    // Row 0: before the first base of the subject, at any read position
    // whose diagonal is a start.
    for (c, cell) in best.iter_mut().enumerate() {
        let j = read_position(0, c);
        if (0..=columns).contains(&j) && may_start(j) {
            *cell = START;
        }
    }

    // The ends: (value with the bases beyond the read, row, column).
    let mut hanging: Option<(Value, usize, usize)> = None;
    for i in 1..=m {
        let base = subject[i - 1];
        let steps = weights.steps(i);
        let row = &mut trace[i * width..(i + 1) * width];
        let mut left = UNREACHABLE;
        let mut insertion = UNREACHABLE;
        for c in 0..width {
            let j = read_position(i, c);
            if j < 0 || j > columns {
                best[c] = UNREACHABLE;
                deletion[c] = UNREACHABLE;
                left = UNREACHABLE;
                insertion = UNREACHABLE;
                continue;
            }
            let j = j as usize;
            let mut code = FROM_PAIR;
            // The base of the subject without a partner: after the cell
            // above, which is the next band column of the row before.
            let (above, above_deletion) = if c + 1 < width {
                (best[c + 1], deletion[c + 1])
            } else {
                (UNREACHABLE, UNREACHABLE)
            };
            let open_deletion = above.plus(steps.opened_deletion);
            let extend_deletion = above_deletion.plus(steps.extended_deletion);
            let delete = if extend_deletion < open_deletion {
                code |= DELETION_EXTENDS;
                extend_deletion
            } else {
                open_deletion
            };
            let mut value;
            if j == 0 {
                // No read base yet: the subject starts before the read
                // here, if it may, or its bases so far are missing.
                insertion = UNREACHABLE;
                value = UNREACHABLE;
                if overhang && i < m && may_start(-(i as isize)) {
                    value = Value {
                        before: i as i64,
                        ..START.plus(weights.beyond(i))
                    };
                    code = (code & !SOURCE) | FROM_START;
                }
            } else {
                // `best[c]` still holds the row above: the cell on the
                // diagonal.
                value = match same_base(base, read[j - 1]) {
                    Some(true) => best[c].plus(steps.equal),
                    Some(false) => best[c].plus(steps.different),
                    None => best[c].plus_unread(steps.unread),
                };
                let open_insertion = left.plus(steps.opened_insertion);
                let extend_insertion = insertion.plus(steps.extended_insertion);
                insertion = if extend_insertion < open_insertion {
                    code |= INSERTION_EXTENDS;
                    extend_insertion
                } else {
                    open_insertion
                };
            }
            // A pair is preferred to a gap, a deletion to an insertion.
            if delete < value {
                value = delete;
                code = (code & !SOURCE) | FROM_DELETION;
            }
            if j > 0 && insertion < value {
                value = insertion;
                code = (code & !SOURCE) | FROM_INSERTION;
            }
            best[c] = value;
            deletion[c] = delete;
            row[c] = code;
            left = value;
        }
        if overhang && i < m {
            let c = columns - i as isize - lowest;
            if (0..width as isize).contains(&c) {
                let c = c as usize;
                if best[c].is_reached() {
                    // The rest of the subject lies beyond the read. Later
                    // rows end on lower diagonals: they win ties.
                    let value = best[c].plus(weights.beyond(m - i));
                    if hanging.is_none_or(|(held, _, _)| value.cmp_end(&held).is_le()) {
                        hanging = Some((value, i, c));
                    }
                }
            }
        }
    }

    // The end with the whole subject aligned; the leftmost wins ties,
    // and wins them against the ends beyond the read, which lie on
    // higher diagonals.
    let mut end: Option<(Value, usize, usize)> = None;
    for (c, &value) in best.iter().enumerate() {
        let j = read_position(m, c);
        if (0..=columns).contains(&j)
            && value.is_reached()
            && end.is_none_or(|(least, _, _)| value.cmp_end(&least).is_lt())
        {
            end = Some((value, m, c));
        }
    }
    if let Some(candidate) = hanging {
        if end.is_none_or(|(least, _, _)| candidate.0.cmp_end(&least).is_lt()) {
            end = Some(candidate);
        }
    }
    let (_, end_row, end_column) = end?;

    // Walk back from the end.
    #[derive(PartialEq)]
    enum State {
        Best,
        Insertion,
        Deletion,
    }
    let mut ops: Vec<Op> = Vec::with_capacity(m + 8);
    let (mut i, mut c) = (end_row, end_column);
    let mut state = State::Best;
    let subject_end = end_row;
    let read_end = read_position(end_row, end_column) as usize;
    let (subject_start, read_start) = loop {
        let j = read_position(i, c) as usize;
        let code = trace[i * width + c];
        match state {
            State::Best => match code & SOURCE {
                FROM_START => break (i, j),
                FROM_PAIR => {
                    ops.push(Op::of_pair(subject[i - 1], read[j - 1]));
                    i -= 1;
                }
                FROM_DELETION => state = State::Deletion,
                _ => state = State::Insertion,
            },
            State::Insertion => {
                ops.push(Op::Insertion);
                if code & INSERTION_EXTENDS == 0 {
                    state = State::Best;
                }
                c -= 1;
            }
            State::Deletion => {
                ops.push(Op::Deletion);
                if code & DELETION_EXTENDS == 0 {
                    state = State::Best;
                }
                i -= 1;
                c += 1;
            }
        }
    };
    ops.reverse();
    Some(Path {
        score: scoring.score_of(&ops),
        subject_start,
        subject_end,
        read_start,
        read_end,
        ops,
    })
}

/// What the first band of [`align_core_between_flanks`] allows, in
/// differences.
///
/// Chosen: a read of an allele that the database holds has fewer, so one
/// narrow table is enough for nearly every read. The value has no say in
/// the alignment: whatever costs more is aligned again in a wider band.
const FIRST_ALLOWANCE: i64 = 4;

/// Align a subject of which the bases `core` stand between two flanks:
/// the alignment that the rules at the top of this file single out among
/// *all* layouts of the subject on the read. The bases of the read that
/// stand between the two flanks, those in addition at either end of the
/// core among them, are what the read shows in place of the core.
///
/// Nothing needs to be known of where the layout lies. The band holds
/// every layout up to some cost. An alignment in it that costs no more is
/// therefore the best there is; otherwise the band is computed again for
/// twice the cost, if need be until it holds every cell.
pub fn align_core_between_flanks(
    subject: &[u8],
    core: Range<usize>,
    read: &[u8],
    scoring: &Scoring,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let (m, n) = (subject.len(), read.len());
    // A subject longer than the read has at least the bases it is longer
    // by beyond the read or without a partner.
    let longer_by = m.saturating_sub(n) as i64;
    let mut allowed = scoring.difference_cost() * (FIRST_ALLOWANCE + longer_by);
    loop {
        let band = Band::of_cost(allowed, m, n, scoring, ends);
        let path = align_in_band(subject, core.clone(), read, scoring, band, ends, workspace);
        let proved = path.as_ref().is_some_and(|path| {
            let beyond = m - (path.subject_end - path.subject_start);
            scoring.cost_of(&path.ops, beyond) <= allowed
        });
        if proved || band.is_whole(m, n) {
            return path;
        }
        allowed = allowed.saturating_mul(2);
    }
}
