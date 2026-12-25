//! What the log advises when few pairs are merged: what stands in the
//! way, and which settings would merge the pairs that were left out for
//! their differences.

use crate::commands::preprocess::percent;
use crate::logging::with_thousands;
use crate::pairs::outcome::REASONS;
use crate::pairs::{Outcome, Settings};
use crate::{info, warn};

use super::summary::Summary;

/// From this share of the pairs on, the pairs that overlap but differ
/// too much are worth a line of their own: they could be merged.
const WORTH_MERGING: f64 = 0.05;

/// Say how the pairs that were left out for their differences can be
/// merged, when they are many: what the share of the overlap as the only
/// limit would merge, and where to look for the reason. Other programs
/// (PEAR, for one) merge such pairs.
pub(super) fn advise_on_differences(summary: &Summary, settings: &Settings) {
    let differing = summary.by_outcome[Outcome::TooManyDifferences.index()];
    if summary.pairs == 0 || (differing as f64) < WORTH_MERGING * summary.pairs as f64 {
        return;
    }
    info!(
        "{} pairs ({:.1} %) overlap but were not merged: their reads differ {}. With long overlaps the poor ends of both reads lie in the overlap, and such pairs are many. Where the two reads differ, the base of higher quality is kept and its quality is lowered, so merging them loses little when one of the two reads is sure",
        with_thousands(differing),
        percent(differing, summary.pairs),
        settings.limits_in_words()
    );
    let with = |percent_agreeing: usize| {
        let pairs = summary
            .would_merge_by_identity
            .get(100 - percent_agreeing)
            .copied()
            .unwrap_or(0);
        format!(
            "--min-identity {} {:.0} %",
            percent_agreeing as f64 / 100.0,
            percent(pairs, summary.pairs)
        )
    };
    // What a share of the overlap would merge as the only limit: the
    // share that is set, when a number of differing bases stands in
    // its way, and lower ones, as far down as a share can be asked for.
    let set = settings.min_identity;
    let offered: Vec<String> = [90, 80, 70]
        .into_iter()
        .filter(|percent_agreeing| *percent_agreeing >= summary.lowest_identity)
        .filter(|percent_agreeing| {
            let share = *percent_agreeing as f64 / 100.0;
            share < set - 1e-9 || (settings.max_differences.is_some() && share < set + 1e-9)
        })
        .map(with)
        .collect();
    if offered.is_empty() {
        return;
    }
    info!(
        "With the share of the overlap that agrees as the only limit, these shares of all pairs would be merged: {}. {}",
        offered.join(", "),
        if settings.max_differences.is_some() {
            "Leave out --max-differences to let --min-identity decide alone, or lower --min-identity"
        } else {
            "Lower --min-identity to merge them"
        }
    );
}

/// Say what stands in the way when few pairs could be merged.
pub(super) fn advise(summary: &Summary) {
    if summary.pairs == 0 || 2 * summary.merged() >= summary.pairs {
        return;
    }
    let Some((most, reason)) = REASONS
        .iter()
        .map(|reason| (summary.by_outcome[reason.index()], reason))
        .max_by_key(|(count, _)| *count)
    else {
        return;
    };
    let hint = match reason {
        Outcome::NoOverlap => {
            "The fragments may be longer than the two reads together, so that the reads do not meet; or the two files are not the two reads of the same run"
        }
        Outcome::OverlapTooShort => {
            "The reads of these pairs overlap, on fewer bases than --min-overlap asks for: the fragments are nearly as long as the two reads together. A lower --min-overlap merges them"
        }
        Outcome::TooManyDifferences => {
            "The ends of the reads disagree where they overlap, which points to low quality towards the read ends. --min-identity or --max-differences decides how much is allowed"
        }
        Outcome::ForwardTooShort | Outcome::ReverseTooShort => {
            "Many reads are of low quality from early on, so that little is left once the end is cut off. --min-length decides how short a read may be"
        }
        Outcome::MergedTooShort | Outcome::MergedTooLong => {
            "Most merged reads are outside the lengths asked for with --min-merged-length and --max-merged-length"
        }
        Outcome::LowQuality => "Most merged reads hold a base below --min-quality",
        Outcome::MoreThanOne => {
            "The reads of most pairs can be laid on each other in more than one way that keeps the limits: they end in a stretch that the fragment repeats, and how often it repeats it cannot be read from them. When the reads of this library overlap by many bases, a higher --min-overlap leaves out the short ways"
        }
        Outcome::Staggered => {
            "In most pairs a read runs past the start of the other: the fragments are shorter than the reads. Without --discard-staggered such pairs are merged"
        }
        // Merged is no reason.
        Outcome::Merged(_) => return,
    };
    warn!(
        "Only {:.0} % of the pairs were merged; the most frequent reason ({}, {:.0} % of the pairs): {}. {hint}",
        percent(summary.merged(), summary.pairs),
        with_thousands(most),
        percent(most, summary.pairs),
        reason.in_words()
    );
}
