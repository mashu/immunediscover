//! What the log says of a run: what became of the reads, and the reads
//! of every donor as a chart.

use std::collections::BTreeMap;
use std::path::Path;

use crate::commands::preprocess::percent;
use crate::logging::chart::{Bar, Bars};
use crate::logging::{counted, some_of, with_thousands};
use crate::{info, warn};

use super::counts::Counts;
use super::of_wells::OfWell;
use super::DemultiplexParams;

/// A donor with less than this share of the median number of reads is
/// marked as low.
const LOW_SHARE: f64 = 0.1;

/// Reads per donor as a chart, most reads first. Donors far below the
/// usual number are marked: their wells may have failed.
pub(super) fn reads_per_donor(per_donor: &[(String, usize)]) -> Bars {
    let reads: usize = per_donor.iter().map(|(_, count)| count).sum();
    let bars = per_donor
        .iter()
        .map(|(donor, count)| Bar::new(donor, *count))
        .collect();
    let chart = Bars::new(
        format!(
            "Reads per donor ({} donors, {} reads)",
            per_donor.len(),
            with_thousands(reads)
        ),
        bars,
    )
    .mark_low(LOW_SHARE);
    if chart.low_count() > 0 {
        warn!(
            "{} of {} donors have less than {:.0} % of the usual number of reads (marked \"low\" in the chart); their results will be weak",
            chart.low_count(),
            per_donor.len(),
            100.0 * LOW_SHARE
        );
    }
    chart
}

/// Name the wells of the sheet that no read was given to, by their
/// numbers. Without a word they would be missed: such a well has no row
/// in the table of the reads, nor in any table made from it.
pub(super) fn report_empty_wells(of_wells: &BTreeMap<usize, OfWell>) {
    /// Chosen: a row of a plate has 12 wells.
    const NAMED: usize = 12;
    let empty: Vec<String> = of_wells
        .iter()
        .filter(|(_, of)| of.reads() == 0)
        .map(|(well, _)| well.to_string())
        .collect();
    // A run without any read says so by itself.
    if empty.is_empty() || empty.len() == of_wells.len() {
        return;
    }
    warn!(
        "{} of the index sheet got no read: {}. No later table has a row of {}. Check the indices of these rows and whether these wells amplified",
        counted(empty.len(), "well", "wells"),
        some_of(&empty, NAMED),
        if empty.len() == 1 { "it" } else { "them" }
    );
}

/// More than this share of the reads given to a donor lay the other way:
/// the run was read so, and not a library with fragments in both
/// directions. Chosen: of such a library about half do.
const NEARLY_ALL: f64 = 0.9;

/// Say how many of the reads given to a donor lay the other way.
fn report_turned(counts: &Counts) {
    if counts.turned == 0 {
        return;
    }
    let share = counts.turned as f64 / counts.assigned as f64;
    let turned = format!(
        "{} of these ({:.1} %) carry their indices when read from their other end; they were turned round, so that all reads of the table lie one way",
        with_thousands(counts.turned),
        100.0 * share
    );
    if share > NEARLY_ALL {
        warn!(
            "{turned}. Nearly all reads of the run lay the other way: the two files may have been given to `preprocess merge-pairs` in the wrong order (the first reads, R1, come first), which does no harm, or the index sheet describes the reads from their other end. In that case no later step finds an allele: give the sheet with the reverse complement of each reverse index as the forward index, and that of each forward index as the reverse index"
        );
    } else {
        info!("  - {turned}");
    }
}

/// Say what became of the reads: how many were given to a donor, and how
/// many were not, by reason. `unassigned` is the file the reads without
/// a pair of indices were written to, if they were.
pub(super) fn report_counts(
    counts: &Counts,
    params: &DemultiplexParams,
    unassigned: Option<&Path>,
) {
    if counts.reads == 0 {
        return;
    }
    info!(
        "Of {} reads, {} ({:.1} %) were given to a donor",
        with_thousands(counts.reads),
        with_thousands(counts.assigned),
        percent(counts.assigned, counts.reads)
    );
    report_turned(counts);
    if counts.too_short > 0 {
        info!(
            "  - {} ({:.1} %) carry a pair of indices but are shorter than {} bases (--min-length) and are left out",
            with_thousands(counts.too_short),
            percent(counts.too_short, counts.reads),
            params.min_length
        );
    }
    if let Some(limit) = params
        .max_expected_errors
        .filter(|_| counts.too_many_errors > 0)
    {
        info!(
            "  - {} ({:.1} %) carry a pair of indices but have more than {limit} expected errors (--max-expected-errors) and are left out",
            with_thousands(counts.too_many_errors),
            percent(counts.too_many_errors, counts.reads)
        );
    }
    if counts.left_out > 0 {
        info!(
            "  - {} ({:.1} %) carry the pair of indices of a donor that --donor-pattern leaves out",
            with_thousands(counts.left_out),
            percent(counts.left_out, counts.reads)
        );
    }
    // Fewer than half of the reads belong to a donor of the sheet: say
    // so, whatever the reason. The reads of donors that were not asked
    // for are no sign of a fault.
    let of_donors = counts.assigned + counts.left_out;
    if 2 * of_donors < counts.reads {
        warn!(
            "Only {:.0} % of the reads were given to a donor{}.",
            percent(of_donors, counts.reads),
            if counts.left_out > 0 {
                ", those of the donors left out by --donor-pattern included"
            } else {
                ""
            }
        );
    }
    if counts.unassigned == 0 {
        return;
    }
    let kept = unassigned
        .map(|file| format!("; they are written to {}", file.display()))
        .unwrap_or_default();
    info!(
        "  - {} ({:.1} %) carry no pair of indices of the sheet{kept}",
        with_thousands(counts.unassigned),
        percent(counts.unassigned, counts.reads)
    );
    if 2 * counts.unassigned > counts.reads {
        warn!(
            "More than half of the reads carry no pair of indices of the sheet, in either direction. Check the index sequences: the forward index as it stands at the start of a read, the reverse index as it stands at its end"
        );
    }
}
