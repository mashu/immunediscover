//! `preprocess merge-pairs`: one read from the two reads of each pair.
//!
//! The two files of a paired-end run hold the same fragments read from
//! both ends. Pairs are read side by side, merged on all processors
//! ([`crate::pairs`]) and written in the order of the input.

mod advice;
mod charts;
mod layout;
mod merge;
mod reader;
mod summary;
mod tables;

use std::path::PathBuf;

use crate::error::{Error, Result};
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::with_thousands;
use crate::pairs::Settings;
use crate::{info, warn};

use super::percent;

use advice::{advise, advise_on_differences};
pub use layout::{layout_of, Layout};
pub use merge::merge_pairs;
use summary::median_of_counts;
pub use summary::{
    AtCycle, AtLength, AtPosition, OfRead, SampledPair, Summary, SAMPLED_PAIRS, SAMPLED_UP_TO,
    SETTLED_QUALITY,
};
pub use tables::{
    reads_columns, settings_table, table_paths, Tables, HIGHEST_MIN_QUALITY, LENGTH_COLUMNS,
    POSITION_COLUMNS, SAMPLED_COLUMNS,
};

/// Parameters of the merge-pairs command.
#[derive(Debug, Clone)]
pub struct MergePairsParams {
    /// First reads of the pairs (R1).
    pub forward: PathBuf,
    /// Second reads of the pairs (R2), in the same order.
    pub reverse: PathBuf,
    /// Merged reads; the ending decides between FASTQ and FASTA.
    pub output: PathBuf,
    pub settings: Settings,
    /// Use only the first pairs (0 = all).
    pub max_reads: usize,
    /// Add what merging found to the name of every merged read: its
    /// expected errors, the length of the overlap and the number of
    /// bases on which the reads differed.
    pub annotate_names: bool,
}

/// Run the command: check the files, merge, report.
pub fn run(params: &MergePairsParams) -> Result<()> {
    if let Some(reason) = params.settings.refusal() {
        return Err(Error::invalid(reason));
    }
    layout_of(&params.output)?;
    inputs::check(&[
        Input::fastq(&params.forward, "first reads of the pairs (R1)"),
        Input::fastq(&params.reverse, "second reads of the pairs (R2)"),
    ])?;
    inputs::check_output(&params.output, &[&params.forward, &params.reverse])?;
    // The tables that are written beside the reads, by their names.
    let tables = table_paths(&params.output);
    for beside in [
        &tables.pairs,
        &tables.settings,
        &tables.lengths,
        &tables.qualities,
        &tables.two_reads,
        &tables.identities,
        &tables.overlaps,
        &tables.lowest_qualities,
        &tables.differences,
        &tables.sampled_pairs,
    ] {
        inputs::check_written(beside)?;
    }
    let same_file = match (params.forward.canonicalize(), params.reverse.canonicalize()) {
        (Ok(a), Ok(b)) => a == b,
        _ => params.forward == params.reverse,
    };
    if same_file {
        return Err(Error::Inputs {
            problems: vec![format!(
                "{}: this file is given for both reads of the pairs. Give the file with the first reads (R1) and the file with the second reads (R2)",
                params.forward.display()
            )],
            misplaced: false,
        });
    }

    info!(
        "Merging the read pairs of {} and {}",
        params.forward.display(),
        params.reverse.display()
    );
    let summary = merge_pairs(params)?;
    // What became of the pairs and how sure the merged reads are, as
    // tables beside the output: for a page or a script to read.
    write_tsv(&tables.pairs, &summary.outcomes_table()?)?;
    write_tsv(&tables.settings, &settings_table(&params.settings)?)?;
    write_tsv(&tables.lengths, &summary.lengths_table()?)?;
    write_tsv(&tables.qualities, &summary.qualities_table()?)?;
    write_tsv(&tables.two_reads, &summary.reads_table()?)?;
    write_tsv(&tables.identities, &summary.identities_table()?)?;
    write_tsv(&tables.overlaps, &summary.overlaps_table()?)?;
    write_tsv(&tables.lowest_qualities, &summary.lowest_qualities_table()?)?;
    write_tsv(&tables.differences, &summary.differences_table()?)?;
    write_tsv(&tables.sampled_pairs, &summary.sampled_table()?)?;
    if summary.pairs == 0 {
        warn!("The files hold no reads; nothing was merged.");
        return Ok(());
    }

    summary.outcomes_chart().show();
    if summary.merged() > 0 {
        info!(
            "Merged reads: median length {} bases; the two reads overlap by {} bases (median) and agree at every base of the overlap in {:.0} % of the pairs",
            median_of_counts(&summary.lengths),
            median_of_counts(&summary.overlaps),
            percent(summary.without_differences, summary.merged())
        );
        info!(
            "Expected errors per merged read: {:.2} on average",
            summary.expected_errors / summary.merged() as f64
        );
        if summary.staggered > 0 {
            info!(
                "In {} merged pairs ({:.1} %) a read ran past the start of the other; the ends that stuck out were left out",
                with_thousands(summary.staggered),
                percent(summary.staggered, summary.merged())
            );
        }
        if let Some(chart) = summary.lengths_chart() {
            chart.show();
        }
    }
    advise(&summary);
    advise_on_differences(&summary, &params.settings);
    if layout_of(&params.output)?.0 == Layout::Fasta && !params.annotate_names {
        info!(
            "The output holds no qualities and, with --plain-names, no expected errors in the names: `preprocess demultiplex --max-expected-errors` cannot be used on it"
        );
    }
    info!(
        "{} merged reads written to {}",
        with_thousands(summary.merged()),
        params.output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests;
