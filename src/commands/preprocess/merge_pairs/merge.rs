//! The pairs of a run merged: read in batches, merged on all processors,
//! counted, and the merged reads written in the order of the input.

use rayon::prelude::*;

use crate::error::{Error, Result};
use crate::io::compress;
use crate::io::fasta::identifier_of;
use crate::io::fastq::FastqRecord;
use crate::io::reads::write_read;
use crate::logging::Progress;
use crate::pairs::expected::{annotated_as_merged, expected_errors};
use crate::pairs::{Merger, Outcome, Report};

use super::layout::{layout_of, Layout};
use super::reader::PairReader;
use super::summary::Summary;
use super::MergePairsParams;

/// Pairs merged in one go; decides memory use, not the result.
const BATCH: usize = 1 << 14;

/// Merge the pairs of two files into `output`. When this fails, there
/// is no output: a file that holds part of the reads would look like a
/// result ([`compress::Output`]).
pub fn merge_pairs(params: &MergePairsParams) -> Result<Summary> {
    let (layout, gzip) = layout_of(&params.output)?;
    let reader = PairReader::open(&params.forward, &params.reverse)?;
    let out = compress::create(&params.output, gzip)?;
    merge_all(params, reader, out, layout)
}

fn merge_all(
    params: &MergePairsParams,
    mut reader: PairReader,
    mut out: compress::Output,
    layout: Layout,
) -> Result<Summary> {
    let failed = |e: std::io::Error| Error::io(&params.output, e);

    // One merger is made and copied for every thread: the copies share
    // the table of qualities, which takes thousands of logarithms to fill.
    let merger = Merger::new(&params.settings);
    let mut summary = Summary {
        lowest_identity: merger.lowest_percent(),
        ..Summary::default()
    };
    let mut batch: Vec<(FastqRecord, FastqRecord)> = Vec::new();
    let progress = Progress::new("Merging", "Merged", "pairs", 0);
    let limit = if params.max_reads == 0 {
        usize::MAX
    } else {
        params.max_reads
    };
    loop {
        // Records are reused between rounds to spare their memory.
        let mut filled = 0;
        while filled < BATCH && summary.pairs + filled < limit {
            if batch.len() == filled {
                batch.push(Default::default());
            }
            if !reader.read_into(&mut batch[filled])? {
                break;
            }
            filled += 1;
        }
        if filled == 0 {
            break;
        }
        let reports: Vec<Report> = batch[..filled]
            .par_iter()
            .map_init(
                || merger.clone(),
                |merger, (forward, reverse)| {
                    merger.merge(
                        forward.sequence.as_bytes(),
                        forward.quality.as_bytes(),
                        reverse.sequence.as_bytes(),
                        reverse.quality.as_bytes(),
                    )
                },
            )
            .collect();
        for (report, (forward, reverse)) in reports.iter().zip(&batch) {
            summary.add(report);
            if let Some(placed) = &report.placed {
                summary.add_reads(
                    placed,
                    merger.qualities(),
                    (forward.sequence.as_bytes(), forward.quality.as_bytes()),
                    (reverse.sequence.as_bytes(), reverse.quality.as_bytes()),
                );
                summary.add_by_differences(
                    identifier_of(&forward.description),
                    report,
                    &params.settings,
                    merger.qualities(),
                    (forward.sequence.as_bytes(), forward.quality.as_bytes()),
                    (reverse.sequence.as_bytes(), reverse.quality.as_bytes()),
                );
            }
            if let Outcome::Merged(merged) = &report.outcome {
                let expected = expected_errors(&merged.quality);
                summary.add_expected_errors(merged.sequence.len(), expected);
                let name = identifier_of(&forward.description);
                let annotated;
                let name = if params.annotate_names {
                    annotated =
                        annotated_as_merged(name, expected, merged.overlap, merged.differences);
                    annotated.as_str()
                } else {
                    name
                };
                let qualities = (layout == Layout::Fastq).then_some(merged.quality.as_slice());
                write_read(&mut out, name, &merged.sequence, qualities).map_err(failed)?;
            }
        }
        progress.add(filled);
    }
    progress.finish();
    out.finish()?;
    Ok(summary)
}
