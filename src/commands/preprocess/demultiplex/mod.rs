//! `preprocess demultiplex`: assign reads to plate wells and donors by
//! their forward and reverse index sequences.
//!
//! The table of the reads is written while the reads are read. Of the
//! reads that are given to donors the command keeps counts per well and
//! a sum of every name: the table never gives one name to two reads,
//! because the commands that read it tell the reads apart by their
//! names.

mod assign;
mod checks;
mod counts;
mod fate;
mod given;
mod of_wells;
mod read_files;
mod report;
mod written;

use std::path::{Path, PathBuf};

use fancy_regex::Regex;

use super::array_index::{self, file_name, Requested};
use super::percent;
use super::wells::wells_of;
use crate::error::{Error, Result};
use crate::io::index_sheet::{read_sheet, sheet_input};
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::{counted, with_thousands};
use crate::{info, warn};

use assign::{demultiplex, ReadsOfRun};
use checks::{
    donors_can_name_files, given_twice, rows_are_told_apart_either_way, some_donor_is_kept,
};
pub use counts::{Counts, DONOR_LEFT_OUT};
use fate::Rule;
use given::Given;
use of_wells::well_statistics;
pub use of_wells::WELL_COLUMNS;
use read_files::{split_file, ReadFiles};
use report::{reads_per_donor, report_counts, report_empty_wells};
pub use written::Written;

/// Parameters of the demultiplex command.
#[derive(Debug, Clone)]
pub struct DemultiplexParams {
    /// The reads of the plate, one read per fragment: FASTQ, or FASTA
    /// when the qualities were not kept.
    pub reads: PathBuf,
    /// Further files of reads of the same plate, read after `reads` with
    /// the same index sheet. All reads go into the one table.
    pub more_reads: Vec<PathBuf>,
    pub indices: PathBuf,
    pub output: PathBuf,
    /// Reads shorter than this are dropped.
    pub min_length: usize,
    /// Also write one file of reads per donor next to the input.
    pub split: bool,
    /// The array index before the forward index of a well: none, the
    /// one given, or the one found out from the reads.
    pub array_index: Requested,
    /// Keep only donors in whose name this pattern is found.
    pub donor_pattern: Option<Regex>,
    /// Write the reads that carry no pair of indices of the sheet to a
    /// file next to the output.
    pub save_unassigned: bool,
    /// Leave out reads with more expected errors than this.
    pub max_expected_errors: Option<f64>,
}

/// Run the command: demultiplex, report, and write the read table.
pub fn run(params: &DemultiplexParams) -> Result<()> {
    // The files of reads, in the order in which they are read.
    let files: Vec<&Path> = std::iter::once(&params.reads)
        .chain(&params.more_reads)
        .map(PathBuf::as_path)
        .collect();
    let mut needed: Vec<Input<'_>> = files
        .iter()
        .map(|file| Input::reads(file, "reads of the sequencing run"))
        .collect();
    needed.push(sheet_input(&params.indices));
    inputs::check(&needed)?;
    given_twice(&files)?;
    // The reads without indices of all files go into one file, which is
    // FASTQ or FASTA: the files must be of one kind.
    let with_qualities = !inputs::is_fasta(&params.reads);
    if let Some(other) = files
        .iter()
        .find(|file| inputs::is_fasta(file) == with_qualities)
    {
        return Err(Error::invalid(format!(
            "{} and {} are of different kinds: one has qualities (FASTQ), the other has none (FASTA). Give the reads of all files in the same format",
            params.reads.display(),
            other.display()
        )));
    }
    // The sheet and the options are read before anything is written: a
    // sheet that cannot say where a read belongs is refused here.
    let sheet = read_sheet(&params.indices)?;
    if params.split {
        donors_can_name_files(&sheet, &params.indices)?;
    }
    let wells = wells_of(&sheet, params.donor_pattern.as_ref())?;
    if params.array_index == Requested::None {
        rows_are_told_apart_either_way(&sheet, &params.indices)?;
    }
    let mut given: Vec<&Path> = files.clone();
    given.push(&params.indices);
    let written = Written::of(&params.output);
    // The result is named without `.gz` and written with it: `demux.tsv`
    // and `demux.tsv.gz` name one result, with one record.
    inputs::check_output_gz(&written.result, &given)?;
    // Every file the run writes: one that is also read, or is the log
    // of the run, is found now and not when the plate has been read.
    written.check(&given)?;
    if params.split {
        if written.split.exists() && !written.split.is_dir() {
            return Err(Error::Inputs {
                problems: vec![format!(
                    "{} (output): with --split the reads of every donor are written into a folder of this name, and a file lies there. Move it away, or choose another name for OUTPUT",
                    written.split.display()
                )],
                misplaced: false,
            });
        }
        for row in sheet.iter().filter(|row| row.is_used()) {
            inputs::check_written(&split_file(&written.split, &row.donor, with_qualities))?;
        }
    }

    if files.len() > 1 {
        info!(
            "{} files of reads with one index sheet: their reads go into one table",
            files.len()
        );
    }
    info!(
        "The index sheet {} has {}, one for every well",
        params.indices.display(),
        counted(sheet.len(), "row", "rows")
    );
    let unused = sheet.iter().filter(|row| !row.is_used()).count();
    if unused > 0 {
        info!(
            "{} of the index sheet {} an index: {} {} place and {} no read",
            counted(unused, "row", "rows"),
            if unused == 1 { "lacks" } else { "lack" },
            if unused == 1 {
                "its well keeps"
            } else {
                "these wells keep"
            },
            if unused == 1 { "its" } else { "their" },
            if unused == 1 { "takes" } else { "take" }
        );
    }
    if let Some(pattern) = &params.donor_pattern {
        some_donor_is_kept(pattern, &wells, &params.indices)?;
    }
    let (array_indices, detected) =
        array_index::resolve(&params.array_index, &files, &wells, &params.indices)?;
    // What the reads of a file showed decides for that file.
    if params.array_index == Requested::Auto && array_indices.iter().any(Option::is_none) {
        rows_are_told_apart_either_way(&sheet, &params.indices)?;
    }

    let rule = Rule {
        wells: &wells,
        min_length: params.min_length,
        max_expected_errors: params.max_expected_errors,
    };
    let reads_of_run: Vec<ReadsOfRun<'_>> = files
        .iter()
        .zip(&array_indices)
        .map(|(path, array_index)| ReadsOfRun {
            path,
            array_index: array_index.as_ref(),
        })
        .collect();
    // The reads are written as they are given to their donors, a piece at
    // a time; of the whole plate only counts and the sums of the names
    // are kept.
    let mut read_files = ReadFiles::new(
        with_qualities,
        params.split,
        params.save_unassigned,
        &written,
    );
    let mut given = Given::new(&written.table, &wells)?;
    let mut counts = Counts::default();
    let mut per_file: Vec<Counts> = Vec::new();
    for place in 0..reads_of_run.len() {
        let of_file = demultiplex(&reads_of_run, place, &rule, &mut read_files, &mut given)?;
        counts.add(&of_file);
        per_file.push(of_file);
    }
    read_files.finish()?;
    if counts.assigned == 0 {
        warn!("No read was given to a donor.");
    }
    let (of_wells, mut per_donor) = given.finish()?;
    let unassigned = (params.save_unassigned && counts.unassigned > 0)
        .then(|| written.unassigned(with_qualities));
    report_counts(&counts, params, unassigned);
    // Which file gave how much: a library that did not amplify shows here.
    if files.len() > 1 {
        info!("What every file of reads gave:");
        for (file, of_file) in files.iter().zip(&per_file) {
            info!(
                "  - {}: {} reads, {} of them given to a donor ({:.1} %)",
                file_name(file),
                with_thousands(of_file.reads),
                with_thousands(of_file.assigned),
                percent(of_file.assigned, of_file.reads)
            );
        }
    }
    info!(
        "In all, {} {} given to {} in {}",
        with_thousands(counts.assigned),
        if counts.assigned == 1 {
            "read was"
        } else {
            "reads were"
        },
        counted(per_donor.len(), "donor", "donors"),
        counted(
            of_wells.values().filter(|of| of.reads() > 0).count(),
            "well",
            "wells"
        )
    );
    report_empty_wells(&of_wells);

    // The tables beside the output, for a page or a script to read: the
    // reads of every well, what became of the reads, and what the
    // detection of the array index found.
    write_tsv(&written.wells, &well_statistics(&of_wells)?)?;
    write_tsv(&written.outcomes, &counts.outcomes_table()?)?;
    if let Some(detected) = &detected {
        write_tsv(&written.array_indices, detected)?;
    }

    per_donor.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    reads_per_donor(&per_donor).show();

    info!(
        "The table of the reads is written to {}, the reads of every well to {}",
        written.table.display(),
        written.wells.display()
    );
    Ok(())
}
