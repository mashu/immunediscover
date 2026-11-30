//! `preprocess` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand};

use super::validators::count;

use crate::commands::preprocess::demultiplex::{self, DemultiplexParams};
use crate::error::Result;

#[derive(Debug, Subcommand)]
pub enum PreprocessCommand {
    /// Split the reads of a plate into donors by their index sequences
    ///
    /// Writes one table with a row per read: well, donor (case), read name
    /// and sequence. The other commands read this table.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover preprocess demultiplex plate.fastq.gz indices.tsv demux.tsv

Guide: https://mashu.github.io/immunediscover/commands/#preprocess-demultiplex"
    )]
    Demultiplex(DemultiplexArgs),
}

impl PreprocessCommand {
    pub fn run(self) -> Result<()> {
        match self {
            PreprocessCommand::Demultiplex(args) => args.run(),
        }
    }
}

#[derive(Debug, Args)]
pub struct DemultiplexArgs {
    /// Reads of the sequencing run (FASTQ, single-end; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "FASTQ")]
    fastq: PathBuf,
    /// Index sheet: a table with the columns forward_index, reverse_index
    /// and case; one row per well
    #[arg(verbatim_doc_comment, value_name = "INDICES")]
    indices: PathBuf,
    /// Where to write the table of reads with their well and donor (.gz
    /// is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Reads shorter than this are dropped
    #[arg(verbatim_doc_comment, short = 'l', long = "min-length", value_name = "BASES", default_value_t = 200, value_parser = count, allow_negative_numbers = true)]
    min_length: usize,
    /// Also write one FASTQ file per donor
    #[arg(verbatim_doc_comment, short = 's', long = "split")]
    split: bool,
    /// An additional index sequence that must come before the forward
    /// index in every read, for libraries with an array index. Reads
    /// without it are not assigned
    #[arg(
        verbatim_doc_comment,
        long = "forward-array-index",
        value_name = "SEQUENCE",
        default_value = "",
        hide_default_value = true
    )]
    forward_array_index: String,
    /// Keep only donors whose name matches this pattern (regular
    /// expression, for example '^D[0-9]+$')
    #[arg(verbatim_doc_comment, long = "case-pattern", value_name = "PATTERN")]
    case_pattern: Option<String>,
}

impl DemultiplexArgs {
    fn run(self) -> Result<()> {
        demultiplex::run(&DemultiplexParams {
            fastq: self.fastq,
            indices: self.indices,
            output: self.output,
            min_length: self.min_length,
            split: self.split,
            forward_array_index: self.forward_array_index,
            case_filter_regex: self.case_pattern,
        })
    }
}
