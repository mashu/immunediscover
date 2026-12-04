//! `fasta` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand};

use crate::commands::fasta::merge::{self, MergeParams};
use crate::commands::fasta::{diff, regions};
use crate::error::Result;

#[derive(Debug, Subcommand)]
pub enum FastaCommand {
    /// Join FASTA files into one, keeping every distinct sequence once
    #[command(
        next_line_help = true,
        after_help = "\
Example:
  immunediscover fasta merge IGHV_plus.fasta IGHV.fasta novel.fasta

Guide: https://mashu.github.io/immunediscover/commands/#fasta"
    )]
    Merge(MergeArgs),
    /// Compare FASTA files by sequence
    ///
    /// Prints which sequences the files share and which are in one only,
    /// with the names each file gives them.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover fasta diff IGHV_old.fasta IGHV_new.fasta

Guide: https://mashu.github.io/immunediscover/commands/#fasta"
    )]
    Diff(DiffArgs),
    /// Add the suffix _S and four digits to every name of a FASTA file
    ///
    /// The digits are computed from the sequence, as for newly found
    /// alleles. The result is printed.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover fasta add-hash alleles.fasta > named.fasta

Guide: https://mashu.github.io/immunediscover/commands/#fasta"
    )]
    AddHash(HashArgs),
    /// Write where the framework and CDR regions of V alleles lie
    ///
    /// One row per allele of the FASTA file, with the first and the last
    /// base of FR1, CDR1, FR2, CDR2, FR3 and CDR3. The regions are found
    /// in the allele itself, from its two conserved cysteines and the
    /// tryptophan, and are those of North and colleagues (2011). They are
    /// known for V alleles of the heavy chain (IGHV).
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover fasta regions IGHV.fasta regions.tsv

Guide: https://mashu.github.io/immunediscover/commands/#fasta"
    )]
    Regions(RegionsArgs),
}

impl FastaCommand {
    pub fn run(self) -> Result<()> {
        match self {
            FastaCommand::Merge(args) => merge::run(&MergeParams {
                output: args.output,
                inputs: args.inputs,
                sort_by_name: !args.no_sort,
                cleanup: args.strip_pattern,
                prefer_first: !args.prefer_last,
                add_source_prefix: args.add_source_prefix,
            })
            .map(|_| ()),
            FastaCommand::Diff(args) => diff::diff(&args.fasta),
            FastaCommand::AddHash(args) => diff::hash(&args.fasta),
            FastaCommand::Regions(args) => regions::run(&args.fasta, &args.output),
        }
    }
}

#[derive(Debug, Args)]
pub struct MergeArgs {
    /// Where to write the merged FASTA file
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// FASTA files to merge
    #[arg(verbatim_doc_comment, value_name = "INPUTS", required = true, num_args = 1..)]
    inputs: Vec<PathBuf>,
    /// Remove what matches this pattern (regular expression) from the
    /// names, for example ' Novel'
    #[arg(
        verbatim_doc_comment,
        long = "strip-pattern",
        value_name = "PATTERN",
        allow_hyphen_values = true
    )]
    strip_pattern: Option<String>,
    /// Keep the order of the files instead of sorting by name
    #[arg(verbatim_doc_comment, long = "no-sort")]
    no_sort: bool,
    /// When files name the same sequence differently, take the name of
    /// the last file; without this flag the first name is kept
    #[arg(verbatim_doc_comment, long = "prefer-last")]
    prefer_last: bool,
    /// Put the name of the file in front of each sequence name
    #[arg(verbatim_doc_comment, long = "add-source-prefix")]
    add_source_prefix: bool,
}

#[derive(Debug, Args)]
pub struct DiffArgs {
    /// FASTA files to compare (2 or more)
    #[arg(verbatim_doc_comment, value_name = "FASTA", required = true, num_args = 2..)]
    fasta: Vec<PathBuf>,
}

#[derive(Debug, Args)]
pub struct RegionsArgs {
    /// The FASTA file with the alleles
    #[arg(verbatim_doc_comment, value_name = "FASTA")]
    fasta: PathBuf,
    /// Where to write the table of regions (tab-separated)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
}

#[derive(Debug, Args)]
pub struct HashArgs {
    /// The FASTA file; the result is printed, not written to a file
    #[arg(verbatim_doc_comment, value_name = "FASTA")]
    fasta: PathBuf,
}
