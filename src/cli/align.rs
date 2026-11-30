//! `align` command.

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use super::validators::{non_negative_score, positive_score, share};
use crate::align::gotoh::{Ends, Scoring};
use crate::align::search::Settings;
use crate::commands::align::{self, AlignParams, OutputFormat};
use crate::error::Result;

/// Layout of the output file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Format {
    /// One row per read with named columns: allele, strand, identity,
    /// differences, positions, CIGAR and the matching part of the read
    Table,
    /// The twelve columns of `blastn -outfmt 6`, without a header
    Blast,
}

#[derive(Debug, Args)]
pub struct AlignArgs {
    /// Reads: a FASTA file, or the table written by `preprocess
    /// demultiplex` (columns name and genomic_sequence). May be gzipped
    reads: PathBuf,
    /// Sequences to look for in the reads, for example known alleles
    /// (FASTA)
    database: PathBuf,
    /// Where to write the matches (tab-separated; gzipped if the name ends
    /// in .gz)
    output: PathBuf,
    /// Layout of the output
    #[arg(short = 'f', long = "format", value_enum, default_value_t = Format::Table)]
    format: Format,
    /// How near a read must be to an allele (0-1). 0.9 allows one
    /// difference per ten bases of the allele. Reads further from every
    /// allele are left out; lower values take longer
    #[arg(short = 'i', long = "min-identity", default_value_t = 0.9, value_parser = share, allow_negative_numbers = true)]
    min_identity: f64,
    /// Smallest share of the allele that must lie inside the read (0-1).
    /// 1 keeps only reads that hold the allele from end to end
    #[arg(short = 'c', long = "min-coverage", default_value_t = 0.5, value_parser = share, allow_negative_numbers = true)]
    min_coverage: f64,
    /// Score of two equal bases
    #[arg(long = "match", default_value_t = 2, value_parser = positive_score, allow_negative_numbers = true)]
    matched: i32,
    /// Cost of two different bases
    #[arg(long = "mismatch", default_value_t = 3, value_parser = positive_score, allow_negative_numbers = true)]
    mismatch: i32,
    /// Cost of starting a gap (an inserted or deleted stretch)
    #[arg(long = "gap-open", default_value_t = 5, value_parser = non_negative_score, allow_negative_numbers = true)]
    gap_open: i32,
    /// Cost of every base of a gap
    #[arg(long = "gap-extend", default_value_t = 2, value_parser = positive_score, allow_negative_numbers = true)]
    gap_extend: i32,
}

impl AlignArgs {
    pub fn run(self) -> Result<()> {
        align::run(&AlignParams {
            reads: self.reads,
            database: self.database,
            output: self.output,
            format: match self.format {
                Format::Table => OutputFormat::Table,
                Format::Blast => OutputFormat::Blast,
            },
            settings: Settings {
                scoring: Scoring {
                    matched: self.matched,
                    mismatched: -self.mismatch,
                    gap_open: self.gap_open,
                    gap_extend: self.gap_extend,
                },
                min_identity: self.min_identity,
                min_coverage: self.min_coverage,
                ends: Ends::ReadMayEndInside,
            },
        })
    }
}
