//! `preprocess` command group.

use std::path::PathBuf;

use clap::error::ErrorKind;
use clap::{ArgMatches, Args, Command, FromArgMatches, Subcommand};

use super::validators::{count, non_negative, positive_count, quality, share};

use crate::commands::preprocess::array_index::Requested;
use crate::commands::preprocess::demultiplex::{self, DemultiplexParams};
use crate::commands::preprocess::merge_pairs::{self, MergePairsParams};
use crate::commands::preprocess::pattern;
use crate::error::Result;
use crate::pairs::Settings;

const READS: &str = "Reads before merging";
const OVERLAP: &str = "Overlap of the two reads";
const MERGED: &str = "Merged reads";

#[derive(Debug, Subcommand)]
pub enum PreprocessCommand {
    /// Merge the two reads of each pair into one read (paired-end runs)
    ///
    /// A paired-end run reads every fragment from both ends and writes two
    /// files, R1 and R2. Where the two reads of a pair overlap they are
    /// joined into one read that covers the whole fragment; in the overlap
    /// each base is seen twice, which corrects reading errors.
    ///
    /// The two reads are laid on each other without gaps, in every way
    /// there is, and a pair is merged when exactly one way keeps the
    /// limits on the overlap: reads that fit in more than one way do not
    /// say how long their fragment is. Limits that reads without anything
    /// in common keep by chance are not accepted. The qualities of the
    /// merged bases are those of Edgar and Flyvbjerg (2015). Pairs that
    /// cannot be merged are counted by reason and left out.
    ///
    /// The ending of OUTPUT decides what is written: .fastq keeps the
    /// qualities, .fasta holds the sequences alone; with .gz the file is
    /// compressed.
    #[command(
        name = "merge-pairs",
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Examples:
  immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fastq.gz
  immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fasta

Guide: https://mashu.github.io/immunediscover/commands/#preprocess-merge-pairs"
    )]
    MergePairs(MergePairs),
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
            PreprocessCommand::MergePairs(MergePairs { params }) => merge_pairs::run(&params),
            PreprocessCommand::Demultiplex(args) => args.run(),
        }
    }
}

#[derive(Debug, Args)]
pub struct DemultiplexArgs {
    /// Reads of the sequencing run, one read per fragment: FASTQ or
    /// FASTA, may be gzipped. For a paired-end run, the file written by
    /// `preprocess merge-pairs`
    #[arg(verbatim_doc_comment, value_name = "READS")]
    reads: PathBuf,
    /// Index sheet: a table with the columns forward_index, reverse_index
    /// and case; one row per well. An index is written in bases (and the
    /// letters for several bases, like N); every well needs a pair of
    /// indices of its own
    #[arg(verbatim_doc_comment, value_name = "INDICES")]
    indices: PathBuf,
    /// Where to write the table of reads with their well and donor (.gz
    /// is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Further files of reads of the same plate, for example of a library
    /// that was made again because the first gave too few reads. They
    /// are read after READS with the same index sheet, and the reads of
    /// all files go into the one table. Give every file once
    #[arg(verbatim_doc_comment, long = "more-reads", value_name = "READS", num_args = 1..)]
    more_reads: Vec<PathBuf>,
    /// Reads shorter than this are dropped
    #[arg(verbatim_doc_comment, short = 'l', long = "min-length", value_name = "BASES", default_value_t = 200, value_parser = count, allow_negative_numbers = true)]
    min_length: usize,
    /// Also write one file of reads per donor (FASTQ, or FASTA when the
    /// reads have no qualities)
    #[arg(verbatim_doc_comment, short = 's', long = "split")]
    split: bool,
    /// Do not write the reads that carry no pair of indices of the sheet
    /// to a file. Without this option they are written next to OUTPUT, to
    /// a file ending in .unassigned.fastq.gz (or .unassigned.fasta.gz);
    /// their number is reported either way. Such a file of an earlier
    /// run is removed
    #[arg(verbatim_doc_comment, long = "no-unassigned")]
    no_unassigned: bool,
    /// Leave out reads with more expected errors than this. The expected
    /// errors of a read are the sum of the error probabilities of its
    /// bases (column expected_errors of the output); 1 keeps reads that
    /// most likely hold no error. Without this option no read is left
    /// out for its qualities
    #[arg(verbatim_doc_comment, long = "max-expected-errors", value_name = "E", value_parser = non_negative, allow_negative_numbers = true)]
    max_expected_errors: Option<f64>,
    /// For libraries with an array index: a further index that every read
    /// carries before the forward index of its well. Such a read starts
    /// with 2 bases, then the array index, then 24 bases, then the forward
    /// index of the sheet. Without the option no array index is expected.
    /// With `auto` (or the option alone) a sample of the reads is looked
    /// at: whether they have an array index, and which is the most common
    /// one, is found out, shown and used. With a DNA sequence, only reads
    /// with that array index are assigned; it is written in bases like
    /// an index of the sheet, and is not a pattern
    #[arg(
        verbatim_doc_comment,
        long = "forward-array-index",
        value_name = "SEQUENCE",
        num_args = 0..=1,
        default_missing_value = "auto",
        value_parser = Requested::of
    )]
    forward_array_index: Option<Requested>,
    /// Keep only the donors in whose name this pattern (regular
    /// expression) is found. It is looked for anywhere in the name: 'D1'
    /// keeps D1, D10 and AD1. Write ^ for the start and $ for the end of
    /// the name: '^D1$' keeps D1 alone, '^D[0-9]+$' every donor named D
    /// and a number. The reads of the other donors are counted and
    /// written nowhere
    #[arg(verbatim_doc_comment, long = "case-pattern", value_name = "PATTERN", value_parser = case_pattern)]
    case_pattern: Option<fancy_regex::Regex>,
}

/// The pattern of `--case-pattern`: a regular expression.
fn case_pattern(text: &str) -> std::result::Result<fancy_regex::Regex, String> {
    pattern::compile(text).map_err(|fault| {
        let why = match fault {
            crate::error::Error::Regex { message, .. } => message,
            other => other.to_string(),
        };
        format!(
            "this is not a valid pattern (regular expression): {why}. The pattern is looked for anywhere in the name of a donor: 'D1' keeps D1, D10 and AD1; '^D1$' keeps D1 alone"
        )
    })
}

impl DemultiplexArgs {
    fn run(self) -> Result<()> {
        demultiplex::run(&DemultiplexParams {
            reads: self.reads,
            more_reads: self.more_reads,
            indices: self.indices,
            output: self.output,
            min_length: self.min_length,
            split: self.split,
            array_index: self.forward_array_index.unwrap_or(Requested::None),
            case_pattern: self.case_pattern,
            save_unassigned: !self.no_unassigned,
            max_expected_errors: self.max_expected_errors,
        })
    }
}

#[derive(Debug, Args)]
pub struct MergePairsArgs {
    /// First reads of the pairs (FASTQ, usually named ..._R1...; may be
    /// gzipped)
    #[arg(verbatim_doc_comment, value_name = "R1")]
    forward: PathBuf,
    /// Second reads of the pairs (FASTQ, usually named ..._R2...), the
    /// same pairs in the same order
    #[arg(verbatim_doc_comment, value_name = "R2")]
    reverse: PathBuf,
    /// Where to write the merged reads: a name ending in .fastq (with
    /// qualities) or .fasta (sequences alone), optionally followed by .gz
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,

    /// Bases of this quality or lower at the end of a read are its
    /// low-quality tail. Instruments mark bases they could not read with
    /// quality 2
    #[arg(verbatim_doc_comment, long = "tail-quality", value_name = "Q", default_value_t = 2, value_parser = quality, allow_negative_numbers = true, help_heading = READS)]
    tail_quality: u8,
    /// A low-quality tail is cut off when it has at least this many
    /// bases; a shorter one stays
    #[arg(verbatim_doc_comment, long = "min-tail", value_name = "BASES", default_value_t = 5, value_parser = positive_count, allow_negative_numbers = true, help_heading = READS)]
    min_tail: usize,
    /// A pair is left out when one of its reads is shorter than this
    /// after its tail is cut off
    #[arg(verbatim_doc_comment, short = 'l', long = "min-length", value_name = "BASES", default_value_t = 64, value_parser = count, allow_negative_numbers = true, help_heading = READS)]
    min_length: usize,
    /// Use only the first N pairs (0 = all). For quick tests
    #[arg(verbatim_doc_comment, long = "max-reads", value_name = "N", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = READS)]
    max_reads: usize,

    /// Smallest number of bases the two reads must share: bases that
    /// both have read, an N being none. At least 6; with a low
    /// --min-identity more are needed, because few bases agree by chance
    #[arg(verbatim_doc_comment, long = "min-overlap", value_name = "BASES", default_value_t = 16, value_parser = positive_count, allow_negative_numbers = true, help_heading = OVERLAP)]
    min_overlap: usize,
    /// Smallest share of the overlap on which the two reads must agree
    /// (0-1): 0.8 merges pairs that agree on 80 % of it. A share that
    /// reads without anything in common reach by chance on --min-overlap
    /// bases is refused, and the message says which shares are accepted
    #[arg(verbatim_doc_comment, short = 'i', long = "min-identity", value_name = "SHARE", default_value_t = 0.9, value_parser = share, allow_negative_numbers = true, help_heading = OVERLAP)]
    min_identity: f64,
    /// Largest number of bases on which the two reads may differ in the
    /// overlap, whatever its length. No limit unless given; with it a
    /// pair must keep this limit and --min-identity
    #[arg(verbatim_doc_comment, long = "max-differences", value_name = "N", value_parser = count, allow_negative_numbers = true, help_heading = OVERLAP)]
    max_differences: Option<usize>,
    /// Leave out pairs in which a read runs past the start of the other
    /// (fragments shorter than a read). Without this option such pairs
    /// are merged and the ends that stick out are left out
    #[arg(verbatim_doc_comment, long = "discard-staggered", help_heading = OVERLAP)]
    discard_staggered: bool,

    /// Leave out merged reads shorter than this
    #[arg(verbatim_doc_comment, long = "min-merged-length", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = MERGED)]
    min_merged_length: Option<usize>,
    /// Leave out merged reads longer than this
    #[arg(verbatim_doc_comment, long = "max-merged-length", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = MERGED)]
    max_merged_length: Option<usize>,
    /// Leave out merged reads that hold a base below this quality. It
    /// is the quality of the merged read: in the overlap, the one worked
    /// out from both reads. 20 leaves out reads with a base that is
    /// wrong more than 1 time in 100
    #[arg(verbatim_doc_comment, long = "min-quality", value_name = "Q", value_parser = quality, allow_negative_numbers = true, help_heading = MERGED)]
    min_quality: Option<u8>,
    /// Highest quality written for a base of the overlap
    #[arg(verbatim_doc_comment, long = "max-quality", value_name = "Q", default_value_t = 42, value_parser = quality, allow_negative_numbers = true, help_heading = MERGED)]
    max_quality: u8,
    /// Leave the names of the merged reads as they are. Without this
    /// option the name of each merged read ends in what merging found:
    /// read7;ee=0.1234;overlap=145;differences=3; for its expected
    /// number of errors, the bases its two reads share and those on
    /// which they differed. `preprocess demultiplex` reads them from the
    /// name
    #[arg(verbatim_doc_comment, long = "plain-names", help_heading = MERGED)]
    plain_names: bool,
}

impl MergePairsArgs {
    /// What the command is run with. Options that cannot stand together
    /// are a wrong command line.
    fn params(self) -> std::result::Result<MergePairsParams, String> {
        let settings = Settings {
            tail_quality: self.tail_quality,
            min_tail: self.min_tail,
            min_length: self.min_length,
            min_overlap: self.min_overlap,
            max_differences: self.max_differences,
            min_identity: self.min_identity,
            discard_staggered: self.discard_staggered,
            min_merged_length: self.min_merged_length,
            max_merged_length: self.max_merged_length,
            min_quality: self.min_quality,
            max_quality: self.max_quality,
        };
        match settings.refusal() {
            Some(reason) => Err(reason),
            None => Ok(MergePairsParams {
                forward: self.forward,
                reverse: self.reverse,
                output: self.output,
                settings,
                max_reads: self.max_reads,
                annotate_names: !self.plain_names,
            }),
        }
    }
}

/// `merge-pairs` as it is run: its options read ([`MergePairsArgs`])
/// and held against each other while the command line is read, so that
/// limits that cannot be used are refused like any other wrong option,
/// before anything is opened.
#[derive(Debug)]
pub struct MergePairs {
    params: MergePairsParams,
}

impl FromArgMatches for MergePairs {
    fn from_arg_matches(matches: &ArgMatches) -> std::result::Result<Self, clap::Error> {
        let params = MergePairsArgs::from_arg_matches(matches)?
            .params()
            .map_err(|reason| {
                clap::Error::raw(ErrorKind::ValueValidation, format!("{reason}\n"))
            })?;
        Ok(MergePairs { params })
    }

    fn update_from_arg_matches(
        &mut self,
        matches: &ArgMatches,
    ) -> std::result::Result<(), clap::Error> {
        *self = Self::from_arg_matches(matches)?;
        Ok(())
    }
}

impl Args for MergePairs {
    fn augment_args(command: Command) -> Command {
        MergePairsArgs::augment_args(command)
    }

    fn augment_args_for_update(command: Command) -> Command {
        MergePairsArgs::augment_args_for_update(command)
    }
}
