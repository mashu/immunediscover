//! `table` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand};

use super::validators::{any_number, pattern, positive_count};
use crate::commands::table::collect::CollectParams;
use crate::commands::table::common::split_list;
use crate::commands::table::filter::{Comparison, FilterParams};
use crate::commands::table::join::JoinParams;
use crate::commands::table::simple::{CountParams, SelectParams, SortParams, UniqueParams};
use crate::commands::table::to_fasta::ToFastaParams;
use crate::commands::table::transform::TransformParams;
use crate::commands::table::{collect, exclude, filter, join, simple, to_fasta, transform};
use crate::error::{Error, Result};
use crate::frame::JoinKind;

#[derive(Debug, Subcommand)]
pub enum TableCommand {
    /// Keep some of the columns
    #[command(
        next_line_help = true,
        after_help = "\
Example:
  immunediscover table select novel.tsv.gz short.tsv -c donor,allele_name,count"
    )]
    Select(ColumnsArgs),
    /// Keep the rows in which a column holds a pattern, or a number on
    /// one side of a threshold
    ///
    /// A pattern is looked for in the text of the cell as it stands in
    /// the file. A comparison reads the cell as a number: 7, 07, +7, 7.0
    /// and 7e0 are all seven. A cell that is neither empty nor a number
    /// stops a comparison, with its line.
    #[command(
        verbatim_doc_comment,
        next_line_help = true,
        after_help = "\
Examples:
  Rows of sequences that are not in the database:
    immunediscover table filter novel.tsv.gz new.tsv -c db_distance --operator '>' --threshold 0

  Rows of one gene:
    immunediscover table filter novel.tsv.gz gene.tsv -c allele_name --pattern '^IGHV1-69\\*'

  Rows with at least 20 reads:
    immunediscover table filter novel.tsv.gz strong.tsv -c count --operator '>=' --threshold 20"
    )]
    Filter(FilterArgs),
    /// Sort the rows by one or more columns
    ///
    /// A column in which every filled cell is a number is put in the
    /// order of its numbers (2 before 10), any other column in the order
    /// of its text. Rows that are equal in the columns keep the order
    /// they had. Rows with an empty cell come last (first with -d).
    #[command(
        verbatim_doc_comment,
        next_line_help = true,
        after_help = "\
Example:
  immunediscover table sort novel.tsv.gz sorted.tsv -c allele_name,donor"
    )]
    Sort(SortArgs),
    /// Write every distinct combination of the given columns once
    ///
    /// The result has these columns only, and its rows stand in the
    /// order in which the combinations first stand in the table.
    #[command(
        verbatim_doc_comment,
        next_line_help = true,
        after_help = "\
Example:
  immunediscover table unique novel.tsv.gz alleles.tsv -c allele_name"
    )]
    Unique(ColumnsArgs),
    /// Count the rows of every group
    ///
    /// Writes one row per distinct combination of the given columns, with
    /// the number of rows it had. The groups stand in the order in which
    /// they first stand in the table.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  Number of donors per allele:
    immunediscover table count novel.tsv.gz donors.tsv -g allele_name --count-column donors"
    )]
    Count(CountArgs),
    /// Rewrite the text of a column with a pattern and a replacement
    ///
    /// Every place of a cell where the pattern is found is rewritten, not
    /// the first alone: -p _ -r - turns Donor_1_a into Donor-1-a. Tie
    /// the pattern to the start (^) or the end ($) of the cell to rewrite
    /// one place.
    #[command(
        verbatim_doc_comment,
        next_line_help = true,
        after_help = "\
Example:
  Shorter donor names (Donor_12 becomes D12):
    immunediscover table transform exact.tsv.gz renamed.tsv -c donor -p '^Donor_' -r D"
    )]
    Transform(TransformArgs),
    /// Join two tables on key columns, keeping the rows of the left one
    #[command(
        next_line_help = true,
        after_help = "\
Example:
  immunediscover table left-join novel.tsv.gz donors.tsv joined.tsv -k donor"
    )]
    LeftJoin(JoinArgs),
    /// Join two tables on key columns, keeping the rows of both
    #[command(
        next_line_help = true,
        after_help = "\
Example:
  immunediscover table outer-join plate1.tsv.gz plate2.tsv.gz both.tsv -k donor,allele_name"
    )]
    OuterJoin(JoinArgs),
    /// Put many tables with the same columns one under the other
    ///
    /// For example one table per plate. The column `file` is added and
    /// says where each row came from. The result is never read as one of
    /// the tables: when the pattern also names the result of an earlier
    /// run, that file is left out and written anew.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover table collect 'plates/*_novel.tsv.gz' all_novel.tsv"
    )]
    Collect(CollectArgs),
    /// Write the sequences of a table as a FASTA file
    ///
    /// Every sequence is written once and every name stands for one
    /// sequence, so the file can be used as a database. A sequence with
    /// several names in the table is written under the name most of its
    /// rows have; a name that stands for several sequences is replaced
    /// by names made of it, _S and digits that stand for each sequence.
    /// Rows without a sequence, or with letters other than A, C, G and
    /// T in it, are not written. What was left out or renamed is said.
    /// When no sequence is left, the file is written without sequences:
    /// `fasta merge` takes such a file and adds nothing from it.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  The sequences that are not in the database, found in at least two donors:
    immunediscover table to-fasta novel.tsv.gz novel.fasta \\
        --not-in IGHV.fasta --min-donors 2"
    )]
    ToFasta(Box<ToFastaArgs>),
    /// Take the rows of some donors, alleles or sequences out of a table
    ///
    /// The rows that stay are written to OUTPUT, and the rows that were
    /// taken out to the table named with --excluded. Nothing is changed
    /// in the table that is read, so a donor or an allele comes back by
    /// running the command again without its name.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Examples:
  Leave two donors and one allele out of the next step, and keep their
  rows in a table of their own:
    immunediscover table exclude alleles.tsv.gz kept.tsv \\
        --excluded excluded.tsv --donors D12 D40 --alleles 'IGHV1-69*01_S1234'
  The new sequences that are not in a FASTA file of known ones:
    immunediscover table exclude novel.tsv.gz remaining.tsv --fasta known.fasta"
    )]
    Exclude(ExcludeArgs),
}

impl TableCommand {
    pub fn run(self) -> Result<()> {
        match self {
            TableCommand::OuterJoin(args) => args.run(JoinKind::Outer),
            TableCommand::LeftJoin(args) => args.run(JoinKind::Left),
            TableCommand::Transform(args) => args.run(),
            TableCommand::Count(args) => args.run(),
            TableCommand::Unique(args) => simple::unique(&UniqueParams {
                input: args.input,
                output: args.output,
                columns: split_list(&args.columns),
            })
            .map(|_| ()),
            TableCommand::Sort(args) => simple::sort(&SortParams {
                input: args.input,
                output: args.output,
                columns: split_list(&args.columns),
                descending: args.descending,
            })
            .map(|_| ()),
            TableCommand::Filter(args) => filter::run(&FilterParams {
                input: args.input,
                output: args.output,
                column: args.column,
                pattern: args.pattern,
                operator: args.operator,
                threshold: args.threshold,
            })
            .map(|_| ()),
            TableCommand::Select(args) => simple::select(&SelectParams {
                input: args.input,
                output: args.output,
                columns: split_list(&args.columns),
            })
            .map(|_| ()),
            TableCommand::ToFasta(args) => args.run(),
            TableCommand::Collect(args) => collect::run(&CollectParams {
                pattern: args.pattern,
                output: args.output,
            }),
            TableCommand::Exclude(args) => exclude::run(&exclude::ExcludeParams {
                input: args.input,
                output: args.output,
                excluded: args.excluded,
                donors: args.donors,
                alleles: args.alleles,
                fasta: args.fasta,
                name_column: args.name_column,
                sequence_column: args.sequence_column,
            }),
        }
    }
}

#[derive(Debug, Args)]
pub struct JoinArgs {
    /// The left table
    #[arg(verbatim_doc_comment, value_name = "LEFT")]
    left: PathBuf,
    /// The right table
    #[arg(verbatim_doc_comment, value_name = "RIGHT")]
    right: PathBuf,
    /// Where to write the joined table (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Columns that must be equal for two rows to be joined,
    /// comma-separated
    #[arg(
        verbatim_doc_comment,
        short = 'k',
        long = "keys",
        value_name = "COLUMNS",
        required_unless_present = "left_keys"
    )]
    keys: Option<String>,
    /// Key columns of the left table, when they are named differently
    /// (default: --keys)
    #[arg(verbatim_doc_comment, long = "left-keys", value_name = "COLUMNS")]
    left_keys: Option<String>,
    /// Key columns of the right table, when they are named differently
    /// (default: --keys)
    #[arg(verbatim_doc_comment, long = "right-keys", value_name = "COLUMNS")]
    right_keys: Option<String>,
    /// Text put in front of the names of the other columns of the left
    /// table, with an underscore between: `l` turns `count` into
    /// `l_count`
    #[arg(verbatim_doc_comment, long = "left-prefix", value_name = "TEXT")]
    left_prefix: Option<String>,
    /// Text put in front of the names of the other columns of the right
    /// table, with an underscore between: `r` turns `count` into
    /// `r_count`
    #[arg(verbatim_doc_comment, long = "right-prefix", value_name = "TEXT")]
    right_prefix: Option<String>,
    /// Columns to take from the left table, comma-separated (default: all);
    /// the key columns are always taken
    #[arg(verbatim_doc_comment, long = "left-select", value_name = "COLUMNS")]
    left_select: Option<String>,
    /// Columns to take from the right table, comma-separated (default: all);
    /// the key columns are always taken
    #[arg(verbatim_doc_comment, long = "right-select", value_name = "COLUMNS")]
    right_select: Option<String>,
}

impl JoinArgs {
    fn run(self, kind: JoinKind) -> Result<()> {
        // Left keys: `--left-keys`, else `--keys`. Right keys: `--right-keys`,
        // else `--keys`, else the left keys.
        let Some(left_keys) = self.left_keys.or_else(|| self.keys.clone()) else {
            return Err(Error::invalid(
                "the key columns are not named: give them with --keys, or with --left-keys and --right-keys when the two tables name them differently",
            ));
        };
        join::run(&JoinParams {
            left: self.left,
            right: self.right,
            output: self.output,
            kind,
            left_keys: split_list(&left_keys),
            right_keys: self.right_keys.or(self.keys).as_deref().map(split_list),
            left_prefix: self.left_prefix,
            right_prefix: self.right_prefix,
            left_select: self.left_select.as_deref().map(split_list),
            right_select: self.right_select.as_deref().map(split_list),
        })
        .map(|_| ())
    }
}

#[derive(Debug, Args)]
pub struct TransformArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the result (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// The column to rewrite
    #[arg(
        verbatim_doc_comment,
        short = 'c',
        long = "column",
        value_name = "COLUMN"
    )]
    column: String,
    /// What to look for: a regular expression. Every place of a cell
    /// where it is found is rewritten; parts in brackets can be used in
    /// the replacement, for example 'ID_(\d+)_(\w+)'
    #[arg(
        verbatim_doc_comment,
        short = 'p',
        long = "pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true
    )]
    pattern: String,
    /// What to put in the place of every match; \1, \2 stand for the
    /// bracketed parts of that match, for example '\1-\2'
    #[arg(
        verbatim_doc_comment,
        short = 'r',
        long = "replacement",
        value_name = "TEXT",
        allow_hyphen_values = true
    )]
    replacement: String,
    /// Also put the bracketed parts of every match, one after the other,
    /// into a new column of this name; the table must not have a column
    /// of this name yet
    #[arg(verbatim_doc_comment, long = "new-column", value_name = "COLUMN")]
    new_column: Option<String>,
}

impl TransformArgs {
    fn run(self) -> Result<()> {
        transform::run(&TransformParams {
            input: self.input,
            output: self.output,
            column: self.column,
            pattern: self.pattern,
            replacement: self.replacement,
            new_column: self.new_column,
        })
        .map(|_| ())
    }
}

#[derive(Debug, Args)]
pub struct CountArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the result (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Columns that define a group, comma-separated
    #[arg(
        verbatim_doc_comment,
        short = 'g',
        long = "group-by",
        value_name = "COLUMNS"
    )]
    group_by: String,
    /// Other columns to keep, comma-separated; the value of the first row
    /// of the group is taken (default: all other columns)
    #[arg(verbatim_doc_comment, long = "keep-columns", value_name = "COLUMNS")]
    keep_columns: Option<String>,
    /// Name of the column with the number of rows. It must not be the
    /// name of a column that is kept: for a table that has a column
    /// `count` already, give another name
    #[arg(
        verbatim_doc_comment,
        long = "count-column",
        value_name = "COLUMN",
        default_value = "count"
    )]
    count_column: String,
}

impl CountArgs {
    fn run(self) -> Result<()> {
        simple::count(&CountParams {
            input: self.input,
            output: self.output,
            group_by: split_list(&self.group_by),
            keep_columns: self.keep_columns.as_deref().map(split_list),
            count_column: self.count_column,
        })
        .map(|_| ())
    }
}

#[derive(Debug, Args)]
pub struct ColumnsArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the result (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// The columns, comma-separated
    #[arg(
        verbatim_doc_comment,
        short = 'c',
        long = "columns",
        value_name = "COLUMNS"
    )]
    columns: String,
}

#[derive(Debug, Args)]
pub struct SortArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the result (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Columns to sort by, comma-separated; the first counts most
    #[arg(
        verbatim_doc_comment,
        short = 'c',
        long = "columns",
        value_name = "COLUMNS"
    )]
    columns: String,
    /// Largest first (default: smallest first)
    #[arg(verbatim_doc_comment, short = 'd', long = "descending")]
    descending: bool,
}

#[derive(Debug, Args)]
pub struct FilterArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the result (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// The column to look at
    #[arg(
        verbatim_doc_comment,
        short = 'c',
        long = "column",
        value_name = "COLUMN"
    )]
    column: String,
    /// For text: keep the rows in which the column holds this pattern
    /// (regular expression). An empty cell is the empty text: '^$' keeps
    /// the rows without a value, '.' those with one
    #[arg(
        verbatim_doc_comment,
        short = 'p',
        long = "pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true,
        conflicts_with_all = ["operator", "threshold"],
        required_unless_present = "operator"
    )]
    pattern: Option<String>,
    /// For numbers: the comparison with --threshold: <, <=, >= or >.
    /// Put it in quotes
    #[arg(
        verbatim_doc_comment,
        long = "operator",
        value_name = "COMPARISON",
        requires = "threshold"
    )]
    operator: Option<Comparison>,
    /// For numbers: the value the column is compared with
    #[arg(
        verbatim_doc_comment,
        long = "threshold",
        value_name = "NUMBER",
        value_parser = any_number,
        allow_negative_numbers = true,
        requires = "operator"
    )]
    threshold: Option<f64>,
}

#[derive(Debug, Args)]
pub struct ToFastaArgs {
    /// The table with the sequences (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the FASTA file
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Column with the names
    #[arg(
        verbatim_doc_comment,
        short = 'n',
        long = "name-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    name_column: String,
    /// Column with the sequences; several, comma-separated, are joined in
    /// the order given
    #[arg(
        verbatim_doc_comment,
        short = 's',
        long = "sequence-column",
        value_name = "COLUMNS",
        default_value = "sequence"
    )]
    sequence_column: String,
    /// Column whose text is written after the name in the FASTA file
    #[arg(
        verbatim_doc_comment,
        long = "description-column",
        value_name = "COLUMN"
    )]
    description_column: Option<String>,
    /// Write only the sequences that are not in this FASTA file. Give
    /// the database to get the sequences that are new to it: sequences
    /// are compared, not names, and no sequence is written under a name
    /// that the file has for another sequence
    #[arg(verbatim_doc_comment, long = "not-in", value_name = "FASTA")]
    not_in: Option<PathBuf>,
    /// Use only the rows whose name matches this pattern (regular
    /// expression), for example '^IGHV1-69\*' for the alleles of one
    /// gene. A name says nothing about a sequence being new: databases
    /// hold names with _S as well; use --not-in for that
    #[arg(
        verbatim_doc_comment,
        long = "name-pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true
    )]
    name_pattern: Option<String>,
    /// Remove what matches this pattern from the names, for example
    /// ' Novel'
    #[arg(
        verbatim_doc_comment,
        long = "strip-pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true
    )]
    strip_pattern: Option<String>,
    /// Use only the rows whose description holds this pattern. With
    /// brackets in the pattern, the part of the description that the
    /// first pair encloses is written after the name; without brackets,
    /// the whole description. Needs --description-column
    #[arg(
        verbatim_doc_comment,
        long = "description-pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true,
        requires = "description_column"
    )]
    description_pattern: Option<String>,
    /// Keep the order in which the sequences first stand in the table,
    /// instead of sorting by name
    #[arg(verbatim_doc_comment, long = "no-sort")]
    no_sort: bool,
    /// Write only sequences found in at least this many donors. The
    /// donors of a sequence are counted over all its rows, whatever the
    /// well and whatever the name in the row
    #[arg(verbatim_doc_comment, long = "min-donors", value_name = "DONORS", default_value_t = 1, value_parser = positive_count, allow_negative_numbers = true)]
    min_donors: usize,
    /// Column with the donor, for --min-donors. It is read as text: the
    /// donors 7 and 07 are two donors
    #[arg(
        verbatim_doc_comment,
        long = "donor-column",
        value_name = "COLUMN",
        default_value = "donor"
    )]
    donor_column: String,
}

impl ToFastaArgs {
    fn run(self) -> Result<()> {
        to_fasta::run(&ToFastaParams {
            input: self.input,
            output: self.output,
            name_column: self.name_column,
            sequence_column: self.sequence_column,
            description_column: self.description_column,
            name_pattern: self.name_pattern,
            strip_pattern: self.strip_pattern,
            description_pattern: self.description_pattern,
            no_sort: self.no_sort,
            min_donors: self.min_donors,
            donor_column: self.donor_column,
            not_in: self.not_in,
        })
    }
}

#[derive(Debug, Args)]
pub struct CollectArgs {
    /// Which files to take, with * for any text, in quotes: for example
    /// 'plates/*.tsv.gz'. All must have the same columns, and none may
    /// have a column `file` already
    #[arg(verbatim_doc_comment, value_name = "TABLES")]
    pattern: String,
    /// Where to write the joined table (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
}

#[derive(Debug, Args)]
pub struct ExcludeArgs {
    /// The table to read (tab-separated; may be gzipped)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the rows that stay (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Donors to exclude, one after the other: every row with one of
    /// them in the column `donor`
    #[arg(
        verbatim_doc_comment,
        long = "donors",
        value_name = "DONOR",
        num_args = 1..
    )]
    donors: Vec<String>,
    /// Alleles to exclude, one after the other: every row with one of
    /// them in the column of the names, in whatever donor
    #[arg(
        verbatim_doc_comment,
        long = "alleles",
        value_name = "ALLELE",
        num_args = 1..
    )]
    alleles: Vec<String>,
    /// Sequences to exclude (FASTA): a row is taken out when its sequence
    /// is one of them, is part of one, or holds one. Capital and small
    /// letters are the same base, and a row without a sequence stays. The
    /// names decide nothing; the messages say for every sequence that was
    /// removed whether its name agrees with the name in this file
    #[arg(verbatim_doc_comment, long = "fasta", value_name = "FASTA")]
    fasta: Option<PathBuf>,
    /// Where to write the rows that were taken out (.gz is added)
    #[arg(verbatim_doc_comment, long = "excluded", value_name = "FILE")]
    excluded: Option<PathBuf>,
    /// Column with the names
    #[arg(
        verbatim_doc_comment,
        short = 'n',
        long = "name-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    name_column: String,
    /// Column with the sequences; several, comma-separated, are joined in
    /// the order given
    #[arg(
        verbatim_doc_comment,
        short = 's',
        long = "sequence-column",
        value_name = "COLUMNS",
        default_value = "sequence"
    )]
    sequence_column: String,
}
