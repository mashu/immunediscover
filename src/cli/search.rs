//! `search` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand, ValueEnum};

use super::validators::{
    count, gene_type, non_negative, non_negative_score, pattern, positive_count, positive_integer,
    positive_score, positive_share, region, share,
};
use crate::align::gotoh::{Ends, Scoring};
use crate::align::search::Settings;
use crate::columns::counts::CountThresholds;
use crate::commands::discover::alleles::flank_split::unfiltered_sidecar;
use crate::commands::search::exact::signal::GivenSpacers;
use crate::commands::search::exact::{
    self, ExactParams, ExactSearchSettings, FlankMode, RssElement, SpacerRule, ThresholdOptions,
    Thresholds,
};
use crate::commands::search::genome::{self, GenomeParams};
use crate::commands::search::heptamer::{self, HeptamerParams, DEFAULT_HEPTAMER_FILE};
use crate::commands::search::nearest::{self, NearestParams, OutputFormat};
use crate::commands::table::common::split_list;
use crate::error::{Error, Result};
use crate::seq::GeneType;

#[derive(Debug, Subcommand)]
pub enum SearchCommand {
    /// Count the known alleles in every donor
    ///
    /// Finds the database alleles that occur unchanged in the reads and
    /// reports, per donor, how many reads support each, with the bases
    /// next to the allele (the recombination signal). Thresholds remove
    /// sequencing errors and reads carried over from other wells.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = EXACT_EXAMPLES)]
    Exact(Box<ExactArgs>),
    /// Find the nearest known allele of every read (built-in aligner)
    ///
    /// Aligns every read to the alleles in both orientations and reports
    /// the allele with the fewest differences. Needs no BLAST.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = NEAREST_EXAMPLES)]
    Nearest(NearestArgs),
    /// Find where V alleles end, from the heptamer that follows them
    ///
    /// For V genes: finds the heptamer of the recombination signal after
    /// each allele and reports alleles whose end differs from the
    /// database.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = HEPTAMER_EXAMPLES)]
    Heptamer(HeptamerArgs),
    /// Find where candidate alleles lie in a genome
    ///
    /// Looks for every candidate in a genome and writes its nearest place
    /// beside it: chromosome, position and differences. Of the human
    /// genomes that can be named, only the regions with immunoglobulin
    /// genes are fetched, not the genome. Needs no other program.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = GENOME_EXAMPLES)]
    Genome(GenomeArgs),
}

const EXACT_EXAMPLES: &str = "\
Examples:
  Known V alleles per donor:
    immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V

  J alleles, with counts relative to two reference genes:
    immunediscover search exact demux.tsv.gz IGHJ.fasta exact_j.tsv -g J \\
        --reference-genes IGHJ4 IGHJ6

Guide: https://mashu.github.io/immunediscover/commands/#search-exact";

const NEAREST_EXAMPLES: &str = "\
Examples:
  The nearest allele of every read of a plate:
    immunediscover search nearest demux.tsv.gz IGHV.fasta nearest.tsv.gz

  The same in the layout of `blastn -outfmt 6`:
    immunediscover search nearest reads.fasta IGHV.fasta hits.tsv --format blast

Guide: https://mashu.github.io/immunediscover/nearest/";

const HEPTAMER_EXAMPLES: &str = "\
Example:
  immunediscover search heptamer demux.tsv.gz IGHV.fasta heptamers.tsv summary.tsv

Guide: https://mashu.github.io/immunediscover/commands/#search-heptamer";

const GENOME_EXAMPLES: &str = "\
Examples:
  Where heavy-chain candidates lie in GRCh38 (a few megabases are fetched
  from the UCSC server, not the genome):
    immunediscover search genome novel.tsv.gz located.tsv grch38

  The same, keeping only those whose nearest place is on chromosome 14:
    immunediscover search genome novel.tsv.gz on_chr14.tsv grch38 --chromosome 14

  Kappa candidates: name the stretch of the genome to look in:
    immunediscover search genome novel.tsv.gz located.tsv grch38 \\
        --region chr2:88500000-90500000

  A genome on disk, read from start to end:
    immunediscover search genome novel.tsv.gz located.tsv genome.fa.gz

  Short genes (D): look for the gene with its flanks:
    immunediscover search genome novel_d.tsv.gz located.tsv grch38 -s sequence_with_flanks

Guide: https://mashu.github.io/immunediscover/commands/#search-genome";

impl SearchCommand {
    pub fn run(self) -> Result<()> {
        match self {
            SearchCommand::Exact(args) => args.run(),
            SearchCommand::Nearest(args) => args.run(),
            SearchCommand::Heptamer(args) => args.run(),
            SearchCommand::Genome(args) => args.run(),
        }
    }
}

const THRESHOLDS: &str = "Thresholds";
const FLANKS: &str = "Bases reported next to the allele";
const SCOPE: &str = "Which genes and reads";
const OUTPUT: &str = "Output";

#[derive(Debug, Args)]
pub struct ExactArgs {
    /// Reads of the plate: the table written by `preprocess demultiplex`
    #[arg(verbatim_doc_comment, value_name = "READS")]
    tsv: PathBuf,
    /// Known alleles (FASTA, names like IGHV1-69*01)
    #[arg(verbatim_doc_comment, value_name = "ALLELES")]
    fasta: PathBuf,
    /// Where to write the result table (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,

    /// Minimum reads of an allele in a donor (`count`: all reads that
    /// contain the allele, whatever is next to it)
    #[arg(verbatim_doc_comment, short = 'c', long = "min-count", value_name = "N", default_value_t = 5, value_parser = positive_integer, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_count: i64,
    /// Minimum reads of an allele relative to the best allele of the same
    /// gene in the donor (`ratio`, 0-1)
    #[arg(verbatim_doc_comment, short = 'r', long = "min-ratio", value_name = "SHARE", default_value_t = 0.1, value_parser = share, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_ratio: f64,
    /// Minimum reads that show the allele with the same bases next to it
    /// (`full_count`; a read with one of these bases read differently
    /// counts with the others). These reads are a part of all reads of
    /// the allele, so the value cannot be larger than --min-count
    /// [default: the value of --min-count]
    #[arg(verbatim_doc_comment, long = "min-full-count", value_name = "N", value_parser = positive_integer, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_full_count: Option<i64>,
    /// Minimum of those reads relative to the best of the same gene in
    /// the donor (`full_ratio`, 0-1) [default: the value of --min-ratio]
    #[arg(verbatim_doc_comment, long = "min-full-ratio", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_full_ratio: Option<f64>,
    /// Minimum reads of a donor relative to what a donor of the plate
    /// usually has (the median). A well below it is not reported at all, and
    /// a warning names it: what it holds may have come from other wells
    #[arg(verbatim_doc_comment, long = "min-donor-median-ratio", value_name = "RATIO", default_value_t = 0.05, value_parser = non_negative, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_donor_median_ratio: f64,
    /// Minimum share of an allele in the reads of a donor relative to what
    /// that allele usually has across donors (its median). Removes traces
    /// carried over from other wells
    #[arg(verbatim_doc_comment, long = "min-allele-median-ratio", value_name = "RATIO", default_value_t = 0.05, value_parser = non_negative, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_allele_median_ratio: f64,
    /// Minimum share of a gene in the reads of a donor relative to what that
    /// gene usually has across donors (its median)
    #[arg(verbatim_doc_comment, long = "min-gene-median-ratio", value_name = "RATIO", default_value_t = 0.05, value_parser = non_negative, allow_negative_numbers = true, help_heading = THRESHOLDS)]
    min_gene_median_ratio: f64,
    /// Table with the columns name and ratio: a minimum allele_share_of_gene
    /// for each allele listed (or for every allele of a gene listed). These
    /// alleles are held to it instead of --min-ratio and --min-full-ratio,
    /// so an allele that is expected at a low share can be given a lower
    /// limit than the others
    #[arg(
        verbatim_doc_comment,
        long = "allele-thresholds",
        value_name = "TABLE",
        help_heading = THRESHOLDS
    )]
    allele_thresholds: Option<PathBuf>,
    /// Table with the columns name and ratio: a minimum gene_share_of_donor
    /// for each gene listed (a name of an allele stands for that allele
    /// alone)
    #[arg(
        verbatim_doc_comment,
        long = "gene-thresholds",
        value_name = "TABLE",
        help_heading = THRESHOLDS
    )]
    gene_thresholds: Option<PathBuf>,

    /// Gene type: V, D or J. Decides on which side of the allele the
    /// recombination signal is expected
    #[arg(verbatim_doc_comment, short = 'g', long = "gene", value_name = "V|D|J", default_value = "V", value_parser = gene_type, help_heading = FLANKS)]
    gene: GeneType,
    /// Parts of the recombination signal to report next to the allele,
    /// comma-separated: heptamer, spacer, nonamer
    #[arg(verbatim_doc_comment, long = "rss", value_name = "PARTS", default_value = "heptamer", value_delimiter = ',', help_heading = FLANKS)]
    rss: Vec<RssElement>,
    /// Length of the spacer of the recombination signal, by which the
    /// parts spacer and nonamer are cut: 12 or 23; for D genes also two
    /// lengths, before and after the gene, as in 12,23 [default: what
    /// the reads show, gene by gene]
    #[arg(verbatim_doc_comment, long = "spacer-bases", value_name = "BASES", help_heading = FLANKS)]
    spacer_bases: Option<GivenSpacers>,
    /// Report this many bases on the side of the recombination signal
    /// instead of the signal parts
    #[arg(verbatim_doc_comment, long = "rss-side-bases", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = FLANKS)]
    rss_side_bases: Option<usize>,
    /// Number of bases to report on the other side of the allele, away
    /// from the recombination signal
    #[arg(verbatim_doc_comment, long = "far-side-bases", value_name = "BASES", default_value_t = 13, value_parser = positive_count, allow_negative_numbers = true, help_heading = FLANKS)]
    far_side_bases: usize,
    /// Number of bases at each end of a read that the bases reported on
    /// the side of the recombination signal (the parts of --rss, or the
    /// bases of --rss-side-bases) must stay clear of. A read in which they
    /// reach into them, or which ends before them, is not counted for
    /// the allele
    #[arg(verbatim_doc_comment, long = "read-border", value_name = "BASES", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = FLANKS)]
    read_border: usize,
    /// Shorten --rss-side-bases per gene automatically so that the bases
    /// stay clear of --read-border. Needs both of these options
    #[arg(verbatim_doc_comment, long = "adjust-rss-side", help_heading = FLANKS)]
    adjust_rss_side: bool,
    /// With --adjust-rss-side: share (0-1] of a gene's reads that must be
    /// clear of the border
    #[arg(verbatim_doc_comment, long = "adjust-share", value_name = "SHARE", default_value_t = 1.0, value_parser = positive_share, allow_negative_numbers = true, help_heading = FLANKS)]
    adjust_share: f64,
    /// How many versions of the bases next to an allele to report per allele
    /// and donor
    #[arg(verbatim_doc_comment, long = "flank-variants", value_name = "N", default_value_t = 1, value_parser = positive_count, allow_negative_numbers = true, help_heading = FLANKS)]
    flank_variants: usize,

    /// The genes whose reads are a donor's reads: those whose name starts
    /// with this text (for example IG). The others are control genes:
    /// reported, but not counted in the reads of a donor, and not judged
    /// by the three median ratios [default: every gene of the database]
    #[arg(verbatim_doc_comment, long = "gene-prefix", value_name = "TEXT", help_heading = SCOPE)]
    gene_prefix: Option<String>,
    /// Reference gene(s), space-separated; adds columns with counts relative
    /// to them
    #[arg(verbatim_doc_comment, long = "reference-genes", value_name = "GENE", num_args = 1.., help_heading = SCOPE)]
    reference_genes: Vec<String>,
    /// Use only the first N reads (0 = all). For quick tests
    #[arg(verbatim_doc_comment, long = "max-reads", value_name = "N", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = SCOPE)]
    max_reads: usize,

    /// Also write every match before the thresholds, to
    /// OUTPUT.unfiltered.tsv.gz, for troubleshooting (as in `discover
    /// alleles`)
    #[arg(verbatim_doc_comment, long = "write-unfiltered", help_heading = OUTPUT)]
    write_unfiltered: bool,
    /// A second FASTA; adds the column in_compared_fasta, saying whether
    /// each sequence is in it (true or false)
    #[arg(verbatim_doc_comment, long = "compare-fasta", value_name = "FASTA", help_heading = OUTPUT)]
    compare_fasta: Option<PathBuf>,
    /// Also write what the marks of possible spill-over rest on, to this
    /// file: every allele with few reads of every donor, with the donors
    /// that carry it as a main allele, its share of the reads here and
    /// there, and how likely the reads came from each of them
    #[arg(verbatim_doc_comment, long = "spill-output", value_name = "FILE", help_heading = OUTPUT)]
    spill_output: Option<PathBuf>,
}

impl ExactArgs {
    fn run(self) -> Result<()> {
        let search = self.search_settings()?;
        exact::run(&ExactParams {
            reads: self.tsv,
            alleles: self.fasta,
            output: self.output,
            search,
            min_donor_median_ratio: self.min_donor_median_ratio,
            min_allele_median_ratio: self.min_allele_median_ratio,
            min_gene_median_ratio: self.min_gene_median_ratio,
            reference_genes: self.reference_genes,
            max_reads: self.max_reads,
            allele_thresholds: self.allele_thresholds,
            gene_thresholds: self.gene_thresholds,
            // The tables of the two options above give shares: they are
            // held to the rule for a share that is typed as an option.
            share_rule: share,
            gene_prefix: self.gene_prefix,
            compare_fasta: self.compare_fasta,
            spill_output: self.spill_output,
        })
    }

    /// Every setting of the search, stated here: the search has no
    /// defaults of its own.
    fn search_settings(&self) -> Result<ExactSearchSettings> {
        let rss_side = self.rss_side()?;
        let spacer_bases = self.spacer_bases(&rss_side)?;
        Ok(ExactSearchSettings {
            gene: self.gene,
            thresholds: CountThresholds::new(
                self.min_count,
                self.min_ratio,
                self.min_full_count,
                self.min_full_ratio,
            )?,
            options: ThresholdOptions {
                min_count: "--min-count",
                min_ratio: Some("--min-ratio"),
                min_full_count: Some("--min-full-count"),
                min_full_ratio: Some("--min-full-ratio"),
                own_thresholds: Some("--allele-thresholds"),
            },
            far_side_bases: self.far_side_bases,
            rss_side,
            spacer_bases,
            flank_variants: self.flank_variants,
            // Read from the table of --allele-thresholds, once the
            // database is known.
            allele_thresholds: Thresholds::new(),
            // Read from the file of --compare-fasta.
            compared_fasta: None,
            read_border: self.read_border,
            adjust_rss_side: self.adjust_rss_side.then_some(self.adjust_share),
            write_unfiltered: self
                .write_unfiltered
                .then(|| unfiltered_sidecar(&self.output)),
        })
    }

    /// What is reported on the side of the signal: parts of it (`--rss`)
    /// or a number of bases (`--rss-side-bases`). `--adjust-rss-side`
    /// without a number of bases and a border to keep clear of is
    /// refused.
    fn rss_side(&self) -> Result<FlankMode> {
        if self.adjust_rss_side && (self.rss_side_bases.is_none() || self.read_border == 0) {
            let missing = match (self.rss_side_bases.is_none(), self.read_border == 0) {
                (true, true) => "--rss-side-bases and --read-border are",
                (true, false) => "--rss-side-bases is",
                _ => "--read-border is",
            };
            return Err(Error::settings(format!(
                "--adjust-rss-side shortens the bases of --rss-side-bases, gene by gene, so that \
                 they stay clear of --read-border, and {missing} not given. Give both, for example \
                 --rss-side-bases 10 --read-border 3 --adjust-rss-side, or leave --adjust-rss-side out"
            )));
        }
        Ok(match self.rss_side_bases {
            Some(length) => FlankMode::Extension(length),
            None => FlankMode::Rss(self.rss.clone()),
        })
    }

    /// How the spacers of the signals are known (`--spacer-bases`). A
    /// length of the spacer where no part that it cuts is reported is
    /// refused.
    fn spacer_bases(&self, rss_side: &FlankMode) -> Result<SpacerRule> {
        let Some(given) = self.spacer_bases else {
            return Ok(SpacerRule::FromReads);
        };
        let cut_by_it = !exact::flanks::Layout::of(self.gene, rss_side, self.far_side_bases)
            .sides_by_spacer()
            .is_empty();
        if !cut_by_it {
            return Err(Error::invalid(
                "--spacer-bases gives the length of the spacer, by which the parts spacer \
                 and nonamer of the recombination signal are cut, and neither of them is \
                 reported. Name them with --rss, for example --rss heptamer,spacer,nonamer, \
                 or leave --spacer-bases out",
            ));
        }
        Ok(SpacerRule::Given(given.for_gene(self.gene)?))
    }
}

/// Layout of the output file of `search nearest`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Format {
    /// One row per read with named columns: allele, strand, identity,
    /// differences, positions, CIGAR and the matching part of the read
    Table,
    /// The twelve columns of `blastn -outfmt 6`, without a header
    Blast,
}

const SCORING: &str = "Scoring of the alignment";

#[derive(Debug, Args)]
pub struct NearestArgs {
    /// Reads: a FASTA file, or the table written by `preprocess
    /// demultiplex` (columns name and genomic_sequence). May be gzipped
    #[arg(verbatim_doc_comment, value_name = "READS")]
    reads: PathBuf,
    /// Sequences to look for in the reads, for example known alleles
    /// (FASTA)
    #[arg(verbatim_doc_comment, value_name = "ALLELES")]
    database: PathBuf,
    /// Where to write the matches (tab-separated; gzipped if the name ends
    /// in .gz)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Layout of the output
    #[arg(verbatim_doc_comment, short = 'f', long = "format", value_name = "LAYOUT", value_enum, default_value_t = Format::Table)]
    format: Format,
    /// How near a read must be to an allele (0-1). 0.9 allows one
    /// difference per ten bases of the allele. Reads further from every
    /// allele are left out; lower values take longer. A short allele
    /// matches with fewer differences than this allows, or not at all
    /// (under 15 bases): as many as chance does not produce
    #[arg(verbatim_doc_comment, short = 'i', long = "min-identity", value_name = "SHARE", default_value_t = 0.9, value_parser = share, allow_negative_numbers = true)]
    min_identity: f64,
    /// Smallest share of the allele that must lie inside the read (0-1).
    /// 1 keeps only reads that hold the allele from end to end
    #[arg(verbatim_doc_comment, long = "min-coverage", value_name = "SHARE", default_value_t = 0.5, value_parser = share, allow_negative_numbers = true)]
    min_coverage: f64,
    /// Score of two equal bases
    #[arg(verbatim_doc_comment, long = "match", value_name = "SCORE", default_value_t = 2, value_parser = positive_score, allow_negative_numbers = true, help_heading = SCORING)]
    matched: i32,
    /// Cost of two different bases
    #[arg(verbatim_doc_comment, long = "mismatch", value_name = "COST", default_value_t = 3, value_parser = positive_score, allow_negative_numbers = true, help_heading = SCORING)]
    mismatch: i32,
    /// Cost of starting a gap (an inserted or deleted stretch)
    #[arg(verbatim_doc_comment, long = "gap-open", value_name = "COST", default_value_t = 5, value_parser = non_negative_score, allow_negative_numbers = true, help_heading = SCORING)]
    gap_open: i32,
    /// Cost of every base of a gap
    #[arg(verbatim_doc_comment, long = "gap-extend", value_name = "COST", default_value_t = 2, value_parser = positive_score, allow_negative_numbers = true, help_heading = SCORING)]
    gap_extend: i32,
}

impl NearestArgs {
    fn run(self) -> Result<()> {
        nearest::run(&NearestParams {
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

#[derive(Debug, Args)]
pub struct HeptamerArgs {
    /// Reads of the plate: the table written by `preprocess demultiplex`
    #[arg(verbatim_doc_comment, value_name = "READS")]
    tsv: PathBuf,
    /// Known V alleles (FASTA, names like IGHV1-69*01)
    #[arg(verbatim_doc_comment, value_name = "ALLELES")]
    fasta: PathBuf,
    /// Where to write every read in which an allele and its heptamer were
    /// found (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Where to write one row per rebuilt allele, with its read counts
    #[arg(verbatim_doc_comment, value_name = "SUMMARY")]
    summary: PathBuf,
    /// File listing the accepted heptamers per chain (JSON, for example
    /// {"IGHV": ["CACAGTG", "CACAATG"]})
    #[arg(verbatim_doc_comment, short = 'j', long = "heptamers", value_name = "FILE", default_value = DEFAULT_HEPTAMER_FILE)]
    heptamers: PathBuf,
    /// Chain: IGHV, IGKV or IGLV. Selects the heptamer list
    #[arg(verbatim_doc_comment, long = "chain", value_name = "CHAIN", default_value = "IGHV", value_parser = ["IGKV", "IGLV", "IGHV"])]
    chain: String,
    /// Number of the seven bases of a heptamer in a read that may differ
    /// from a listed heptamer (0 to 6)
    #[arg(verbatim_doc_comment, long = "max-heptamer-distance", value_name = "DIFFERENCES", default_value_t = 1, value_parser = heptamer_differences, allow_negative_numbers = true)]
    max_heptamer_distance: usize,
    /// Number of bases to ignore at the start of each database allele
    #[arg(verbatim_doc_comment, long = "ignore-start", value_name = "BASES", default_value_t = 0, value_parser = count, allow_negative_numbers = true)]
    ignore_start: usize,
    /// Number of bases to ignore at the end of each database allele; the end
    /// is rebuilt from the read up to the heptamer
    #[arg(verbatim_doc_comment, long = "ignore-end", value_name = "BASES", default_value_t = 8, value_parser = count, allow_negative_numbers = true)]
    ignore_end: usize,
    /// Minimum reads of a sequence in a donor (`count`) for a row of the
    /// summary
    #[arg(verbatim_doc_comment, short = 'c', long = "min-count", value_name = "N", default_value_t = 1, value_parser = positive_integer, allow_negative_numbers = true)]
    min_count: i64,
    /// Minimum reads of a sequence relative to the best sequence of the
    /// same gene in the donor (`ratio`, 0-1), as in `search exact`
    #[arg(verbatim_doc_comment, short = 'r', long = "min-ratio", value_name = "SHARE", default_value_t = 0.0, value_parser = share, allow_negative_numbers = true)]
    min_ratio: f64,
    /// Minimum reads of a sequence relative to the best sequence rebuilt
    /// from the same allele of the database in the donor
    /// (`ratio_within_allele`, 0-1). Removes rarely seen ends
    #[arg(verbatim_doc_comment, long = "min-ratio-within-allele", value_name = "SHARE", default_value_t = 0.25, value_parser = share, allow_negative_numbers = true)]
    min_ratio_within_allele: f64,
    /// Use only the first N reads (0 = all). For quick tests
    #[arg(verbatim_doc_comment, long = "max-reads", value_name = "N", default_value_t = 0, value_parser = count, allow_negative_numbers = true)]
    max_reads: usize,
}

/// The value of `--max-heptamer-distance`: fewer bases than a heptamer
/// has, or any seven bases would be one.
fn heptamer_differences(text: &str) -> std::result::Result<usize, String> {
    let differences = count(text)?;
    let bases = heptamer::HEPTAMER_LENGTH;
    if differences >= bases {
        return Err(format!(
            "a heptamer has {bases} bases: if {differences} of them may differ, any seven bases are taken for one. Give a number from 0 to {}",
            bases - 1
        ));
    }
    Ok(differences)
}

impl HeptamerArgs {
    fn run(self) -> Result<()> {
        heptamer::run(&HeptamerParams {
            reads: self.tsv,
            alleles: self.fasta,
            output: self.output,
            summary: self.summary,
            heptamers: self.heptamers,
            chain: self.chain,
            max_heptamer_distance: self.max_heptamer_distance,
            ignore_start: self.ignore_start,
            ignore_end: self.ignore_end,
            thresholds: heptamer::SummaryThresholds {
                min_count: self.min_count,
                min_ratio: self.min_ratio,
                min_ratio_within_allele: self.min_ratio_within_allele,
            },
            max_reads: self.max_reads,
        })
    }
}

#[derive(Debug, Args)]
pub struct GenomeArgs {
    /// Table with the candidate alleles (for example the result of
    /// `discover alleles`)
    #[arg(verbatim_doc_comment, value_name = "CANDIDATES")]
    tsv: PathBuf,
    /// Where to write the candidates with their places (gzipped, `.gz` is
    /// added). With --chromosome, those that are dropped are written to a
    /// file with `.discarded.tsv` added to this name
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// The genome(s) to look in. grch38, t2t or grch37: the human genome
    /// with its latest patches at the UCSC server, of which only the
    /// regions with immunoglobulin genes are fetched. Or a .2bit file or
    /// its address, read by stretches; or a FASTA file (may be gzipped),
    /// its address, or - for the standard input, read from start to end.
    /// Several genomes are searched as one
    #[arg(verbatim_doc_comment, value_name = "GENOME", required = true, num_args = 1..)]
    genome: Vec<String>,
    /// Keep only the candidates whose nearest place is on this
    /// chromosome (14, chr14 or "chromosome 14"): in the human genome 14
    /// for the heavy chain, 2 for kappa, 22 for lambda. Any chromosome the
    /// genome has can be named; one of which nothing was read is refused,
    /// with the chromosomes the genome has. Without it every candidate is
    /// kept
    #[arg(verbatim_doc_comment, long = "chromosome", value_name = "NAME")]
    chromosome: Option<String>,
    /// A stretch of a .2bit genome to look in, in place of the usual
    /// regions, written as for a genome browser: chr2:88500000-90500000.
    /// May be given several times
    #[arg(
        verbatim_doc_comment,
        long = "region",
        value_name = "RECORD:FIRST-LAST",
        value_parser = region
    )]
    region: Vec<String>,
    /// Column with the names of the candidates
    #[arg(
        verbatim_doc_comment,
        short = 'n',
        long = "name-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    name_column: String,
    /// Column with the sequence to look for; several, comma-separated,
    /// are joined in the order given. For short genes use
    /// sequence_with_flanks, the gene with its flanks: a D gene alone
    /// occurs in many places by chance
    #[arg(
        verbatim_doc_comment,
        short = 's',
        long = "sequence-column",
        value_name = "COLUMNS",
        default_value = "sequence"
    )]
    sequence_column: String,
    /// How near a place in the genome must be to a candidate to count
    /// (0-1). 0.8 allows one difference per five bases, enough to find
    /// the nearest relative of a gene the genome does not hold
    #[arg(verbatim_doc_comment, short = 'i', long = "min-identity", value_name = "SHARE", default_value_t = 0.8, value_parser = share, allow_negative_numbers = true)]
    min_identity: f64,
    /// With --chromosome: count only records of the chromosome whose
    /// header matches this pattern, for example
    /// "Primary Assembly|alternate locus" to leave out patches of an NCBI
    /// genome
    #[arg(
        verbatim_doc_comment,
        long = "header-pattern",
        value_name = "PATTERN",
        value_parser = pattern,
        allow_hyphen_values = true,
        requires = "chromosome"
    )]
    header_pattern: Option<String>,
}

impl GenomeArgs {
    fn run(self) -> Result<()> {
        genome::run(&GenomeParams {
            tsv: self.tsv,
            output: self.output,
            genomes: self.genome,
            chromosome: self.chromosome,
            name_column: self.name_column,
            sequence_columns: split_list(&self.sequence_column),
            tag: self.header_pattern,
            min_identity: self.min_identity,
            regions: self.region,
        })
    }
}
