//! `discover` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand, ValueEnum};

use crate::error::Error;

use super::presets::{describe_presets, resolve, resolve_blast_args, Preset, PresetValues};
use super::validators::{
    any_number, count, non_negative_integer, positive_count, positive_integer, preset, share,
};
use crate::columns::counts::CountThresholds;
use crate::commands::discover::alleles::workdir::DEFAULT_WORK_DIR;
use crate::commands::discover::alleles::{
    self, AbsorbSettings, Aligner, AllelesParams, VersionSettings, DEFAULT_ABSORB_SHARE,
    DEFAULT_BUILTIN_IDENTITY, DEFAULT_FLANK_SHARE, DEFAULT_FLANK_VARIATION,
};
use crate::commands::discover::hsmm::{self, usual, HsmmParams};
use crate::error::Result;
use crate::info;

#[derive(Debug, Subcommand)]
pub enum DiscoverCommand {
    /// Find new V, D and J alleles by aligning reads to the known alleles
    ///
    /// Every read is aligned to the known alleles by the aligner built
    /// into this program. Sequences that differ from every known allele
    /// and pass the thresholds are reported per donor, with the evidence
    /// for each.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = ALLELES_EXAMPLES)]
    Alleles(Box<AllelesArgs>),
    /// Find D genes with a hidden semi-Markov model of their signals
    ///
    /// The model (HSMM) learns from the reads of known D alleles what the
    /// recombination signals on both sides of a D gene look like, and then
    /// finds D genes by these signals. It therefore also finds D genes
    /// unlike any known allele.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = DGENES_EXAMPLES)]
    Dgenes(DgenesArgs),
}

const ALLELES_EXAMPLES: &str = "\
Examples:
  New V alleles of a plate, with the settings tuned for V genes:
    immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V

  To repeat an analysis made with BLAST (legacy; BLAST+ must be installed):
    immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V --assign-with blast

  The values behind -g V, -g D and -g J:
    immunediscover discover alleles --show-presets

Guide: https://mashu.github.io/immunediscover/discover-alleles/";

const DGENES_EXAMPLES: &str = "\
Example:
  immunediscover discover dgenes demux.tsv.gz IGHD.fasta d_genes.tsv

Guide: https://mashu.github.io/immunediscover/commands/#discover-dgenes";

impl DiscoverCommand {
    pub fn run(self) -> Result<()> {
        match self {
            DiscoverCommand::Alleles(args) => args.run(),
            DiscoverCommand::Dgenes(args) => args.run(),
        }
    }
}

/// The program that assigns the reads to the known alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Assigner {
    /// The aligner built into this program. Needs no other software and
    /// compares the whole allele, so differences at its ends are counted
    Builtin,
    /// Legacy: NCBI blastn, which must be installed. Kept to repeat
    /// analyses that were made with it; it may stop before the end of an
    /// allele
    Blast,
}

const ASSIGNING: &str = "Assigning reads to alleles";
const REPORTED: &str = "What is reported";
const COUNTING: &str = "Reads with a sequencing error";
const FLANKS: &str = "Bases around the allele (flanks)";
const PRESETS: &str = "Presets";
const OUTPUT: &str = "Output";

#[derive(Debug, Args)]
pub struct AllelesArgs {
    /// Reads of the plate, one row per read: the table written by
    /// `preprocess demultiplex` (columns well, donor, name, genomic_sequence)
    #[arg(verbatim_doc_comment, value_name = "READS", required = true)]
    input: Option<PathBuf>,
    /// Known alleles (FASTA, names like IGHV1-69*01)
    #[arg(verbatim_doc_comment, value_name = "ALLELES", required = true)]
    fasta: Option<PathBuf>,
    /// Where to write the result table (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT", required = true)]
    output: Option<PathBuf>,

    /// Which program aligns the reads to the known alleles. Leave it at
    /// the built-in aligner unless an analysis made with BLAST has to be
    /// repeated
    #[arg(verbatim_doc_comment, long = "assign-with", value_name = "PROGRAM", value_enum, default_value_t = Assigner::Builtin, help_heading = ASSIGNING)]
    assign_with: Assigner,
    /// Legacy, with --assign-with blast: settings passed on to blastn.
    /// Change only if you know BLAST
    /// [default: "-task megablast -subject_besthit -num_alignments 5 -qcov_hsp_perc 50"]
    #[arg(
        verbatim_doc_comment,
        long = "blast-args",
        value_name = "TEXT",
        allow_hyphen_values = true,
        help_heading = ASSIGNING
    )]
    blast_args: Option<String>,
    /// For the built-in aligner: how near a read must be to an allele
    /// (with its flanks) to be given to it (0-1). 0.7 allows three
    /// differences per ten bases, counted over the bases of the allele
    /// and its flanks that lie in the read. Reads further from every
    /// allele get no allele. Raise it (for example to 0.9) to save time
    /// on plates with many reads that belong to no gene of the database
    /// [default: 0.7]
    #[arg(verbatim_doc_comment, short = 'i', long = "min-identity", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = ASSIGNING)]
    min_identity: Option<f64>,
    /// Minimum share (0-1) of an allele and its flanks that must lie in
    /// a read for the read to be assigned to it [default: 0.1]
    #[arg(verbatim_doc_comment, long = "min-coverage", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = ASSIGNING)]
    min_coverage: Option<f64>,
    /// Pseudogenes (FASTA). A sequence that is one of them, or at least as
    /// near to one of them as to any allele, is not reported
    #[arg(
        verbatim_doc_comment,
        short = 'p',
        long = "pseudogenes",
        value_name = "FASTA",
        default_value = "",
        hide_default_value = true,
        help_heading = ASSIGNING
    )]
    pseudogenes: String,
    /// Work everything out again instead of reusing what an earlier run
    /// on the same reads and alleles stored (the learned flanks; with
    /// --assign-with blast also the assignments)
    #[arg(verbatim_doc_comment, long = "ignore-cache", help_heading = ASSIGNING)]
    ignore_cache: bool,
    /// Folder for intermediate files. The learned flanks, and assignments
    /// by BLAST, are kept there and reused by later runs; it is safe to
    /// delete
    #[arg(verbatim_doc_comment, long = "work-dir", value_name = "FOLDER", default_value = DEFAULT_WORK_DIR, help_heading = ASSIGNING)]
    work_dir: String,

    /// Use the settings tuned for V, D or J genes (see --show-presets). Any
    /// option given explicitly takes precedence over the preset
    #[arg(verbatim_doc_comment, short = 'g', long = "gene", value_name = "V|D|J", value_parser = preset, help_heading = PRESETS)]
    gene: Option<Preset>,
    /// Print the V, D and J presets and exit
    #[arg(
        verbatim_doc_comment,
        short = 'G',
        long = "show-presets",
        exclusive = true,
        help_heading = PRESETS
    )]
    show_presets: bool,

    /// Minimum reads of a sequence in a donor (`count`: all reads that
    /// show the sequence, whatever its flanks) [default: 5]
    #[arg(verbatim_doc_comment, short = 'c', long = "min-count", value_name = "N", value_parser = positive_integer, allow_negative_numbers = true, help_heading = REPORTED)]
    min_count: Option<i64>,
    /// Minimum reads of a sequence relative to the best allele of the same
    /// gene in the donor (`ratio`, 0-1). Sequencing errors stay far below
    /// it; a second allele of the gene is near 1 [default: 0.1]
    #[arg(verbatim_doc_comment, short = 'r', long = "min-ratio", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = REPORTED)]
    min_ratio: Option<f64>,
    /// Minimum reads that show the sequence with the same flanks
    /// (`full_count`; a read with one base of the flanks read wrongly
    /// counts with the others). These reads are a part of all reads of
    /// the sequence, so the value cannot be larger than --min-count.
    /// Lower it to keep sequences whose reads are spread over several
    /// versions of the flanks [default: the value of --min-count]
    #[arg(verbatim_doc_comment, long = "min-full-count", value_name = "N", value_parser = positive_integer, allow_negative_numbers = true, help_heading = REPORTED)]
    min_full_count: Option<i64>,
    /// Minimum of those reads relative to the best of the same gene in
    /// the donor (`full_ratio`, 0-1) [default: the value of --min-ratio]
    #[arg(verbatim_doc_comment, long = "min-full-ratio", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = REPORTED)]
    min_full_ratio: Option<f64>,
    /// Maximum number of differences from the nearest database allele.
    /// Sequences further away are not reported, and the other sequences
    /// are not compared with them [default: 20]
    #[arg(verbatim_doc_comment, short = 'd', long = "max-distance", value_name = "DIFFERENCES", value_parser = non_negative_integer, allow_negative_numbers = true, help_heading = REPORTED)]
    max_distance: Option<i64>,
    /// Minimum length of the matching part of a read (the allele plus its
    /// flanks). Shorter matches are fragments [default: 290]
    #[arg(verbatim_doc_comment, short = 'l', long = "min-length", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = REPORTED)]
    min_length: Option<usize>,
    /// Minimum number of bases between the allele and each end of the
    /// read: the bases of the flanks the read holds beyond the allele and
    /// those of the read beyond them. A read that does not hold the
    /// allele whole at one end has none there. Removes alleles cut off by
    /// the read end [default: 0]
    #[arg(verbatim_doc_comment, short = 'e', long = "min-edge", value_name = "BASES", value_parser = non_negative_integer, allow_negative_numbers = true, help_heading = REPORTED)]
    min_edge: Option<i64>,
    /// Minimum length of the found sequence relative to the database allele
    /// (0-1). Removes truncated sequences [default: 0.6]
    #[arg(verbatim_doc_comment, long = "min-relative-length", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = REPORTED)]
    min_relative_length: Option<f64>,

    /// Number of bases recorded before each allele. Alleles are searched
    /// together with the bases the reads show around them (their flanks),
    /// which says where an allele starts and ends and, for a short
    /// allele, that the place is its gene at all [default: 20]
    #[arg(verbatim_doc_comment, long = "flank-before", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = FLANKS)]
    flank_before: Option<usize>,
    /// Number of bases recorded after each allele [default: 20]
    #[arg(verbatim_doc_comment, long = "flank-after", value_name = "BASES", value_parser = count, allow_negative_numbers = true, help_heading = FLANKS)]
    flank_after: Option<usize>,
    /// Flanks are learned from the reads that hold an allele unchanged.
    /// Where no read holds any allele of a gene unchanged, they are
    /// learned from the reads nearest to its alleles: this is the largest
    /// number of differences such a read may have from the allele. It is
    /// never more than one difference in 10 bases of the allele (more is
    /// not looked for: the search would take hours), and never more than
    /// chance allows for an allele of that length, so short alleles
    /// learn from unchanged reads only
    /// [default: one difference per 20 bases of the allele]
    #[arg(verbatim_doc_comment, long = "flank-max-distance", value_name = "DIFFERENCES", value_parser = count, allow_negative_numbers = true, help_heading = FLANKS)]
    flank_max_distance: Option<usize>,
    /// How much the flanks of one allele may differ from read to read and
    /// still be one version of its flanks: the largest share of the bases
    /// of a flank that differ (0-1). 0.15 is 3 bases in 20. Reads whose
    /// flanks differ more show another version, which is searched as
    /// well if enough reads show it (--min-flank-share)
    #[arg(verbatim_doc_comment, long = "max-flank-variation", value_name = "SHARE", default_value_t = DEFAULT_FLANK_VARIATION, value_parser = share, allow_negative_numbers = true, help_heading = FLANKS)]
    max_flank_variation: f64,
    /// The smallest share of the reads of an allele that must show a
    /// further version of its flanks for that version to be searched as
    /// well (0-1). The version most reads show is always searched; at
    /// most four versions are. The same share of the reads of a donor
    /// must show an end of a gene for it to count as one
    #[arg(verbatim_doc_comment, long = "min-flank-share", value_name = "SHARE", default_value_t = DEFAULT_FLANK_SHARE, value_parser = share, allow_negative_numbers = true, help_heading = FLANKS)]
    min_flank_share: f64,
    /// Do not lend flanks to alleles that the reads gave none. By default
    /// such an allele takes the flanks of the other alleles of its gene
    /// or, if the reads gave its gene none, those of the nearest allele
    /// of another gene, so that every allele is searched. With this flag
    /// it is not searched
    #[arg(verbatim_doc_comment, long = "no-borrowed-flanks", help_heading = FLANKS)]
    no_borrowed_flanks: bool,
    /// How well the flanks of an allele must match the read when they are
    /// cut off again (0-1). A sequence whose flanks match worse on either
    /// side is dropped [default: 0.75]
    #[arg(verbatim_doc_comment, long = "min-flank-identity", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = FLANKS)]
    min_flank_identity: Option<f64>,
    /// How many versions of the flanks to report per allele (rows with the
    /// same sequence in different flanks)
    #[arg(verbatim_doc_comment, long = "flank-variants", value_name = "N", default_value_t = 1, value_parser = positive_count, allow_negative_numbers = true, help_heading = FLANKS)]
    flank_variants: usize,
    /// Also write the rows whose flanks could not be cut off, under the
    /// sequences: those with at least --min-count and --min-full-count
    /// reads. Their sequence, db_distance and ratios are empty and their
    /// name ends in _untrimmed. For troubleshooting: nothing is counted
    /// with them or compared with them, so the rows of the sequences are
    /// the same with and without this flag
    #[arg(verbatim_doc_comment, long = "keep-untrimmed", help_heading = FLANKS)]
    keep_untrimmed: bool,

    /// Count reads that are one difference away from a more abundant
    /// sequence of the same gene in the donor with that sequence: its
    /// own reads with a sequencing error. A sequence whose reads are
    /// thinned out by errors then reaches --min-count. Reads that show
    /// an allele of the database, or a sequence that passes the
    /// thresholds in another donor, are never counted with another
    /// sequence, and no sequence that is reported without the option is
    /// lost with it. Off by default; the reads taken in are listed in
    /// `<output>.absorbed.tsv.gz`
    #[arg(verbatim_doc_comment, long = "absorb-errors", help_heading = COUNTING)]
    absorb_errors: bool,
    /// With --absorb-errors: the largest group of identical reads that
    /// is counted with a sequence one difference away, as a share of
    /// that sequence's reads (0-1). A single read is always taken in. A
    /// second allele one base from the first has many times this share
    /// and stays [default: 0.01]
    #[arg(verbatim_doc_comment, long = "absorb-max-share", value_name = "SHARE", value_parser = share, allow_negative_numbers = true, help_heading = COUNTING)]
    absorb_max_share: Option<f64>,

    /// Also write every sequence before the thresholds to
    /// `<output>.unfiltered.tsv.gz`. Alleles whose reads are spread over
    /// several flanks, none passing on its own, are always listed in
    /// `<output>.flank-split.tsv.gz`
    #[arg(verbatim_doc_comment, long = "write-unfiltered", help_heading = OUTPUT)]
    write_unfiltered: bool,
    /// Leave out the seven evidence columns (copies, evidence, relation,
    /// donors_seen, carriers, segregates, usual_parent_ratio). They
    /// describe how much of every reported sequence a donor holds and what
    /// the other donors of the plate say about it. Explained in the user
    /// guide: https://mashu.github.io/immunediscover/evidence/
    #[arg(verbatim_doc_comment, long = "no-evidence", help_heading = OUTPUT)]
    no_evidence: bool,
}

impl AllelesArgs {
    fn run(self) -> Result<()> {
        if self.show_presets {
            return crate::logging::streams::print(&describe_presets());
        }
        // Required by the option parser unless --show-presets stands alone.
        let file = |given: Option<PathBuf>| given.expect("the parser requires the argument");
        if self.assign_with == Assigner::Builtin && self.blast_args.is_some() {
            return Err(Error::settings(
                "--blast-args sets options of blastn, but the reads are assigned by the built-in aligner. Add --assign-with blast to use BLAST, or leave --blast-args out",
            ));
        }
        if self.assign_with == Assigner::Blast && self.min_identity.is_some() {
            return Err(Error::settings(
                "--min-identity is an option of the built-in aligner and has no effect with --assign-with blast; use --blast-args for the settings of BLAST",
            ));
        }
        if self.absorb_max_share.is_some() && !self.absorb_errors {
            return Err(Error::settings(
                "--absorb-max-share has no effect without --absorb-errors",
            ));
        }
        let resolved = resolve(
            self.gene,
            PresetValues {
                forward: self.flank_before,
                reverse: self.flank_after,
                min_ratio: self.min_ratio,
                length: self.min_length,
                max_distance: self.max_distance,
                min_count: self.min_count,
                edge: self.min_edge,
                subject_coverage: self.min_coverage,
                min_quality: self.min_flank_identity,
                min_core_coverage: self.min_relative_length,
            },
        );
        // The settings of blastn belong to BLAST alone: the built-in
        // aligner neither uses nor reports them.
        let aligner = match self.assign_with {
            Assigner::Blast => Aligner::Blast {
                args: resolve_blast_args(self.gene, self.blast_args),
            },
            Assigner::Builtin => Aligner::Builtin {
                min_identity: self.min_identity.unwrap_or(DEFAULT_BUILTIN_IDENTITY),
            },
        };
        let params = AllelesParams {
            input: file(self.input),
            fasta: file(self.fasta),
            output: file(self.output),
            pseudogenes: (!self.pseudogenes.is_empty()).then(|| PathBuf::from(&self.pseudogenes)),
            thresholds: CountThresholds::new(
                resolved.min_count,
                resolved.min_ratio,
                self.min_full_count,
                self.min_full_ratio,
            )?,
            min_coverage: resolved.subject_coverage,
            max_distance: resolved.max_distance,
            min_length: resolved.length,
            min_edge: resolved.edge,
            aligner,
            ignore_cache: self.ignore_cache,
            flank_before: resolved.forward,
            flank_after: resolved.reverse,
            flank_max_distance: self.flank_max_distance,
            flank_versions: VersionSettings {
                max_variation: self.max_flank_variation,
                min_share: self.min_flank_share,
            },
            borrowed_flanks: !self.no_borrowed_flanks,
            min_flank_identity: resolved.min_quality,
            keep_untrimmed: self.keep_untrimmed,
            min_relative_length: resolved.min_core_coverage,
            flank_variants: self.flank_variants,
            write_unfiltered: self.write_unfiltered,
            evidence: !self.no_evidence,
            absorb: self.absorb_errors.then(|| AbsorbSettings {
                max_share: self.absorb_max_share.unwrap_or(DEFAULT_ABSORB_SHARE),
            }),
            work_dir: self.work_dir,
        };
        // Wrong or missing files are reported before anything else is
        // printed.
        params.check_inputs()?;
        info!("Settings in effect:");
        for line in settings_in_effect(&params) {
            info!("  {line}");
        }
        alleles::run(&params)
    }
}

/// The settings of a discovery run after presets and defaults, written
/// with the names of the options so that a run can be repeated from its
/// log.
fn settings_in_effect(params: &AllelesParams) -> Vec<String> {
    let assignment = match &params.aligner {
        Aligner::Blast { args } => format!("--assign-with blast --blast-args \"{args}\""),
        Aligner::Builtin { min_identity } => {
            format!("--assign-with builtin --min-identity {min_identity}")
        }
    };
    let mut flags: Vec<&str> = Vec::new();
    if !params.borrowed_flanks {
        flags.push("--no-borrowed-flanks");
    }
    if params.keep_untrimmed {
        flags.push("--keep-untrimmed");
    }
    if params.ignore_cache {
        flags.push("--ignore-cache");
    }
    if params.write_unfiltered {
        flags.push("--write-unfiltered");
    }
    if !params.evidence {
        flags.push("--no-evidence");
    }
    let mut lines = vec![
        format!(
            "reads {}, known alleles {}, pseudogenes {}",
            params.input.display(),
            params.fasta.display(),
            params
                .pseudogenes
                .as_ref()
                .map_or("none".to_string(), |p| p.display().to_string())
        ),
        assignment,
        format!(
            "--min-count {} --min-ratio {} --min-full-count {} --min-full-ratio {}",
            params.thresholds.min_count,
            params.thresholds.min_ratio,
            params.thresholds.min_full_count,
            params.thresholds.min_full_ratio
        ),
        format!(
            "--max-distance {} --min-length {} --min-edge {}",
            params.max_distance,
            params.min_length,
            params.min_edge
        ),
        format!(
            "--min-coverage {} --min-relative-length {} --min-flank-identity {} --flank-variants {}",
            params.min_coverage, params.min_relative_length, params.min_flank_identity, params.flank_variants
        ),
        format!(
            "--flank-before {} --flank-after {}{} --max-flank-variation {} --min-flank-share {}",
            params.flank_before,
            params.flank_after,
            // Left out, the value follows the length of every allele.
            params
                .flank_max_distance
                .map_or(String::new(), |d| format!(" --flank-max-distance {d}")),
            params.flank_versions.max_variation,
            params.flank_versions.min_share
        ),
    ];
    if let Some(absorb) = &params.absorb {
        lines.push(format!(
            "--absorb-errors --absorb-max-share {}",
            absorb.max_share
        ));
    }
    if !flags.is_empty() {
        lines.push(flags.join(" "));
    }
    lines
}

const LEARNING: &str = "Learning the model";
const DETECTING: &str = "Detecting D genes";

#[derive(Debug, Args)]
pub struct DgenesArgs {
    /// Reads of the plate: the table written by `preprocess demultiplex`
    #[arg(verbatim_doc_comment, value_name = "READS")]
    tsv: PathBuf,
    /// Known D alleles (FASTA). Their reads teach the model what the
    /// recombination signals around a D gene look like
    #[arg(verbatim_doc_comment, value_name = "ALLELES")]
    fasta: PathBuf,
    /// Where to write the D sequences found, known and new, with their
    /// flanks (.gz is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,

    /// Minimum reads of a known D allele for it to be used for learning
    #[arg(verbatim_doc_comment, long = "train-min-count", value_name = "N", default_value_t = usual::TRAIN_MIN_COUNT, value_parser = positive_integer, allow_negative_numbers = true, help_heading = LEARNING)]
    train_min_count: i64,
    /// Minimum reads of a known D allele relative to the best allele of its
    /// gene in the donor (0-1), for the allele to be used for learning
    #[arg(verbatim_doc_comment, long = "train-min-ratio", value_name = "SHARE", default_value_t = usual::TRAIN_MIN_RATIO, value_parser = share, allow_negative_numbers = true, help_heading = LEARNING)]
    train_min_ratio: f64,
    /// Use only the first N reads (0 = all). For quick tests
    #[arg(verbatim_doc_comment, long = "max-reads", value_name = "N", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = LEARNING)]
    max_reads: usize,

    /// The most doubt about where the gene lies in a read (0-1). The model
    /// tries every place for the gene and its signals; the doubt is how
    /// much of what it makes of the read falls on other places than the
    /// best (column `placement_doubt`). A read with more doubt is left
    /// out. This says where a gene is, not whether one is there: see
    /// --min-signal-log-odds
    #[arg(verbatim_doc_comment, long = "max-placement-doubt", value_name = "SHARE", default_value_t = usual::MAX_PLACEMENT_DOUBT, value_parser = share, allow_negative_numbers = true, help_heading = DETECTING)]
    max_placement_doubt: f64,
    /// The least log-odds of the signals of a D gene in a read (column
    /// `signal_log_odds`): how many times better the read fits the two
    /// heptamers and two nonamers of the model than bases drawn at
    /// random, as a power of ten. 0 is as well as random bases, 1 ten and
    /// 3 a thousand times better. A read below it is left out. The signals are
    /// weighed together, so a gene with an unusual base in a heptamer is
    /// kept; but each of the two signals, before and after the gene, must
    /// by itself fit no worse than random bases, or no worse than this
    /// limit when it is below 0. A large negative number, such as -1000,
    /// keeps every read
    #[arg(verbatim_doc_comment, long = "min-signal-log-odds", value_name = "NUMBER", default_value_t = usual::MIN_SIGNAL_LOG_ODDS, value_parser = any_number, allow_negative_numbers = true, help_heading = DETECTING)]
    min_signal_log_odds: f64,
    /// Shortest D gene looked for. 0, the default, stands for 10 bases, or
    /// for the length of the shortest known D allele when that is shorter
    #[arg(verbatim_doc_comment, long = "min-gene-length", value_name = "BASES", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = DETECTING)]
    min_gene_length: usize,
    /// Longest D gene looked for. 0, the default, stands for 70 bases, or
    /// for the length of the longest known D allele when that is longer
    #[arg(verbatim_doc_comment, long = "max-gene-length", value_name = "BASES", default_value_t = 0, value_parser = count, allow_negative_numbers = true, help_heading = DETECTING)]
    max_gene_length: usize,
    /// Minimum probability the model gives the heptamer before the gene
    /// (`heptamer_prob_pre`, 0-1): how usual these seven bases are among the
    /// heptamers it learned from. 0 switches the check off, which is the
    /// default: one unusual base brings a heptamer below 0.05, and a D
    /// gene whose heptamer differs from the known ones is still a D gene
    #[arg(verbatim_doc_comment, long = "min-heptamer-prob-pre", value_name = "PROBABILITY", default_value_t = usual::MIN_HEPTAMER, value_parser = share, allow_negative_numbers = true, help_heading = DETECTING)]
    min_heptamer_prob_pre: f64,
    /// Minimum probability the model gives the heptamer after the gene
    /// (`heptamer_prob_post`, 0-1); 0 switches the check off (the default)
    #[arg(verbatim_doc_comment, long = "min-heptamer-prob-post", value_name = "PROBABILITY", default_value_t = usual::MIN_HEPTAMER, value_parser = share, allow_negative_numbers = true, help_heading = DETECTING)]
    min_heptamer_prob_post: f64,

    /// Minimum reads for a found D sequence to be reported
    #[arg(verbatim_doc_comment, short = 'c', long = "min-count", value_name = "N", default_value_t = usual::MIN_COUNT, value_parser = positive_integer, allow_negative_numbers = true, help_heading = REPORTED)]
    min_count: i64,
    /// Minimum reads of a found D sequence relative to the best of its gene
    /// in the donor (0-1), to be reported
    #[arg(verbatim_doc_comment, short = 'r', long = "min-ratio", value_name = "SHARE", default_value_t = usual::MIN_RATIO, value_parser = share, allow_negative_numbers = true, help_heading = REPORTED)]
    min_ratio: f64,
}

impl DgenesArgs {
    fn run(self) -> Result<()> {
        hsmm::run(&HsmmParams {
            tsv: self.tsv,
            fasta: self.fasta,
            output: self.output,
            train_min_ratio: self.train_min_ratio,
            train_min_count: self.train_min_count,
            max_placement_doubt: self.max_placement_doubt,
            min_signal_log_odds: self.min_signal_log_odds,
            min_gene_len: self.min_gene_length,
            max_gene_len: self.max_gene_length,
            limit: self.max_reads,
            min_count: self.min_count,
            min_ratio: self.min_ratio,
            min_heptamer_prob_pre: self.min_heptamer_prob_pre,
            min_heptamer_prob_post: self.min_heptamer_prob_post,
        })
        .map(|_| ())
    }
}
