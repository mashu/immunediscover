//! `discover` command group.

use std::path::PathBuf;

use clap::{ArgAction, Args, Subcommand, ValueEnum};

use crate::error::Error;

use super::presets::{describe_presets, resolve, resolve_blast_args, Preset, PresetValues};
use super::validators::{count, non_negative_integer, positive_count, positive_integer, share};
use crate::commands::discover::blast::workdir::DEFAULT_WORK_DIR;
use crate::commands::discover::blast::{self, Aligner, BlastParams, DEFAULT_BUILTIN_IDENTITY};
use crate::commands::discover::hsmm::{self, HsmmParams};
use crate::error::Result;
use crate::info;

#[derive(Debug, Subcommand)]
pub enum DiscoverCommand {
    /// BLAST-based candidate discovery with trimming, filtering, and identity clustering
    Blast(Box<BlastArgs>),
    /// Detect D genes using an HSMM trained on RSS flanks (V/J masked)
    Hsmm(HsmmArgs),
}

impl DiscoverCommand {
    pub fn run(self) -> Result<()> {
        match self {
            DiscoverCommand::Blast(args) => args.run(),
            DiscoverCommand::Hsmm(args) => args.run(),
        }
    }
}

/// The program that compares the reads with the known alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AlignerChoice {
    /// NCBI blastn, which must be installed
    Blast,
    /// The aligner built into this program. Needs no other software and
    /// compares the whole allele, so differences at its ends are counted
    Builtin,
}

#[derive(Debug, Args)]
pub struct BlastArgs {
    /// Reads of the plate, one row per read: the table written by
    /// `preprocess demultiplex` (columns well, case, name, genomic_sequence)
    #[arg(required_unless_present = "show_presets")]
    input: Option<PathBuf>,
    /// Known alleles (FASTA, names like IGHV1-69*01)
    #[arg(required_unless_present = "show_presets")]
    fasta: Option<PathBuf>,
    /// Where to write the result table (.gz is added)
    #[arg(required_unless_present = "show_presets")]
    output: Option<PathBuf>,
    /// Pseudogenes (FASTA). Reads that resemble one of them more than any
    /// allele are discarded
    #[arg(short = 'p', long = "pseudo", default_value = "")]
    pseudo: String,
    /// Minimum number of reads for a sequence to be reported in a donor.
    /// Both `full_count` and `count` must reach it [default: 5]
    #[arg(short = 'c', long = "minfullcount", value_parser = non_negative_integer, allow_negative_numbers = true)]
    minfullcount: Option<i64>,
    /// Minimum number of reads relative to the best allele of the same gene
    /// in the donor (0-1). Both `full_ratio` and `ratio` must reach it.
    /// Sequencing errors stay far below it; a second allele of the gene is
    /// near 1 [default: 0.1]
    #[arg(short = 'f', long = "minfullratio", value_parser = share, allow_negative_numbers = true)]
    minfullratio: Option<f64>,
    /// Minimum share (0-1) of the database allele that a read must cover to
    /// be assigned to it [default: 0.1]
    #[arg(short = 's', long = "subjectcov", value_parser = share, allow_negative_numbers = true)]
    subjectcov: Option<f64>,
    /// Maximum number of differences from the nearest database allele.
    /// Sequences further away are not reported [default: 20]
    #[arg(short = 'd', long = "maxdist", value_parser = non_negative_integer, allow_negative_numbers = true)]
    maxdist: Option<i64>,
    /// Minimum length of the matching part of a read (the allele plus the
    /// bases recorded around it). Shorter matches are fragments
    /// [default: 290]
    #[arg(short = 'l', long = "length", value_parser = positive_count, allow_negative_numbers = true)]
    length: Option<usize>,
    /// Minimum number of bases between the allele and the end of the read.
    /// Removes alleles cut off by the read end [default: 0]
    #[arg(short = 'e', long = "edge", value_parser = non_negative_integer, allow_negative_numbers = true)]
    edge: Option<i64>,
    /// Settings passed on to blastn. Change only if you know BLAST. Not
    /// allowed with --aligner builtin
    /// [default: "-task megablast -subject_besthit -num_alignments 5 -qcov_hsp_perc 50"]
    #[arg(short = 'a', long = "args", allow_hyphen_values = true)]
    args: Option<String>,
    /// Which program compares the reads with the known alleles. `builtin`
    /// needs no BLAST installation. The presets (-g) apply to both, except
    /// for the settings of blastn itself (--args)
    #[arg(long = "aligner", value_enum, default_value_t = AlignerChoice::Blast)]
    aligner: AlignerChoice,
    /// With --aligner builtin: how near a read must be to an allele (with
    /// its surroundings) to be given to it (0-1). 0.7 allows three
    /// differences per ten bases, so that no read resembling an allele is
    /// left out. Reads further from every allele get no allele. Raise it
    /// (for example to 0.9) to save time on plates with many reads that
    /// belong to no gene of the database [default: 0.7]
    #[arg(long = "min-identity", value_parser = share, allow_negative_numbers = true)]
    min_identity: Option<f64>,
    /// Search again instead of reusing the BLAST results of an earlier run
    #[arg(short = 'o', long = "overwrite")]
    overwrite: bool,
    /// Use the settings tuned for V, D or J genes (see --show-presets). Any
    /// option given explicitly takes precedence over the preset.
    #[arg(short = 'g', long = "gene")]
    gene: Option<Preset>,
    /// Print the V, D and J presets and exit
    #[arg(short = 'G', long = "show-presets")]
    show_presets: bool,
    /// Number of bases recorded before each allele. Alleles are searched
    /// together with the bases around them, which anchors their ends
    /// [default: 20]
    #[arg(long = "forward", value_parser = count, allow_negative_numbers = true)]
    forward: Option<usize>,
    /// Number of bases recorded after each allele [default: 20]
    #[arg(long = "reverse", value_parser = count, allow_negative_numbers = true)]
    reverse: Option<usize>,
    /// How many differences a read may have from a database allele and still
    /// be used to learn the bases around that allele. 0 uses only reads
    /// that contain the allele exactly. Raise it (for example to 3) when the
    /// database comes from another species or lacks most alleles of the
    /// donors.
    #[arg(long = "extension-maxdist", default_value_t = 0, value_parser = count, allow_negative_numbers = true)]
    extension_maxdist: usize,
    /// Do not lend surrounding bases to alleles found in no read. By default
    /// such an allele takes the surroundings of the other alleles of its
    /// gene, so that all alleles of a gene are searched alike.
    #[arg(long = "no-gene-context")]
    no_gene_context: bool,
    /// How well the bases recorded around an allele must match the read
    /// when they are cut off again (0-1). A sequence whose surroundings
    /// match worse on either side is dropped [default: 0.75]
    #[arg(short = 'q', long = "minquality", value_parser = share, allow_negative_numbers = true)]
    minquality: Option<f64>,
    /// Report a sequence that is a part of a known allele as new. Without
    /// this flag it takes the name of the known allele that contains it.
    #[arg(short = 'i', long = "isin", action = ArgAction::SetFalse)]
    isin: bool,
    /// Keep sequences whose surrounding bases could not be cut off (their
    /// aln_qseq is empty and aln_mismatch is -1). For troubleshooting;
    /// --min-corecov and --maxdist cannot be applied to them.
    #[arg(long = "keep-failed")]
    keep_failed: bool,
    /// Minimum length of the found sequence relative to the database allele
    /// (0-1). Removes truncated sequences [default: 0.6]
    #[arg(long = "min-corecov", value_parser = share, allow_negative_numbers = true)]
    min_corecov: Option<f64>,
    /// How many versions of the surrounding bases to report per allele (rows
    /// with the same sequence in different surroundings)
    #[arg(short = 't', long = "top", default_value_t = 1, value_parser = positive_count, allow_negative_numbers = true)]
    top: usize,
    /// Also write every sequence before the thresholds to
    /// `<output>.unfiltered.tsv.gz`. Alleles whose reads are spread over
    /// several surroundings, none passing on its own, are always listed in
    /// `<output>.flank-split.tsv.gz`.
    #[arg(short = 'v', long = "verbose")]
    verbose: bool,
    /// Leave out the evidence columns (db_distance, copies, evidence,
    /// relation, donors, carriers, segregates, usual_parent_ratio). They
    /// describe how much of every reported sequence a donor holds and what
    /// the other donors of the plate say about it. Explained in the user
    /// guide: https://mashu.github.io/immunediscover/evidence/
    #[arg(long = "no-evidence")]
    no_evidence: bool,
    /// Folder for intermediate files. BLAST results are kept there and
    /// reused by later runs; it is safe to delete.
    #[arg(long = "work-dir", default_value = DEFAULT_WORK_DIR)]
    work_dir: String,
}

impl BlastArgs {
    fn run(self) -> Result<()> {
        if self.show_presets {
            print!("{}", describe_presets());
            return Ok(());
        }
        let positional = |value: Option<PathBuf>, name: &str| {
            value.ok_or_else(|| Error::invalid(format!("Missing argument <{name}>")))
        };
        if self.aligner == AlignerChoice::Builtin && self.args.is_some() {
            return Err(Error::invalid(
                "--args sets options of blastn and cannot be combined with --aligner builtin",
            ));
        }
        if self.aligner == AlignerChoice::Blast && self.min_identity.is_some() {
            return Err(Error::invalid(
                "--min-identity is an option of the built-in aligner; add --aligner builtin, or use --args for BLAST",
            ));
        }
        let resolved = resolve(
            self.gene,
            PresetValues {
                forward: self.forward,
                reverse: self.reverse,
                min_full_ratio: self.minfullratio,
                length: self.length,
                max_distance: self.maxdist,
                min_full_count: self.minfullcount,
                edge: self.edge,
                subject_coverage: self.subjectcov,
                min_quality: self.minquality,
                min_core_coverage: self.min_corecov,
            },
        );
        // The settings of blastn belong to BLAST alone: the built-in
        // aligner neither uses nor reports them.
        let aligner = match self.aligner {
            AlignerChoice::Blast => Aligner::Blast {
                args: resolve_blast_args(self.gene, self.args),
            },
            AlignerChoice::Builtin => Aligner::Builtin {
                min_identity: self.min_identity.unwrap_or(DEFAULT_BUILTIN_IDENTITY),
            },
        };
        let params = BlastParams {
            input: positional(self.input, "INPUT")?,
            fasta: positional(self.fasta, "FASTA")?,
            output: positional(self.output, "OUTPUT")?,
            pseudo: (!self.pseudo.is_empty()).then(|| PathBuf::from(&self.pseudo)),
            min_full_count: resolved.min_full_count,
            min_full_ratio: resolved.min_full_ratio,
            subject_coverage: resolved.subject_coverage,
            max_distance: resolved.max_distance,
            min_length: resolved.length,
            edge: resolved.edge,
            aligner,
            overwrite: self.overwrite,
            forward_extension: resolved.forward,
            reverse_extension: resolved.reverse,
            extension_max_distance: self.extension_maxdist,
            gene_context: !self.no_gene_context,
            min_quality: resolved.min_quality,
            name_substrings_as_known: self.isin,
            keep_failed: self.keep_failed,
            min_core_coverage: resolved.min_core_coverage,
            top: self.top,
            verbose: self.verbose,
            evidence: !self.no_evidence,
            work_dir: self.work_dir,
        };
        // Wrong or missing files are reported before anything else is
        // printed.
        params.check_inputs()?;
        info!("Settings in effect:");
        for line in settings_in_effect(&params) {
            info!("  {line}");
        }
        blast::run(&params)
    }
}

/// The settings of a discovery run after presets and defaults, written
/// with the names of the options so that a run can be repeated from its
/// log.
fn settings_in_effect(params: &BlastParams) -> Vec<String> {
    let assignment = match &params.aligner {
        Aligner::Blast { args } => format!("--aligner blast --args \"{args}\""),
        Aligner::Builtin { min_identity } => {
            format!("--aligner builtin --min-identity {min_identity}")
        }
    };
    let mut flags: Vec<&str> = Vec::new();
    if !params.gene_context {
        flags.push("--no-gene-context");
    }
    if !params.name_substrings_as_known {
        flags.push("--isin");
    }
    if params.keep_failed {
        flags.push("--keep-failed");
    }
    if params.overwrite {
        flags.push("--overwrite");
    }
    if params.verbose {
        flags.push("--verbose");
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
                .pseudo
                .as_ref()
                .map_or("none".to_string(), |p| p.display().to_string())
        ),
        assignment,
        format!(
            "--minfullcount {} --minfullratio {} --maxdist {} --length {} --edge {}",
            params.min_full_count,
            params.min_full_ratio,
            params.max_distance,
            params.min_length,
            params.edge
        ),
        format!(
            "--subjectcov {} --min-corecov {} --minquality {} --top {}",
            params.subject_coverage, params.min_core_coverage, params.min_quality, params.top
        ),
        format!(
            "--forward {} --reverse {} --extension-maxdist {}",
            params.forward_extension, params.reverse_extension, params.extension_max_distance
        ),
    ];
    if !flags.is_empty() {
        lines.push(flags.join(" "));
    }
    lines
}

#[derive(Debug, Args)]
pub struct HsmmArgs {
    /// TSV/TSV.GZ demultiplex file with columns well, case, name, genomic_sequence
    tsv: PathBuf,
    /// FASTA file with D alleles (known reference)
    fasta: PathBuf,
    /// TSV.GZ file to save detected D alleles (novel and/or known) with flanks
    output: PathBuf,
    /// Minimum reads of a known D allele relative to the best allele of its
    /// gene in the donor (0-1), for the allele to be used for learning
    #[arg(short = 'r', long = "ratio", default_value_t = 0.2, value_parser = share, allow_negative_numbers = true)]
    ratio: f64,
    /// Minimum reads of a known D allele for it to be used for learning
    #[arg(short = 'c', long = "mincount", default_value_t = 10, value_parser = positive_integer, allow_negative_numbers = true)]
    mincount: i64,
    /// Minimum confidence (0-1) of a detected D gene
    #[arg(long = "min-posterior", default_value_t = 0.7, value_parser = share, allow_negative_numbers = true)]
    min_posterior: f64,
    /// Shortest D gene considered (0 = set automatically)
    #[arg(long = "min-gene-len", default_value_t = 10, value_parser = count, allow_negative_numbers = true)]
    min_gene_len: usize,
    /// Longest D gene considered (0 = set automatically)
    #[arg(long = "max-gene-len", default_value_t = 70, value_parser = count, allow_negative_numbers = true)]
    max_gene_len: usize,
    /// Use only the first N reads (0 = all). For quick tests
    #[arg(short = 'l', long = "limit", default_value_t = 0, value_parser = count, allow_negative_numbers = true)]
    limit: usize,
    /// Minimum reads for a found D sequence to be reported
    #[arg(long = "out-mincount", default_value_t = 10, value_parser = positive_integer, allow_negative_numbers = true)]
    out_mincount: i64,
    /// Minimum reads of a found D sequence relative to the best of its gene
    /// in the donor (0-1), to be reported
    #[arg(long = "out-minratio", default_value_t = 0.2, value_parser = share, allow_negative_numbers = true)]
    out_minratio: f64,
    /// Minimum quality (0-1) of the heptamer before the gene; 0 switches the
    /// check off
    #[arg(long = "min-heptamer-prob-pre", default_value_t = 0.05, value_parser = share, allow_negative_numbers = true)]
    min_heptamer_prob_pre: f64,
    /// Minimum quality (0-1) of the heptamer after the gene; 0 switches the
    /// check off
    #[arg(long = "min-heptamer-prob-post", default_value_t = 0.05, value_parser = share, allow_negative_numbers = true)]
    min_heptamer_prob_post: f64,
}

impl HsmmArgs {
    fn run(self) -> Result<()> {
        hsmm::run(&HsmmParams {
            tsv: self.tsv,
            fasta: self.fasta,
            output: self.output,
            ratio: self.ratio,
            mincount: self.mincount,
            min_posterior: self.min_posterior,
            min_gene_len: self.min_gene_len,
            max_gene_len: self.max_gene_len,
            limit: self.limit,
            out_mincount: self.out_mincount,
            out_minratio: self.out_minratio,
            min_heptamer_prob_pre: self.min_heptamer_prob_pre,
            min_heptamer_prob_post: self.min_heptamer_prob_post,
        })
        .map(|_| ())
    }
}
