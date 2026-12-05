//! `analyze` command group.

use std::path::PathBuf;

use clap::{Args, Subcommand};

use super::validators::{positive_count, positive_integer, share};
use crate::commands::analyze::chimera::{self, ChimeraParams};
use crate::commands::analyze::cooccurrence::{self, CooccurrenceParams};
use crate::commands::analyze::genotype::{self, GenotypeParams};
use crate::commands::analyze::haplotypes::{self, HaplotypesParams};
use crate::error::Result;

#[derive(Debug, Subcommand)]
pub enum AnalyzeCommand {
    /// Tell which sequences are chimeras made while the DNA was amplified
    ///
    /// A chimera starts like one sequence of a donor and ends like
    /// another: a copy of the first that was finished on the second. It
    /// is made in the well, from two sequences that are there with more
    /// reads, and it has few reads beside them. Every sequence of the
    /// table gets one answer, yes, no or unclear, with the two sequences,
    /// the numbers behind the answer and a sentence that says why.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover analyze chimera novel.tsv.gz judged.tsv

Guide: https://mashu.github.io/immunediscover/commands/#analyze-chimera"
    )]
    Chimera(ChimeraArgs),
    /// Find alleles that are carried together across donors
    ///
    /// For every pair of alleles: whether they occur in the same donors
    /// more often than by chance. Alleles of which every two go together
    /// are put in a group, with one allele of a gene: a candidate for a
    /// stretch of chromosome that is inherited in one piece. The table of
    /// pairs names the group of every pair; --groups-output writes the
    /// alleles of every group.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover analyze cooccurrence exact.tsv.gz pairs.tsv

Guide: https://mashu.github.io/immunediscover/commands/#analyze-cooccurrence"
    )]
    Cooccurrence(CooccurrenceArgs),
    /// Genotype every donor: homozygous or heterozygous per gene
    ///
    /// Decides per donor and gene whether the donor carries one allele or
    /// two, from a table of alleles with read counts (normally the result
    /// of `search exact`).
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Example:
  immunediscover analyze genotype exact.tsv.gz genotypes.tsv

Guide: https://mashu.github.io/immunediscover/commands/#analyze-genotype"
    )]
    Genotype(GenotypeArgs),
    /// Haplotypes of stretches of neighbouring genes
    ///
    /// Works out which alleles of neighbouring genes lie on one
    /// chromosome, from the alleles every donor carries. The genes of a
    /// locus are cut into stretches over which the chromosomes of the
    /// cohort come in a few versions, and every such version, a
    /// haplotype, is written with the number of chromosomes that carry
    /// it.
    #[command(
        next_line_help = true,
        verbatim_doc_comment,
        after_help = "\
Examples:
  immunediscover analyze haplotypes alleles.tsv.gz haplotypes.tsv
  With the two haplotypes of every donor:
    immunediscover analyze haplotypes alleles.tsv.gz haplotypes.tsv \\
        --donors-output donors.tsv

Guide: https://mashu.github.io/immunediscover/commands/#analyze-haplotypes"
    )]
    Haplotypes(HaplotypesArgs),
}

impl AnalyzeCommand {
    pub fn run(self) -> Result<()> {
        match self {
            AnalyzeCommand::Chimera(args) => args.run(),
            AnalyzeCommand::Cooccurrence(args) => args.run(),
            AnalyzeCommand::Genotype(args) => args.run(),
            AnalyzeCommand::Haplotypes(args) => args.run(),
        }
    }
}

#[derive(Debug, Args)]
pub struct ChimeraArgs {
    /// Table of the sequences found per donor: the result of
    /// `discover alleles` (columns case, allele_name, sequence and count)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the table with the answer for every sequence
    /// (gzipped, `.gz` is added)
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Bases the two sequences must have in common where they are
    /// joined. Copying changes from one fragment to another only where
    /// the two are alike, so a join without such a stretch is none
    #[arg(verbatim_doc_comment, long = "min-overlap", value_name = "BASES", default_value_t = 10, value_parser = positive_count)]
    min_overlap: usize,
    /// The most reads a chimera has beside the rarer of its two
    /// sequences (0-1). A sequence with up to this share is a chimera,
    /// one with twice the share or more is none, one between is unclear
    #[arg(verbatim_doc_comment, long = "max-parent-ratio", value_name = "SHARE", default_value_t = 0.25, value_parser = share, allow_negative_numbers = true)]
    max_parent_ratio: f64,
    /// The least probability, from the bases alone, that a chimera has
    /// of being one (0-1). The model of CHMMera weighs a join of two
    /// sequences of the donor against copying errors in one of them. A
    /// sequence below this that is otherwise like a chimera is unclear
    #[arg(verbatim_doc_comment, long = "min-probability", value_name = "PROBABILITY", default_value_t = 0.5, value_parser = share, allow_negative_numbers = true)]
    min_probability: f64,
    /// Measure how often a base is copied wrong on this plate, and use
    /// that rate in the model instead of the rates of CHMMera. CHMMera
    /// estimates a rate from each sequence, with settings made for
    /// sequences of B cells, which carry mutations of their own. Here the
    /// rate is measured once, on the sequences of the table that differ
    /// at one base from a sequence with more reads in the same donor.
    /// The rarer a wrong base is, the more a single base of another
    /// sequence speaks for a chimera
    #[arg(verbatim_doc_comment, long = "error-rate-from-plate")]
    error_rate_from_plate: bool,
    /// The index sheet of the plate (the one the reads were split with).
    /// With it the table also says, of every row, whether its reads could
    /// have come from another well: one that has at least ten times the
    /// reads of that sequence and shares an index with the well of the
    /// row, or lies beside it on the plate
    #[arg(verbatim_doc_comment, long = "indices", value_name = "TABLE")]
    indices: Option<PathBuf>,
}

impl ChimeraArgs {
    fn run(self) -> Result<()> {
        chimera::run(&ChimeraParams {
            input: self.input,
            output: self.output,
            min_overlap: self.min_overlap,
            max_parent_ratio: self.max_parent_ratio,
            min_probability: self.min_probability,
            error_rate_from_plate: self.error_rate_from_plate,
            indices: self.indices,
        })
    }
}

#[derive(Debug, Args)]
pub struct CooccurrenceArgs {
    /// Table of the alleles found per donor, for example the result of
    /// `search exact` or `discover alleles` (columns case and allele_name,
    /// or name them below)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the pairs of alleles, one row per pair that shares
    /// a donor
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Column with the donor
    #[arg(
        verbatim_doc_comment,
        long = "case-column",
        value_name = "COLUMN",
        default_value = "case"
    )]
    case_column: String,
    /// Column with the allele name
    #[arg(
        verbatim_doc_comment,
        long = "allele-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    allele_column: String,
    /// Alleles found in fewer donors are left out
    #[arg(verbatim_doc_comment, short = 'm', long = "min-donors", value_name = "DONORS", default_value_t = 2, value_parser = positive_count, allow_negative_numbers = true)]
    min_donors: usize,
    /// Smallest correlation between two alleles over the donors (`phi`
    /// of the pair, 0-1) for them to be in a group together. Every two
    /// alleles of a group reach it
    #[arg(verbatim_doc_comment, long = "min-phi", value_name = "PHI", default_value_t = 0.5, value_parser = share, allow_negative_numbers = true)]
    min_phi: f64,
    /// Largest q-value of a pair (0-1) for its two alleles to be in a
    /// group together: with 0.05, pairs that chance explains are left
    /// out. The default, 1, leaves no pair out
    #[arg(verbatim_doc_comment, long = "max-q-value", value_name = "Q", default_value_t = 1.0, value_parser = share, allow_negative_numbers = true)]
    max_q_value: f64,
    /// Print the pairs of alleles that go together at least as strongly
    /// as --min-phi (the first 20, and how many there are)
    #[arg(verbatim_doc_comment, long = "show-pairs")]
    show_pairs: bool,
    /// Smallest group of alleles reported
    #[arg(verbatim_doc_comment, long = "min-group-size", value_name = "ALLELES", default_value_t = 3, value_parser = positive_count, allow_negative_numbers = true)]
    min_group_size: usize,
    /// Also write the alleles of every group, with the donors that carry
    /// them, to this file
    #[arg(verbatim_doc_comment, long = "groups-output", value_name = "FILE")]
    groups_output: Option<PathBuf>,
}

impl CooccurrenceArgs {
    fn run(self) -> Result<()> {
        cooccurrence::run(&CooccurrenceParams {
            input: self.input,
            output: self.output,
            case_column: self.case_column,
            allele_column: self.allele_column,
            min_donors: self.min_donors,
            min_phi: self.min_phi,
            max_q_value: self.max_q_value,
            debug_triangles: self.show_pairs,
            min_group_size: self.min_group_size,
            groups: self.groups_output,
        })
    }
}

#[derive(Debug, Args)]
pub struct GenotypeArgs {
    /// Table of the alleles found per donor: the result of `search exact`
    /// (columns case, allele_name, gene and count)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the genotypes, one row per donor and gene
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Column with the donor
    #[arg(
        verbatim_doc_comment,
        long = "case-column",
        value_name = "COLUMN",
        default_value = "case"
    )]
    case_column: String,
    /// Column with the allele name
    #[arg(
        verbatim_doc_comment,
        long = "allele-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    allele_column: String,
    /// Column with the gene name, by which alleles are grouped
    #[arg(
        verbatim_doc_comment,
        long = "gene-column",
        value_name = "COLUMN",
        default_value = "gene"
    )]
    gene_column: String,
    /// Minimum reads for an allele to be considered
    #[arg(verbatim_doc_comment, short = 'c', long = "min-count", value_name = "N", default_value_t = 5, value_parser = positive_integer, allow_negative_numbers = true)]
    min_count: i64,
    /// Minimum reads of the second allele relative to the first for a donor
    /// to be called heterozygous (0-1)
    #[arg(verbatim_doc_comment, short = 'r', long = "min-ratio", value_name = "SHARE", default_value_t = 0.1, value_parser = share, allow_negative_numbers = true)]
    min_ratio: f64,
    /// New alleles (FASTA); alleles named in it are marked in the result
    #[arg(
        verbatim_doc_comment,
        short = 'f',
        long = "novel-fasta",
        value_name = "FASTA"
    )]
    novel_fasta: Option<PathBuf>,
}

impl GenotypeArgs {
    fn run(self) -> Result<()> {
        genotype::run(&GenotypeParams {
            input: self.input,
            output: self.output,
            case_column: self.case_column,
            allele_column: self.allele_column,
            gene_column: self.gene_column,
            mincount: self.min_count,
            min_ratio: self.min_ratio,
            novel_fasta: self.novel_fasta,
        })
    }
}

#[derive(Debug, Args)]
pub struct HaplotypesArgs {
    /// Table with one row per donor and allele (for example the result
    /// of `discover alleles` or `search exact`)
    #[arg(verbatim_doc_comment, value_name = "TABLE")]
    input: PathBuf,
    /// Where to write the haplotypes: one row per haplotype and gene
    #[arg(verbatim_doc_comment, value_name = "OUTPUT")]
    output: PathBuf,
    /// Column with the donor
    #[arg(
        verbatim_doc_comment,
        long = "case-column",
        value_name = "COLUMN",
        default_value = "case"
    )]
    case_column: String,
    /// Column with the allele name. The gene of an allele is its name up
    /// to the `*`
    #[arg(
        verbatim_doc_comment,
        long = "allele-column",
        value_name = "COLUMN",
        default_value = "allele_name"
    )]
    allele_column: String,
    /// File with the genes in their order along the chromosome, one per
    /// line, for a species or a locus whose gene names do not tell it.
    /// Without it the order is read from the names
    #[arg(verbatim_doc_comment, long = "gene-order", value_name = "FILE")]
    gene_order: Option<PathBuf>,
    /// A haplotype is common when at least this many chromosomes of the
    /// cohort carry it
    #[arg(verbatim_doc_comment, long = "min-chromosomes", value_name = "N", default_value_t = 4, value_parser = positive_count, allow_negative_numbers = true)]
    min_chromosomes: usize,
    /// The chance that an allele a donor carries is not seen (0-1). With
    /// 0, every allele that is not seen is taken not to be there
    #[arg(verbatim_doc_comment, long = "missed", value_name = "SHARE", default_value_t = 0.03, value_parser = share, allow_negative_numbers = true)]
    missed: f64,
    /// Also write the two most likely haplotypes of every donor in every
    /// stretch to this file
    #[arg(verbatim_doc_comment, long = "donors-output", value_name = "FILE")]
    donors_output: Option<PathBuf>,
}

impl HaplotypesArgs {
    fn run(self) -> Result<()> {
        haplotypes::run(&HaplotypesParams {
            input: self.input,
            output: self.output,
            donors: self.donors_output,
            case_column: self.case_column,
            allele_column: self.allele_column,
            gene_order: self.gene_order,
            settings: haplotypes::Settings {
                missed: self.missed,
                min_chromosomes: self.min_chromosomes as f64,
            },
        })
    }
}
