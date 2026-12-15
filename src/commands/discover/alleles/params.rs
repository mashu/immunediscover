//! The parameters of `discover alleles` and the check of its files.

use std::path::PathBuf;

use super::absorb::AbsorbSettings;
use super::assign::blast;
use super::assign::Aligner;
use super::flank_split;
use super::flanks::versions::VersionSettings;
use crate::columns::counts::CountThresholds;
use crate::error::Result;
use crate::io::inputs::{self, Input};
use crate::seq::reads_input;

/// The share of the bases of a flank in which two reads may differ and
/// still show the same version of it, unless told otherwise: three bases
/// in twenty.
pub const DEFAULT_FLANK_VARIATION: f64 = 0.15;

/// The share of the reads of an allele that a further version of its
/// flanks must have, unless told otherwise.
pub const DEFAULT_FLANK_SHARE: f64 = 0.05;

/// Parameters of the `discover alleles` command (after preset resolution).
#[derive(Debug, Clone)]
pub struct AllelesParams {
    pub input: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    /// FASTA of pseudogenes; sequences nearest to one are left out.
    pub pseudogenes: Option<PathBuf>,
    /// Minimum reads and ratios, for a sequence and for its flank versions.
    pub thresholds: CountThresholds,
    pub min_coverage: f64,
    /// Largest number of differences between a sequence and its nearest
    /// allele.
    pub max_distance: i64,
    /// Minimum length of the matched part of a read (allele plus flanks,
    /// before the flanks are cut off).
    pub min_length: usize,
    pub min_edge: i64,
    /// Which program compares the reads with the database (with the
    /// arguments for `blastn`, if it is BLAST).
    pub aligner: Aligner,
    pub ignore_cache: bool,
    /// Bases recorded before and after an allele. With both at 0 the
    /// alleles are searched as they are.
    pub flank_before: usize,
    pub flank_after: usize,
    /// Largest number of differences at which a read that holds no allele
    /// unchanged still counts for the allele nearest to it when the flanks
    /// are learned. `None`: one difference in twenty bases of the allele.
    pub flank_max_distance: Option<usize>,
    /// How the reads of an allele are sorted into versions of its flanks.
    pub flank_versions: VersionSettings,
    /// Give an allele that the reads gave no flanks those of its gene,
    /// or of its nearest relative.
    pub borrowed_flanks: bool,
    pub min_flank_identity: f64,
    /// Keep rows whose flanks could not be cut off; they have no sequence
    /// and are exempt from the filters that need one.
    pub keep_untrimmed: bool,
    pub min_relative_length: f64,
    /// Maximum number of flank versions reported per sequence.
    pub flank_variants: usize,
    pub write_unfiltered: bool,
    /// Add the evidence columns (copies, evidence, donors, ...) to the
    /// output.
    pub evidence: bool,
    /// Count the reads one difference away from a sequence with it
    /// (`--absorb-errors`); `None` leaves the reads as they are grouped.
    pub absorb: Option<AbsorbSettings>,
    pub work_dir: String,
}

/// Run the command.
impl AllelesParams {
    /// Check the files of the command line before any work starts.
    pub fn check_inputs(&self) -> Result<()> {
        let mut inputs = vec![
            reads_input(&self.input),
            Input::fasta(&self.fasta, "known alleles"),
        ];
        if let Some(pseudo) = &self.pseudogenes {
            inputs.push(Input::fasta(pseudo, "pseudogenes"));
        }
        inputs::check(&inputs)?;
        inputs::check_output_gz(&self.output, &[&self.input, &self.fasta])?;
        // The tables that may be written beside the result, by their names.
        for beside in [
            flank_split::sidecar_gz(&self.output, "absorbed"),
            flank_split::flank_split_sidecar(&self.output),
            flank_split::unfiltered_sidecar(&self.output),
        ] {
            inputs::check_written(&beside)?;
        }
        match self.aligner {
            // Before the reads are loaded, not after the first long step.
            Aligner::Blast { .. } => blast::verify_blastn_version(),
            Aligner::Builtin { .. } => Ok(()),
        }
    }
}
