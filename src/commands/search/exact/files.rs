//! The files of `search exact`: those it reads, checked before any work
//! starts, and the tables it writes beside the result.

use std::path::{Path, PathBuf};

use super::command::ExactParams;
use super::flanks;
use super::signal::SpacerRule;
use crate::error::Result;
use crate::io::inputs::{self, Input};
use crate::io::path::without_gz;
use crate::seq::reads_input;

/// A table that is written beside the result table: `<output>.<what>.tsv`.
pub(super) fn beside(output: &Path, what: &str) -> PathBuf {
    let mut name = without_gz(output).into_os_string();
    name.push(format!(".{what}.tsv"));
    PathBuf::from(name)
}

/// `<output>.border.tsv`: what `--read-border` did, per donor and gene.
pub(super) fn border_path(output: &Path) -> PathBuf {
    beside(output, "border")
}

/// `<output>.spacer.tsv`: what the reads show of the spacers.
pub(super) fn spacer_path(output: &Path) -> PathBuf {
    beside(output, "spacer")
}

/// Run the command.
impl ExactParams {
    /// Check the files of the command line before any work starts.
    pub(super) fn check_inputs(&self) -> Result<()> {
        let mut inputs = vec![
            reads_input(&self.reads),
            Input::fasta(&self.alleles, "known alleles"),
        ];
        let thresholds = [
            (
                &self.allele_thresholds,
                "allele thresholds of --allele-thresholds",
            ),
            (
                &self.gene_thresholds,
                "gene thresholds of --gene-thresholds",
            ),
        ];
        for (path, role) in thresholds {
            if let Some(path) = path {
                inputs.push(
                    Input::table(path, role)
                        .columns(&["name", "ratio"])
                        .may_be_empty(),
                );
            }
        }
        if let Some(path) = &self.compare_fasta {
            inputs.push(Input::fasta(path, "second database of --compare-fasta"));
        }
        inputs::check(&inputs)?;
        inputs::check_output_gz(&self.output, &[&self.reads, &self.alleles])?;
        inputs::check_written(&border_path(&self.output))?;
        if let Some(raw) = &self.search.write_unfiltered {
            inputs::check_output(raw, &[&self.reads, &self.alleles, &self.output])?;
        }
        if let Some(spill) = &self.spill_output {
            // None of the other results, the raw table among them.
            let mut others: Vec<&Path> = vec![&self.reads, &self.alleles, &self.output];
            others.extend(self.search.write_unfiltered.as_deref());
            inputs::check_output_gz(spill, &others)?;
        }
        if self.asks_the_reads_for_spacers() {
            inputs::check_output(
                &spacer_path(&self.output),
                &[&self.reads, &self.alleles, &self.output],
            )?;
        }
        Ok(())
    }

    /// Whether the reads are asked for the spacers of the genes: a part
    /// of the signal that lies behind the spacer is reported, and the
    /// length of the spacer was not given. The evidence is then written
    /// beside the result.
    pub(super) fn asks_the_reads_for_spacers(&self) -> bool {
        let search = &self.search;
        search.spacer_bases == SpacerRule::FromReads
            && !flanks::Layout::of(search.gene, &search.rss_side, search.far_side_bases)
                .sides_by_spacer()
                .is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tables_beside_the_result_are_named_after_it() {
        assert_eq!(
            border_path(Path::new("out/exact.tsv.gz")),
            PathBuf::from("out/exact.tsv.border.tsv")
        );
        assert_eq!(
            spacer_path(Path::new("out/exact.tsv")),
            PathBuf::from("out/exact.tsv.spacer.tsv")
        );
    }
}
