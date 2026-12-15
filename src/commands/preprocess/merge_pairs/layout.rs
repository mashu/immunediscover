//! The kind of file the merged reads are written to: FASTQ or FASTA,
//! compressed or not, as the ending of the name of the output asks.

use std::path::Path;

use crate::error::{Error, Result};

/// Whether the merged reads keep their qualities.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layout {
    Fastq,
    Fasta,
}

/// The layout and compression an output name asks for.
pub fn layout_of(output: &Path) -> Result<(Layout, bool)> {
    let name = output
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    let (name, gzip) = match name.strip_suffix(".gz") {
        Some(rest) => (rest.to_string(), true),
        None => (name, false),
    };
    let ending = name.rsplit_once('.').map(|(_, ending)| ending);
    match ending {
        Some("fastq" | "fq") => Ok((Layout::Fastq, gzip)),
        Some("fasta" | "fa" | "fna") => Ok((Layout::Fasta, gzip)),
        _ => Err(Error::Inputs {
            problems: vec![format!(
                "{} (output): the ending of the name decides what is written. Use .fastq to keep the qualities or .fasta for the sequences alone; add .gz for a compressed file (for example merged.fastq.gz)",
                output.display()
            )],
            misplaced: false,
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_ending_of_the_output_decides_the_layout() {
        let layout = |name: &str| layout_of(Path::new(name)).ok();
        assert_eq!(layout("m.fastq"), Some((Layout::Fastq, false)));
        assert_eq!(layout("m.fq.gz"), Some((Layout::Fastq, true)));
        assert_eq!(layout("run1.merged.FASTA"), Some((Layout::Fasta, false)));
        assert_eq!(layout("m.fa.gz"), Some((Layout::Fasta, true)));
        assert_eq!(layout("m.fna"), Some((Layout::Fasta, false)));
        assert_eq!(layout("merged"), None);
        assert_eq!(layout("merged.tsv"), None);
        assert_eq!(layout("merged.gz"), None);
        let message = layout_of(Path::new("merged.txt")).unwrap_err().to_string();
        assert!(
            message.contains(".fastq") && message.contains(".fasta"),
            "{message}"
        );
    }
}
