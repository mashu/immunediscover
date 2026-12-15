//! Where the KI check finds its inputs.
//!
//! The check folder (`ImmuneDiscover-IGH-2026-Check`) holds, under `data`,
//! the reads of the plates, the alleles of the cohort and, per gene
//! segment, a FASTA with the database alleles and the held-out `_S`
//! alleles together. The check splits that FASTA into `origin` (what
//! discovery is given) and `target` (what it has to find).

use std::path::{Path, PathBuf};

use super::allele_recovery::{split_fasta_by_s_suffix, GeneKind};
use crate::error::{Error, Result};

/// Environment variable naming the check folder when none is given.
pub const ROOT_VARIABLE: &str = "KI_CHECK_ROOT";

/// The inputs of one gene segment.
#[derive(Debug, Clone)]
pub struct Inputs {
    pub kind: GeneKind,
    /// Demultiplexed reads of the plates.
    pub reads: PathBuf,
    /// Database and held-out alleles together.
    pub combined_fasta: PathBuf,
    /// The database given to discovery.
    pub origin_fasta: PathBuf,
    /// The held-out alleles.
    pub target_fasta: PathBuf,
}

/// The check folder.
#[derive(Debug, Clone)]
pub struct Layout {
    root: PathBuf,
}

impl Layout {
    /// The check folder given on the command line or, without one, named
    /// by [`ROOT_VARIABLE`].
    pub fn locate(argument: Option<&Path>) -> Result<Layout> {
        let from_environment = std::env::var_os(ROOT_VARIABLE)
            .filter(|value| !value.is_empty())
            .map(PathBuf::from);
        let Some(given) = argument.map(Path::to_path_buf).or(from_environment) else {
            return Err(Error::invalid(format!(
                "Which folder holds the KI data? Give the folder ImmuneDiscover-IGH-2026-Check \
                 as the argument, or name it once in the environment: export {ROOT_VARIABLE}=/path/to/ImmuneDiscover-IGH-2026-Check"
            )));
        };
        if !given.is_dir() {
            return Err(Error::invalid(format!(
                "{} is not a folder. The KI check needs the folder ImmuneDiscover-IGH-2026-Check \
                 (as the argument, or in {ROOT_VARIABLE}).",
                given.display()
            )));
        }
        let root = given.canonicalize().map_err(|e| Error::io(&given, e))?;
        Ok(Layout { root })
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    /// The alleles of the cohort (`db_name`, `cohort`).
    pub fn alleles_table(&self) -> PathBuf {
        self.root.join("data/db/alleles.tsv")
    }

    /// Where results go when no other folder is asked for.
    pub fn default_results(&self) -> PathBuf {
        self.root.join("analysis_results_rs")
    }

    pub fn inputs(&self, kind: GeneKind) -> Inputs {
        let (reads, fasta) = match kind {
            GeneKind::V => (
                "KI_IMD_IGHV_old38-42.demultiplexed.combined.tsv.gz",
                "KI+1KGP-IGHV-SHORT.fasta",
            ),
            GeneKind::D => (
                "KI_IMD_IGHDJ_old38-42.demultiplexed.combined.tsv.gz",
                "KI+1KGP-IGHD-SHORT.fasta",
            ),
            GeneKind::J => (
                "KI_IMD_IGHDJ_old38-42.demultiplexed.combined.tsv.gz",
                "KI+1KGP-IGHJ-SHORT.fasta",
            ),
        };
        let db = self.root.join("data/db");
        Inputs {
            kind,
            reads: self.root.join("data/KI").join(reads),
            combined_fasta: db.join(fasta),
            origin_fasta: db.join("origin").join(fasta),
            target_fasta: db.join("target").join(fasta),
        }
    }

    /// The files the check of these segments needs and that are not there,
    /// each once, in the order they are looked for.
    pub fn missing(&self, kinds: &[GeneKind]) -> Vec<PathBuf> {
        let mut missing: Vec<PathBuf> = Vec::new();
        let mut need = |path: PathBuf| {
            if !path.is_file() && !missing.contains(&path) {
                missing.push(path);
            }
        };
        need(self.alleles_table());
        for &kind in kinds {
            let inputs = self.inputs(kind);
            need(inputs.reads.clone());
            // The split FASTAs are made from the combined one.
            if !inputs.is_split() {
                need(inputs.combined_fasta);
            }
        }
        missing
    }

    /// Fail with every missing file named at once.
    pub fn require(&self, kinds: &[GeneKind]) -> Result<()> {
        let missing = self.missing(kinds);
        if missing.is_empty() {
            return Ok(());
        }
        let mut message = format!(
            "The KI check needs {} that {} not in {}:",
            if missing.len() == 1 {
                "a file"
            } else {
                "files"
            },
            if missing.len() == 1 { "is" } else { "are" },
            self.root.display()
        );
        for path in &missing {
            let shown = path.strip_prefix(&self.root).unwrap_or(path);
            message.push_str(&format!("\n  {}", shown.display()));
        }
        message.push_str("\nIs this the folder ImmuneDiscover-IGH-2026-Check?");
        Err(Error::invalid(message))
    }

    /// The inputs of a segment, with the combined FASTA split into the
    /// database and the held-out alleles when that has not been done yet.
    pub fn prepare(&self, kind: GeneKind) -> Result<Inputs> {
        let inputs = self.inputs(kind);
        if !inputs.is_split() {
            for path in [&inputs.origin_fasta, &inputs.target_fasta] {
                if let Some(parent) = path.parent() {
                    std::fs::create_dir_all(parent).map_err(|e| Error::io(parent, e))?;
                }
            }
            let (origin, target) = split_fasta_by_s_suffix(
                &inputs.combined_fasta,
                &inputs.origin_fasta,
                &inputs.target_fasta,
            )?;
            crate::logging::streams::say(&format!(
                "{}: {origin} database alleles, {target} held-out alleles (split from {})",
                kind.as_str(),
                inputs.combined_fasta.display()
            ));
        }
        Ok(inputs)
    }
}

impl Inputs {
    fn is_split(&self) -> bool {
        self.origin_fasta.is_file() && self.target_fasta.is_file()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn folder() -> (tempfile::TempDir, Layout) {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::locate(Some(dir.path())).unwrap();
        (dir, layout)
    }

    fn put(layout: &Layout, path: &Path, text: &str) {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, text).unwrap();
        assert!(path.starts_with(layout.root()));
    }

    #[test]
    fn every_missing_file_is_named_at_once() {
        let (_dir, layout) = folder();
        let error = layout
            .require(&[GeneKind::V, GeneKind::D, GeneKind::J])
            .unwrap_err()
            .to_string();
        for name in [
            "data/db/alleles.tsv",
            "data/KI/KI_IMD_IGHV_old38-42.demultiplexed.combined.tsv.gz",
            "data/db/KI+1KGP-IGHV-SHORT.fasta",
            "data/db/KI+1KGP-IGHD-SHORT.fasta",
            "data/db/KI+1KGP-IGHJ-SHORT.fasta",
        ] {
            assert!(error.contains(name), "{name} in:\n{error}");
        }
        // D and J share their reads: named once.
        assert_eq!(error.matches("IGHDJ_old38-42").count(), 1, "{error}");
    }

    #[test]
    fn only_the_segments_asked_for_are_needed() {
        let (_dir, layout) = folder();
        let v = layout.inputs(GeneKind::V);
        put(&layout, &layout.alleles_table(), "db_name\tcohort\n");
        put(&layout, &v.reads, "");
        put(
            &layout,
            &v.combined_fasta,
            ">IGHV1-1*01\nACGT\n>IGHV1-1*01_S1234\nACGA\n",
        );
        layout.require(&[GeneKind::V]).unwrap();
        assert!(layout.require(&[GeneKind::V, GeneKind::J]).is_err());

        // The combined FASTA is split once; after that it is not needed.
        let prepared = layout.prepare(GeneKind::V).unwrap();
        let origin = std::fs::read_to_string(&prepared.origin_fasta).unwrap();
        let target = std::fs::read_to_string(&prepared.target_fasta).unwrap();
        assert!(origin.contains("IGHV1-1*01") && !origin.contains("_S1234"));
        assert!(target.contains("IGHV1-1*01_S1234"));
        std::fs::remove_file(&v.combined_fasta).unwrap();
        layout.require(&[GeneKind::V]).unwrap();
    }

    #[test]
    fn a_folder_has_to_be_named_and_to_exist() {
        let error = Layout::locate(Some(Path::new("/no/such/folder")))
            .unwrap_err()
            .to_string();
        assert!(error.contains("/no/such/folder is not a folder"), "{error}");
    }
}
