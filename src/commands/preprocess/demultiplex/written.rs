//! The names of the files a run writes, all made from the name of the
//! output, and the check that none of them is a file the run reads.

use std::path::{Path, PathBuf};

use crate::commands::preprocess::same_file;
use crate::error::{Error, Result};
use crate::io::inputs;
use crate::io::path::always_gz;
use crate::io::tsv::BlockedTable;

/// The files a run writes, all named after the OUTPUT it is given.
///
/// The table of the reads is always compressed, so OUTPUT with and
/// without `.gz` name the same table, and they name the same files
/// beside it: every name here is built from OUTPUT without that ending
/// (`demux.tsv.wells.tsv` for `demux.tsv` and for `demux.tsv.gz`).
/// Nothing else in the command makes up the name of a file it writes
/// next to the output.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Written {
    /// The name of the result: OUTPUT without `.gz`. The record of the
    /// run is named after it (`demux.tsv.run.tsv`) and lists the files
    /// whose names begin with it, all of those named here.
    pub result: PathBuf,
    /// The table of the reads: OUTPUT, ending in `.gz`.
    pub table: PathBuf,
    /// Where the blocks of the table start: the table followed by `.gzi`.
    pub table_index: PathBuf,
    /// `.wells.tsv`: the reads of every well.
    pub wells: PathBuf,
    /// `.reads.tsv`: what became of the reads.
    pub outcomes: PathBuf,
    /// `.array-indices.tsv`: what the detection of the array index found.
    pub array_indices: PathBuf,
    /// `.unassigned.fastq.gz` and `.unassigned.fasta.gz`: the reads
    /// without a pair of indices, with and without qualities.
    unassigned: [PathBuf; 2],
    /// `.split`: the folder of the files of reads per donor (`--split`).
    /// Every result has its own: two results of one plate never write
    /// into one folder.
    pub split: PathBuf,
}

impl Written {
    pub fn of(output: &Path) -> Self {
        let table = always_gz(output);
        let named = match table.extension() {
            Some(ending) if ending == "gz" => table.with_extension(""),
            _ => table.clone(),
        };
        let beside = |ending: &str| {
            let mut name = named.clone().into_os_string();
            name.push(ending);
            PathBuf::from(name)
        };
        Written {
            result: named.clone(),
            table_index: BlockedTable::index_path(&table),
            wells: beside(".wells.tsv"),
            outcomes: beside(".reads.tsv"),
            array_indices: beside(".array-indices.tsv"),
            unassigned: [
                beside(".unassigned.fastq.gz"),
                beside(".unassigned.fasta.gz"),
            ],
            split: beside(".split"),
            table,
        }
    }

    /// Where the reads without a pair of indices are written: as FASTQ,
    /// or as FASTA for reads without qualities.
    pub fn unassigned(&self, with_qualities: bool) -> &Path {
        let [fastq, fasta] = &self.unassigned;
        if with_qualities {
            fastq
        } else {
            fasta
        }
    }

    /// The table of the reads and its index.
    fn of_the_table(&self) -> [&Path; 2] {
        [&self.table, &self.table_index]
    }

    /// The files beside the table. Those an earlier run of this result
    /// wrote and this run does not write again are removed when this run
    /// has ended well, with the rest of that result (`io::record`).
    fn beside_the_table(&self) -> [&Path; 5] {
        let [fastq, fasta] = &self.unassigned;
        [
            &self.wells,
            &self.outcomes,
            &self.array_indices,
            fastq,
            fasta,
        ]
    }

    /// Refuse the names when one of them is a file the run reads, which
    /// would be written over, and note them for the record of the run,
    /// which refuses the log of the run among them ([`inputs::check_written`]).
    pub(super) fn check(&self, inputs: &[&Path]) -> Result<()> {
        let all = self
            .of_the_table()
            .into_iter()
            .chain(self.beside_the_table());
        for path in all {
            inputs::check_written(path)?;
            if inputs.iter().any(|input| same_file(input, path)) {
                return Err(Error::Inputs {
                    problems: vec![format!(
                        "{} (output): the command writes a file of this name, and it is also a file the command reads, which would be lost. Choose another name for OUTPUT",
                        path.display()
                    )],
                    misplaced: false,
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;

    /// `demux.tsv` and `demux.tsv.gz` name one result: one table, and
    /// one set of files beside it.
    #[test]
    fn the_files_of_a_run_are_named_after_the_output_without_gz() {
        let written = Written::of(Path::new("out/demux.tsv"));
        assert_eq!(written, Written::of(Path::new("out/demux.tsv.gz")));
        assert_eq!(written.table, Path::new("out/demux.tsv.gz"));
        assert_eq!(written.table_index, Path::new("out/demux.tsv.gz.gzi"));
        assert_eq!(written.wells, Path::new("out/demux.tsv.wells.tsv"));
        assert_eq!(written.outcomes, Path::new("out/demux.tsv.reads.tsv"));
        assert_eq!(
            written.array_indices,
            Path::new("out/demux.tsv.array-indices.tsv")
        );
        assert_eq!(
            written.unassigned(true),
            Path::new("out/demux.tsv.unassigned.fastq.gz")
        );
        assert_eq!(
            written.unassigned(false),
            Path::new("out/demux.tsv.unassigned.fasta.gz")
        );
        // Seven files, and no name twice. Every name begins with the name
        // of the result, after which the record of the run is named and
        // which it lists the files of.
        assert_eq!(written.result, Path::new("out/demux.tsv"));
        let all: HashSet<&Path> = written
            .of_the_table()
            .into_iter()
            .chain(written.beside_the_table())
            .collect();
        assert_eq!(all.len(), 7);
        assert!(all
            .iter()
            .all(|path| path.to_string_lossy().starts_with("out/demux.tsv.")));
        // The files per donor lie in a folder of the result's own.
        assert_eq!(written.split, Path::new("out/demux.tsv.split"));
        assert_ne!(written.split, Written::of(Path::new("out/other.tsv")).split);
        // A name without an ending, and one that is nothing but `.gz`.
        let plain = Written::of(Path::new("plate"));
        assert_eq!(plain, Written::of(Path::new("plate.gz")));
        assert_eq!(plain.table, Path::new("plate.gz"));
        assert_eq!(plain.wells, Path::new("plate.wells.tsv"));
        let hidden = Written::of(Path::new("out/.gz"));
        assert_eq!(hidden.table, Path::new("out/.gz"));
        assert_ne!(hidden.wells, hidden.table);
    }

    /// A file the run writes that is also a file it reads is refused
    /// before anything is removed or written: the reads without indices
    /// of an earlier run, given again under the same OUTPUT.
    #[test]
    fn a_name_that_is_also_read_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let earlier = dir.path().join("demux.tsv.unassigned.fastq.gz");
        std::fs::write(&earlier, "").unwrap();
        let sheet = dir.path().join("indices.tsv");
        std::fs::write(&sheet, "").unwrap();
        for output in ["demux.tsv", "demux.tsv.gz"] {
            let written = Written::of(&dir.path().join(output));
            let refused = written.check(&[&earlier, &sheet]).unwrap_err().to_string();
            assert!(
                refused.contains("demux.tsv.unassigned.fastq.gz (output): the command writes a file of this name, and it is also a file the command reads"),
                "{refused}"
            );
            assert!(written.check(&[&sheet]).is_ok());
        }
        // The table itself: OUTPUT named without the ending of the reads.
        let reads = dir.path().join("plate.gz");
        std::fs::write(&reads, "").unwrap();
        let refused = Written::of(&dir.path().join("plate"))
            .check(&[&reads, &sheet])
            .unwrap_err()
            .to_string();
        assert!(refused.contains("plate.gz (output)"), "{refused}");
    }
}
