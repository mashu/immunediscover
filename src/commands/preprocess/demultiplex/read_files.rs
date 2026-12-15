//! The reads written beside the table: those without a pair of indices,
//! and with `--split` the reads of every donor in a file of its own.

use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::io::fastq::FastqRecord;
use crate::io::reads::write_read;
use crate::io::{compress, record};

use super::written::Written;

/// Write a read as it was read, in the layout of its file.
fn write_record(
    out: &mut compress::Output,
    path: &Path,
    record: &FastqRecord,
    with_qualities: bool,
) -> Result<()> {
    write_read(
        out,
        &record.description,
        record.sequence.as_bytes(),
        with_qualities.then_some(record.quality.as_bytes()),
    )
    .map_err(|e| Error::io(path, e))
}

/// Writer of the reads without a pair of indices; the file is only made
/// when there is such a read.
pub(super) struct UnassignedWriter {
    path: PathBuf,
    with_qualities: bool,
    writer: Option<compress::Output>,
}

impl UnassignedWriter {
    fn new(written: &Written, with_qualities: bool) -> Self {
        UnassignedWriter {
            path: written.unassigned(with_qualities).to_path_buf(),
            with_qualities,
            writer: None,
        }
    }

    pub(super) fn write(&mut self, record: &FastqRecord) -> Result<()> {
        let writer = match &mut self.writer {
            Some(writer) => writer,
            empty => empty.insert(compress::create(&self.path, true)?),
        };
        write_record(writer, &self.path, record, self.with_qualities)
    }

    fn finish(self) -> Result<()> {
        match self.writer {
            Some(writer) => writer.finish(),
            None => Ok(()),
        }
    }
}

/// Lazily opened per-donor writers of reads, in the layout of the input:
/// FASTQ, or FASTA when the reads have no qualities.
pub(super) struct SplitWriters {
    directory: PathBuf,
    with_qualities: bool,
    writers: HashMap<String, (PathBuf, compress::Output)>,
}

/// The folder of the files per donor: the name of the first file of reads
/// followed by `_split`.
pub fn split_folder(reads: &Path) -> PathBuf {
    let mut directory = reads.as_os_str().to_os_string();
    directory.push("_split");
    PathBuf::from(directory)
}

/// The endings of the files per donor: with and without qualities.
const SPLIT_ENDINGS: [&str; 2] = ["fastq", "fasta"];

/// The file of the reads of the donor `case` in the folder `directory`.
pub(super) fn split_file(directory: &Path, case: &str, with_qualities: bool) -> PathBuf {
    let [fastq, fasta] = SPLIT_ENDINGS;
    let ending = if with_qualities { fastq } else { fasta };
    directory.join(format!("{case}.{ending}"))
}

/// Why the name of a donor cannot be the name of a file, if it cannot.
pub(super) fn not_a_file_name(case: &str) -> Option<&'static str> {
    if case == "." || case == ".." {
        Some("it is the name of a folder")
    } else if case.contains(['/', '\\']) {
        Some("it holds a slash")
    } else if case.contains('\0') {
        Some("it holds a character that no file name can hold")
    } else {
        None
    }
}

impl SplitWriters {
    /// The files per donor that an earlier run of this result wrote, and
    /// this run does not write again (with another index sheet they are
    /// of other donors), are removed when this run has ended well: the
    /// record of that run lists them (`io::record`). No other file of
    /// the folder is touched.
    fn new(reads: &Path, with_qualities: bool) -> Self {
        SplitWriters {
            directory: split_folder(reads),
            with_qualities,
            writers: HashMap::new(),
        }
    }

    pub(super) fn write(&mut self, case: &str, record: &FastqRecord) -> Result<()> {
        let (path, writer) = match self.writers.entry(case.to_string()) {
            Entry::Occupied(open) => open.into_mut(),
            Entry::Vacant(new) => {
                record::makes_folder(&self.directory)?;
                let path = split_file(&self.directory, case, self.with_qualities);
                let writer = compress::create(&path, false)?;
                new.insert((path, writer))
            }
        };
        write_record(writer, path, record, self.with_qualities)
    }

    fn finish(self) -> Result<()> {
        self.writers
            .into_values()
            .try_for_each(|(_, writer)| writer.finish())
    }
}

/// Where reads are written beside the table: those without a pair of
/// indices, and, when asked for, the reads of every donor. One set for
/// all files of reads of a run.
pub(super) struct ReadFiles {
    pub(super) unassigned: Option<UnassignedWriter>,
    pub(super) split: Option<SplitWriters>,
}

impl ReadFiles {
    /// `reads` is the first file of reads: the files per donor are
    /// written next to it, and `with_qualities` says whether its reads
    /// have qualities. What an earlier run of this result wrote to these
    /// places stays until this run has ended well; then the files this
    /// run did not write again are removed with the rest of that result
    /// (`io::record`).
    pub(super) fn new(
        reads: &Path,
        with_qualities: bool,
        split: bool,
        save_unassigned: bool,
        written: &Written,
    ) -> Self {
        ReadFiles {
            unassigned: save_unassigned.then(|| UnassignedWriter::new(written, with_qualities)),
            split: split.then(|| SplitWriters::new(reads, with_qualities)),
        }
    }

    pub(super) fn finish(self) -> Result<()> {
        if let Some(writers) = self.split {
            writers.finish()?;
        }
        if let Some(unassigned) = self.unassigned {
            unassigned.finish()?;
        }
        Ok(())
    }
}
