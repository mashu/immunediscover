//! Work-directory layout for caches and intermediate files.

use std::path::{Component, Path, PathBuf};

use md5::{Digest, Md5};

use crate::error::{Error, Result};
use crate::io::lock::{process_named, Lock, Refused};
use crate::io::path::stem_before_first_dot;
use crate::io::record;
use crate::warn;

/// Default work directory, relative to the current directory.
pub const DEFAULT_WORK_DIR: &str = ".immunediscover";

/// Absolute, lexically normalised form of `path` (no symlink resolution).
pub fn absolute(path: &Path) -> Result<PathBuf> {
    let joined = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()?.join(path)
    };
    let mut normalised = PathBuf::new();
    for component in joined.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                normalised.pop();
            }
            other => normalised.push(other),
        }
    }
    Ok(normalised)
}

/// Resolve the `--work-dir` argument; an empty value means the default.
pub fn resolve_work_dir(argument: &str) -> Result<PathBuf> {
    let trimmed = argument.trim();
    if trimmed.is_empty() {
        return absolute(Path::new(DEFAULT_WORK_DIR));
    }
    let expanded = match trimmed.strip_prefix("~/") {
        Some(rest) => match std::env::var_os("HOME") {
            Some(home) => PathBuf::from(home).join(rest),
            None => PathBuf::from(trimmed),
        },
        None => PathBuf::from(trimmed),
    };
    absolute(&expanded)
}

/// Files and directories of one `discover alleles` run.
#[derive(Debug, Clone)]
pub struct WorkLayout {
    pub work_dir: PathBuf,
    /// Directory of this combination of reads, database and pseudogenes.
    /// Every intermediate file lives here, so that runs on other reads or
    /// with another database never touch each other's files.
    pub run_dir: PathBuf,
    pub query_fasta: PathBuf,
    pub hits: PathBuf,
    /// The search database: every allele that is searched, in every
    /// version of its flanks.
    pub database_fasta: PathBuf,
    /// The table of the flanks: one row per sequence of the search
    /// database. Written together with it, under one key.
    pub flanks: PathBuf,
    /// What was said when the flanks were learned, so that it is said
    /// again when they are used again. Written with them, under their key.
    pub notes: PathBuf,
    /// The entries of the database that are pieces of longer entries of
    /// their gene. Written by every run that finds some.
    pub pieces: PathBuf,
}

impl WorkLayout {
    /// Layout for a demultiplexed input table, a database FASTA and an
    /// optional pseudogene FASTA.
    ///
    /// The run directory is keyed by the MD5 of the absolute paths of all
    /// three. The paths only say where the stored files live; whether they
    /// are still valid is decided by their [`Fingerprint`].
    pub fn new(
        work_dir: &Path,
        input_tsv: &Path,
        database_fasta: &Path,
        pseudo_fasta: Option<&Path>,
    ) -> Result<Self> {
        let mut hasher = Md5::new();
        for path in [Some(input_tsv), Some(database_fasta), pseudo_fasta] {
            let text = match path {
                Some(path) => absolute(path)?.to_string_lossy().into_owned(),
                None => String::new(),
            };
            hasher.update((text.len() as u64).to_le_bytes());
            hasher.update(text.as_bytes());
        }
        let tag: String = hasher
            .finalize()
            .iter()
            .take(8)
            .map(|b| format!("{b:02x}"))
            .collect();
        let run_dir = work_dir.join("alleles").join(tag);
        let stem = stem_before_first_dot(database_fasta);
        Ok(WorkLayout {
            work_dir: work_dir.to_path_buf(),
            query_fasta: run_dir.join("query.fasta"),
            hits: run_dir.join("hits.blast.gz"),
            database_fasta: run_dir.join(format!("{stem}-with-flanks.fasta")),
            flanks: run_dir.join(format!("{stem}.flanks.tsv")),
            notes: run_dir.join(format!("{stem}.flanks.said.tsv")),
            pieces: run_dir.join(format!("{stem}.pieces.tsv")),
            run_dir,
        })
    }

    pub fn create_directories(&self) -> Result<()> {
        std::fs::create_dir_all(&self.run_dir).map_err(|e| Error::io(&self.run_dir, e))
    }
}

/// Exclusive use of a run directory, for as long as the value lives.
///
/// Two runs on the same reads and database would write the same files.
/// The second one is refused with a message instead of being left to
/// corrupt the first. The lock is a file that says what it is and holds
/// the process number ([`Lock`]); one left behind by a run that was
/// killed is recognised and replaced.
#[derive(Debug)]
pub struct RunLock {
    _lock: Lock,
}

impl RunLock {
    pub fn acquire(run_dir: &Path) -> Result<Self> {
        let path = run_dir.join("lock");
        match Lock::take(&path) {
            Ok(lock) => Ok(RunLock { _lock: lock }),
            Err(Refused::Held(owner)) => Err(Error::invalid(format!(
                "Another discover alleles run{} is working on the same reads and database \
                 in {}. Wait for it to finish or give this run another --work-dir. \
                 If no such run exists, delete {}.",
                process_named(owner),
                run_dir.display(),
                path.display()
            ))),
            Err(Refused::NoLock) => Err(Error::invalid(format!(
                "{}: a run keeps its lock under this name in the work folder, and what lies there is no lock of immunediscover. Move it away, or give this run another --work-dir",
                path.display()
            ))),
            Err(Refused::Failed(error)) => Err(error),
        }
    }
}

/// Digest of everything a stored file depends on: the build of this
/// program and the inputs and settings the file was made with.
///
/// A stored file is used again only while the key next to it
/// (`<file>.key`) names the digest of the current inputs and settings,
/// and while the file still holds the bytes that were written; otherwise
/// it is made anew. The build is part of every digest because a file is
/// also made by the code that made it: what another version of the
/// program stored is never taken for what this one would store, whichever
/// line of the code changed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fingerprint(String);

/// What can be said of a stored file ([`Fingerprint::state_of`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stored {
    /// There is no such file, or none that was written to its end.
    Missing,
    /// It was made from other inputs, with other settings or by another
    /// build of the program.
    Outdated,
    /// It was made from the current inputs, and no longer holds the bytes
    /// that were written.
    Damaged,
    /// It is what would be made now.
    Current,
}

impl Fingerprint {
    /// Fingerprint of a list of parts (order matters), for this build.
    pub fn of<S: AsRef<str>>(parts: &[S]) -> Self {
        Self::of_build(record::BUILD, parts)
    }

    fn of_build<S: AsRef<str>>(build: &str, parts: &[S]) -> Self {
        let mut hasher = Md5::new();
        for part in std::iter::once(build).chain(parts.iter().map(AsRef::as_ref)) {
            hasher.update((part.len() as u64).to_le_bytes());
            hasher.update(part.as_bytes());
        }
        Fingerprint(
            hasher
                .finalize()
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect(),
        )
    }

    fn key_path(stored: &Path) -> PathBuf {
        let mut name = stored.as_os_str().to_os_string();
        name.push(".key");
        PathBuf::from(name)
    }

    /// Whether `stored` can be used in place of making it from the inputs
    /// of this fingerprint. The file is read through for it.
    pub fn state_of(&self, stored: &Path) -> Result<Stored> {
        let Ok(key) = std::fs::read_to_string(Self::key_path(stored)) else {
            return Ok(Stored::Missing);
        };
        if !stored.is_file() {
            return Ok(Stored::Missing);
        }
        // The digest, and what the file held when it was written.
        let mut lines = key.lines();
        if lines.next() != Some(&self.0) {
            return Ok(Stored::Outdated);
        }
        Ok(match content_of(stored)? {
            held if lines.next() == Some(&held) => Stored::Current,
            _ => Stored::Damaged,
        })
    }

    /// Record that `stored` was made from these inputs, and what it holds.
    pub fn record(&self, stored: &Path) -> Result<()> {
        let path = Self::key_path(stored);
        let key = format!("{}\n{}\n", self.0, content_of(stored)?);
        std::fs::write(&path, key).map_err(|e| Error::io(&path, e))
    }

    /// Take the key of `stored` away, before the file is written anew:
    /// a file that is half written, or written and not yet recorded, is
    /// then never taken for one that is valid.
    pub fn forget(stored: &Path) -> Result<()> {
        let path = Self::key_path(stored);
        match std::fs::remove_file(&path) {
            Ok(()) => Ok(()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
            Err(e) => Err(Error::io(&path, e)),
        }
    }
}

/// Whether all of `files`, written together from the inputs of `key`, can
/// be used again. A file that is no longer what was written is named in a
/// warning: something other than this program changed it, or the disk did.
pub fn all_current(key: &Fingerprint, files: &[&Path]) -> Result<bool> {
    let mut current = true;
    for file in files {
        let state = key.state_of(file)?;
        if state == Stored::Damaged {
            warn!(
                "{} no longer holds what was written to it (cut short or changed since). It is not used and made anew",
                file.display()
            );
        }
        current &= state == Stored::Current;
    }
    Ok(current)
}

/// What a file holds, as a part of a [`Fingerprint`]: its checksum and
/// its size, the same two the record of a result keeps of its inputs.
///
/// Two files are the same input when they hold the same bytes, and only
/// then: neither the name of a file, nor its size, nor the time it was
/// written says what is in it.
pub fn content_of(path: &Path) -> Result<String> {
    let (checksum, bytes) = record::md5_of(path)?;
    Ok(format!("{checksum}|{bytes}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layout(input: &str, database: &str, pseudo: Option<&str>) -> WorkLayout {
        WorkLayout::new(
            Path::new("/w"),
            Path::new(input),
            Path::new(database),
            pseudo.map(Path::new),
        )
        .unwrap()
    }

    #[test]
    fn every_combination_of_reads_database_and_pseudogenes_has_its_own_directory() {
        let v = layout("/data/a/../reads.tsv.gz", "/db/IGHV.v2.fasta", None);
        assert!(v.run_dir.starts_with("/w/alleles"));
        assert_eq!(v.run_dir.file_name().unwrap().len(), 16);
        // Everything derived from the run lives in its directory.
        for file in [&v.hits, &v.query_fasta, &v.flanks, &v.notes, &v.pieces] {
            assert_eq!(file.parent(), Some(v.run_dir.as_path()));
        }
        assert_eq!(v.database_fasta, v.run_dir.join("IGHV-with-flanks.fasta"));
        assert_eq!(v.flanks, v.run_dir.join("IGHV.flanks.tsv"));
        assert_eq!(v.notes, v.run_dir.join("IGHV.flanks.said.tsv"));
        assert_eq!(v.pieces, v.run_dir.join("IGHV.pieces.tsv"));
        // The same files, written differently: the same directory.
        let again = layout("/data/reads.tsv.gz", "/db/x/../IGHV.v2.fasta", None);
        assert_eq!(v.run_dir, again.run_dir);
        // Other database, same-named database elsewhere, other reads,
        // pseudogenes: other directories.
        let others = [
            layout("/data/reads.tsv.gz", "/db/IGHD.fasta", None),
            layout("/data/reads.tsv.gz", "/other/IGHV.v2.fasta", None),
            layout("/data/plate2.tsv.gz", "/db/IGHV.v2.fasta", None),
            layout(
                "/data/reads.tsv.gz",
                "/db/IGHV.v2.fasta",
                Some("/db/pseudo.fasta"),
            ),
        ];
        let mut directories: Vec<&PathBuf> = others.iter().map(|l| &l.run_dir).collect();
        directories.push(&v.run_dir);
        directories.sort();
        directories.dedup();
        assert_eq!(directories.len(), 5);
    }

    #[test]
    fn a_run_directory_is_used_by_one_run_at_a_time() {
        let dir = tempfile::tempdir().unwrap();
        let lock = RunLock::acquire(dir.path()).unwrap();
        let refused = RunLock::acquire(dir.path()).unwrap_err().to_string();
        assert!(
            refused.contains("Another discover alleles run"),
            "{refused}"
        );
        drop(lock);
        assert!(!dir.path().join("lock").exists());
        // A lock left by a process that no longer exists is replaced.
        let first = crate::io::lock::FIRST_LINE;
        std::fs::write(dir.path().join("lock"), format!("{first}\n4294967294\n")).unwrap();
        let _lock = RunLock::acquire(dir.path()).unwrap();
        assert_eq!(
            std::fs::read_to_string(dir.path().join("lock")).unwrap(),
            format!("{first}\n{}\n", crate::platform::process_id())
        );
    }

    #[test]
    fn a_stored_file_is_used_only_for_the_inputs_it_was_made_from() {
        let dir = tempfile::tempdir().unwrap();
        let stored = dir.path().join("hits.blast.gz");
        let key = Fingerprint::of(&["reads|10|1", "db-digest", "-task megablast"]);
        assert_eq!(key.state_of(&stored).unwrap(), Stored::Missing);
        std::fs::write(&stored, b"x").unwrap();
        // A file without a key is not trusted.
        assert_eq!(key.state_of(&stored).unwrap(), Stored::Missing);
        key.record(&stored).unwrap();
        assert_eq!(key.state_of(&stored).unwrap(), Stored::Current);
        let other = Fingerprint::of(&["reads|10|1", "db-digest", "-task blastn"]);
        assert_eq!(other.state_of(&stored).unwrap(), Stored::Outdated);
        // A file whose key was taken away is not trusted any more.
        Fingerprint::forget(&stored).unwrap();
        assert_eq!(key.state_of(&stored).unwrap(), Stored::Missing);
        Fingerprint::forget(&stored).unwrap();
        // Parts are length-prefixed: moving a boundary changes the key.
        assert_ne!(Fingerprint::of(&["ab", "c"]), Fingerprint::of(&["a", "bc"]));
    }

    #[test]
    fn a_stored_file_that_no_longer_holds_what_was_written_is_not_used() {
        let dir = tempfile::tempdir().unwrap();
        let stored = dir.path().join("db.flanks.tsv");
        let beside = dir.path().join("db-with-flanks.fasta");
        let key = Fingerprint::of(&["reads", "alleles"]);
        for file in [&stored, &beside] {
            std::fs::write(file, b"name\tallele\nA*01.f1\tA*01\n").unwrap();
            key.record(file).unwrap();
        }
        assert!(all_current(&key, &[&stored, &beside]).unwrap());
        for bytes in [
            &b"name\tallele\n"[..],
            b"name\tallele\nA*01.f1\tA*02\n",
            b"",
        ] {
            std::fs::write(&stored, bytes).unwrap();
            assert_eq!(key.state_of(&stored).unwrap(), Stored::Damaged);
            assert!(!all_current(&key, &[&stored, &beside]).unwrap());
        }
    }

    #[test]
    fn what_another_build_of_the_program_stored_is_made_anew() {
        let dir = tempfile::tempdir().unwrap();
        let stored = dir.path().join("db.flanks.tsv");
        std::fs::write(&stored, b"x").unwrap();
        let parts = ["reads", "alleles"];
        Fingerprint::of_build("0000000000000000", &parts)
            .record(&stored)
            .unwrap();
        let now = Fingerprint::of(&parts);
        assert_eq!(now.state_of(&stored).unwrap(), Stored::Outdated);
        // A key as earlier versions wrote it: the digest and nothing else.
        std::fs::write(Fingerprint::key_path(&stored), &now.0).unwrap();
        assert_eq!(now.state_of(&stored).unwrap(), Stored::Damaged);
    }

    /// Two files are the same input when they hold the same bytes:
    /// whatever they are called and whenever they were written.
    #[test]
    fn a_file_is_known_by_what_it_holds() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.tsv");
        std::fs::write(&path, b"abc").unwrap();
        // The MD5 of "abc" (RFC 1321, appendix A.5) and its three bytes.
        let abc = "900150983cd24fb0d6963f7d28e17f72|3";
        assert_eq!(content_of(&path).unwrap(), abc);
        // Other bytes of the same number, written at the same time.
        let written = std::fs::metadata(&path).unwrap().modified().unwrap();
        std::fs::write(&path, b"abd").unwrap();
        std::fs::File::options()
            .write(true)
            .open(&path)
            .unwrap()
            .set_modified(written)
            .unwrap();
        assert_eq!(std::fs::metadata(&path).unwrap().len(), 3);
        assert_eq!(
            std::fs::metadata(&path).unwrap().modified().unwrap(),
            written
        );
        assert_ne!(content_of(&path).unwrap(), abc);
        // The same bytes under another name, written later.
        let copy = dir.path().join("copy.tsv");
        std::fs::write(&copy, b"abc").unwrap();
        assert_eq!(content_of(&copy).unwrap(), abc);
        // A file that is not there is an error that names it.
        let missing = content_of(&dir.path().join("none.tsv")).unwrap_err();
        assert!(missing.to_string().contains("none.tsv"), "{missing}");
    }
}
