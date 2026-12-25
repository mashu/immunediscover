//! The files of a run: every file that is read is opened here, and
//! every file that is written is begun here, with transparent gzip
//! handling for both.
//!
//! The record of a run ([`super::record`]) lists what the run read and
//! wrote. It knows because the files pass through this module: [`open`]
//! tells it of every file that is opened for reading, [`Output`] of
//! every result that is begun and finished.

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

use super::bgzf::{self, WithoutEnd};
use super::record;
use crate::error::{Error, Result};

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BUFFER: usize = 1 << 16;

/// Open a file the run reads. Every reader of the program opens its
/// file here (or through [`open_maybe_gzip`]), so that the record of the
/// run lists what was read.
pub fn open(path: &Path) -> Result<File> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    record::opened(path, &file)?;
    Ok(file)
}

/// Open `path` for reading, decompressing when the content is gzip
/// (detected from the magic bytes, not the file name).
pub fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    unpacked(open(path)?, path, WithoutEnd::CutOff)
}

/// Open a file of reads of a sequencing run, as [`open_maybe_gzip`]
/// opens a file of this program. Blocked gzip without the block that
/// ends it is read as complete: bcl2fastq writes its files so.
pub fn open_reads(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    unpacked(open(path)?, path, WithoutEnd::Complete)
}

/// Whether a file is blocked gzip that lacks the block at its end, which
/// a file cut off between two blocks lacks as well. `false` for what has
/// no end to look at, such as a pipe, and for what cannot be read.
pub fn lacks_end(path: &Path) -> bool {
    let looked_at = || -> std::io::Result<bool> {
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        if !file.metadata()?.is_file() || length < bgzf::END_LENGTH as u64 {
            return Ok(false);
        }
        let mut bytes = [0u8; bgzf::END_LENGTH];
        file.read_exact(&mut bytes)?;
        if !bgzf::is_bgzf(&bytes) {
            return Ok(false);
        }
        file.seek(SeekFrom::End(-(bgzf::END_LENGTH as i64)))?;
        file.read_exact(&mut bytes)?;
        Ok(!bgzf::has_end(&bytes))
    };
    looked_at().unwrap_or(false)
}

/// Open a file of the work folder for reading, as [`open_maybe_gzip`]
/// opens a file the run reads. What a run keeps in its work folder (a
/// stored search, the flanks it learned) is no input of the run: it is
/// in no record, and whether it is there decides nothing.
pub fn open_work_file(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    unpacked(file, path, WithoutEnd::CutOff)
}

fn unpacked(file: File, path: &Path, without_end: WithoutEnd) -> Result<Box<dyn BufRead + Send>> {
    let mut reader = BufReader::with_capacity(BUFFER, file);
    let start = reader.fill_buf().map_err(|e| Error::io(path, e))?;
    let is_gzip = start.starts_with(&GZIP_MAGIC);
    if bgzf::is_bgzf(start) {
        // Blocks are unpacked on all cores.
        return Ok(Box::new(BufReader::with_capacity(
            BUFFER,
            bgzf::BgzfReader::new(reader, without_end),
        )));
    }
    if is_gzip {
        Ok(Box::new(BufReader::with_capacity(
            BUFFER,
            MultiGzDecoder::new(reader),
        )))
    } else {
        Ok(Box::new(reader))
    }
}

/// Read the whole (possibly gzip-compressed) file as text.
pub fn read_to_string(path: &Path) -> Result<String> {
    let mut text = String::new();
    open_maybe_gzip(path)?
        .read_to_string(&mut text)
        .map_err(|e| Error::io(path, e))?;
    Ok(text)
}

/// A file that is being written. It grows under another name beside its
/// own (the name followed by `.part`): a file that holds part of a
/// result never stands where a result is looked for, and the file of an
/// earlier run stays as it is while the new one is written. An output
/// that is dropped unfinished, as after a failure, removes what it
/// wrote and nothing else.
///
/// What becomes of a finished file depends on what it is to the run,
/// which the constructor says:
///
/// * a result ([`Output::create`]) takes its name when the whole run
///   has succeeded, together with every other result of the run, and
///   is listed in the record of the run ([`record`]). Outside a run
///   (a test, a tool that calls a command) it takes its name at once;
/// * a file of the work folder ([`Output::create_work_file`]) takes its
///   name as soon as it is complete, because the run reads it again,
///   and is in no record.
///
/// What is no ordinary file (a pipe, the screen) has no other name: it
/// is written to as it is, and is in no record either. The same holds
/// for whatever the standard output of the program is connected to,
/// when it is named as a file (`/dev/stdout`): the bytes are added to
/// it, also when it was redirected into a file.
pub struct Output {
    /// The name the command gave the file.
    name: PathBuf,
    /// Where the file lies when it is in place: `name`, or the file a
    /// link of that name leads to.
    path: PathBuf,
    /// Where the bytes go until the file is finished. `None` when they go
    /// to `path` itself: a pipe or a device has no other name.
    part: Option<PathBuf>,
    writer: Option<Writer>,
    role: Role,
}

/// What a file that is written is to the run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Result,
    WorkFile,
}

enum Writer {
    Plain(BufWriter<File>),
    Gzip(GzEncoder<BufWriter<File>>),
}

/// The name under which the file at `path` is written until it is
/// complete.
pub fn part_path(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(".part");
    PathBuf::from(name)
}

/// Whether what is found under a name is written to as it is: what is no
/// ordinary file, and what the program already writes to as its standard
/// output or standard error.
fn written_in_place(found: &std::fs::Metadata) -> bool {
    !found.is_file() || is_standard_stream(found)
}

/// Whether the file is the one the standard output or the standard error
/// of the program is connected to.
#[cfg(unix)]
fn is_standard_stream(found: &std::fs::Metadata) -> bool {
    use std::os::fd::{AsFd, BorrowedFd};
    use std::os::unix::fs::MetadataExt;
    let is = |stream: BorrowedFd<'_>| {
        stream
            .try_clone_to_owned()
            .and_then(|stream| File::from(stream).metadata())
            .is_ok_and(|stream| stream.dev() == found.dev() && stream.ino() == found.ino())
    };
    is(std::io::stdout().as_fd()) || is(std::io::stderr().as_fd())
}

#[cfg(not(unix))]
fn is_standard_stream(_: &std::fs::Metadata) -> bool {
    false
}

impl Output {
    /// Start the result at `path`, gzip-compressed when `gzip` is set.
    pub fn create(path: &Path, gzip: bool) -> Result<Self> {
        Self::start(path, gzip, Role::Result)
    }

    /// Start the file at `path` in the work folder of the run,
    /// gzip-compressed when `gzip` is set.
    pub fn create_work_file(path: &Path, gzip: bool) -> Result<Self> {
        Self::start(path, gzip, Role::WorkFile)
    }

    fn start(name: &Path, gzip: bool, role: Role) -> Result<Self> {
        // What is no ordinary file (a pipe, a terminal) is written to as
        // it is. A link is followed, so that the file it leads to is the
        // one that is replaced.
        let in_place = std::fs::metadata(name).is_ok_and(|found| written_in_place(&found));
        // The record hears of every result before a byte is written: a
        // file the run reads, or its log, is not written over.
        if role == Role::Result && !in_place {
            record::creates(name)?;
        } else {
            record::creates_beside(name)?;
        }
        let path = match std::fs::symlink_metadata(name) {
            Ok(found) if found.file_type().is_symlink() && !in_place => {
                std::fs::canonicalize(name).map_err(|e| Error::io(name, e))?
            }
            _ => name.to_path_buf(),
        };
        let part = (!in_place).then(|| part_path(&path));
        if let Some(part) = &part {
            // What a run that was killed left under this name is written
            // over. A link or a folder is none of that: nothing is
            // written through a link to wherever it leads.
            if std::fs::symlink_metadata(part).is_ok_and(|found| !found.is_file()) {
                return Err(Error::invalid(format!(
                    "{}: until the file {} is complete it is kept under this name, and what lies there is no ordinary file (a folder or a link). Move it away, or choose another name for the result",
                    part.display(),
                    name.display()
                )));
            }
        }
        let file = match &part {
            Some(part) => File::create(part).map_err(|e| Error::io(part, e))?,
            // Added to, never cut: what was written there before stays.
            None => std::fs::OpenOptions::new()
                .append(true)
                .open(&path)
                .map_err(|e| Error::io(&path, e))?,
        };
        let writer = BufWriter::with_capacity(BUFFER, file);
        let writer = if gzip {
            Writer::Gzip(GzEncoder::new(writer, Compression::default()))
        } else {
            Writer::Plain(writer)
        };
        Ok(Output {
            name: name.to_path_buf(),
            path,
            part,
            writer: Some(writer),
            role,
        })
    }

    /// The name the file has when it is in place.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// End the file. A result of a run is handed to the run, which puts
    /// it in place when it ends well; every other file takes its name
    /// now.
    pub fn finish(mut self) -> Result<()> {
        let ended = match self.writer.take() {
            Some(Writer::Plain(mut out)) => out.flush(),
            Some(Writer::Gzip(out)) => out.finish().and_then(|mut out| out.flush()),
            None => Ok(()),
        };
        ended.and_then(|()| self.hand_over()).map_err(|e| {
            self.discard();
            Error::io(&self.path, e)
        })
    }

    /// The finished file: a result of a run is handed to the run, every
    /// other file takes its name now.
    fn hand_over(&self) -> std::io::Result<()> {
        let Some(part) = &self.part else {
            // Written in place: it has its name.
            return Ok(());
        };
        if self.role == Role::Result && record::keeps(&self.name, &self.path, part) {
            return Ok(());
        }
        std::fs::rename(part, &self.path)
    }

    fn discard(&mut self) {
        self.writer = None;
        if let Some(part) = &self.part {
            // Best effort; the failure itself is what is reported.
            let _ = std::fs::remove_file(part);
        }
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        if self.writer.is_some() {
            self.discard();
        }
    }
}

/// An output is written to until it is finished, and finishing takes it
/// away: there is no writing to one that is closed.
fn closed() -> std::io::Error {
    std::io::Error::other("the file is closed already")
}

impl Write for Output {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        match self.writer.as_mut() {
            Some(Writer::Plain(out)) => out.write(bytes),
            Some(Writer::Gzip(out)) => out.write(bytes),
            None => Err(closed()),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self.writer.as_mut() {
            Some(Writer::Plain(out)) => out.flush(),
            Some(Writer::Gzip(out)) => out.flush(),
            None => Err(closed()),
        }
    }
}

/// Start the result at `path`, gzip-compressed when `gzip` is set. It
/// must be ended with [`Output::finish`].
pub fn create(path: &Path, gzip: bool) -> Result<Output> {
    Output::create(path, gzip)
}

/// Start the file at `path` in the work folder of the run
/// ([`Output::create_work_file`]). It must be ended with
/// [`Output::finish`].
pub fn create_work_file(path: &Path, gzip: bool) -> Result<Output> {
    Output::create_work_file(path, gzip)
}

/// Start the result at `path` as blocked gzip ([`bgzf`]). The writer
/// must be finished with [`bgzf::BgzfWriter::finish`], and what that
/// returns with [`Output::finish`].
pub fn create_blocked(path: &Path) -> Result<bgzf::BgzfWriter<Output>> {
    Ok(bgzf::BgzfWriter::new(Output::create(path, false)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// While a file is written, the file of an earlier run stands under
    /// its name, whole. Outside a run the new file takes the name when
    /// it is finished.
    #[test]
    fn a_file_has_its_name_only_when_it_is_finished() {
        let dir = tempfile::tempdir().unwrap();
        for work_file in [false, true] {
            for gzip in [false, true] {
                let path = dir
                    .path()
                    .join(if gzip { "table.tsv.gz" } else { "table.tsv" });
                std::fs::write(&path, "of an earlier run\n").unwrap();
                let mut out = if work_file {
                    create_work_file(&path, gzip).unwrap()
                } else {
                    create(&path, gzip).unwrap()
                };
                out.write_all(b"case\tcount\nD1\t5\n").unwrap();
                assert_eq!(
                    std::fs::read_to_string(&path).unwrap(),
                    "of an earlier run\n"
                );
                assert!(part_path(&path).exists());
                out.finish().unwrap();
                assert!(!part_path(&path).exists());
                assert_eq!(read_to_string(&path).unwrap(), "case\tcount\nD1\t5\n");
                assert_eq!(
                    open_work_file(&path)
                        .unwrap()
                        .lines()
                        .next()
                        .unwrap()
                        .unwrap(),
                    "case\tcount"
                );
            }
        }
    }

    /// An output that is dropped removes what it wrote, and nothing
    /// else: the file of an earlier run stays.
    #[test]
    fn a_file_that_was_not_finished_leaves_nothing_behind() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("table.tsv.gz");
        let mut out = create(&path, true).unwrap();
        out.write_all(b"case\tcount\n").unwrap();
        drop(out);
        assert!(!path.exists());
        assert!(!part_path(&path).exists());

        std::fs::write(&path, "of an earlier run\n").unwrap();
        let mut out = create(&path, true).unwrap();
        out.write_all(b"case\tcount\n").unwrap();
        drop(out);
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "of an earlier run\n"
        );
        assert!(!part_path(&path).exists());
    }

    /// A link is followed: the file it leads to is replaced, and the
    /// link stays a link.
    #[cfg(unix)]
    #[test]
    fn a_result_written_through_a_link_replaces_what_the_link_leads_to() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::create_dir(dir.path().join("elsewhere")).unwrap();
        let target = dir.path().join("elsewhere/table.tsv");
        std::fs::write(&target, "of an earlier run\n").unwrap();
        let link = dir.path().join("table.tsv");
        std::os::unix::fs::symlink(&target, &link).unwrap();
        let mut out = create(&link, false).unwrap();
        out.write_all(b"new\n").unwrap();
        out.finish().unwrap();
        assert!(std::fs::symlink_metadata(&link)
            .unwrap()
            .file_type()
            .is_symlink());
        assert_eq!(std::fs::read_to_string(&target).unwrap(), "new\n");
    }

    #[test]
    fn gzip_that_was_cut_off_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("table.tsv.gz");
        let mut out = create(&path, true).unwrap();
        for row in 0..20_000 {
            writeln!(out, "D{row}\t{}", row * 7919 % 1013).unwrap();
        }
        out.finish().unwrap();
        let whole = std::fs::read(&path).unwrap();
        assert!(read_to_string(&path).is_ok());
        for length in [whole.len() - 1, whole.len() - 8, whole.len() / 2] {
            std::fs::write(&path, &whole[..length]).unwrap();
            assert!(
                read_to_string(&path).is_err(),
                "{length} of {}",
                whole.len()
            );
        }
    }
}
