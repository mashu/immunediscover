//! Transparent gzip handling for readers and writers.

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

use super::bgzf;
use crate::error::{Error, Result};

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BUFFER: usize = 1 << 16;

/// Open `path` for reading, decompressing when the content is gzip
/// (detected from the magic bytes, not the file name).
pub fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    let mut reader = BufReader::with_capacity(BUFFER, file);
    let start = reader.fill_buf().map_err(|e| Error::io(path, e))?;
    let is_gzip = start.starts_with(&GZIP_MAGIC);
    if bgzf::is_bgzf(start) {
        // Blocks are unpacked on all cores.
        return Ok(Box::new(BufReader::with_capacity(
            BUFFER,
            bgzf::BgzfReader::new(reader),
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
/// own (the name followed by `.part`) and takes its own name in
/// [`Output::finish`]: a file that holds part of a result never stands
/// where a result is looked for. A file of an earlier run is removed when
/// the new one is started, and an output that is dropped unfinished, as
/// after a failure, leaves nothing behind: what stands under the name of
/// a result is the complete result of the run that was asked for last.
pub struct Output {
    path: PathBuf,
    /// Where the bytes go until the file is finished. `None` when they go
    /// to `path` itself: a pipe or a device has no other name.
    part: Option<PathBuf>,
    writer: Option<Writer>,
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

impl Output {
    /// Start the file at `path`, gzip-compressed when `gzip` is set.
    pub fn create(path: &Path, gzip: bool) -> Result<Self> {
        // The log of the run is no place for a result: the log would be
        // lost under it.
        super::record::not_the_log(path)?;
        // What is no ordinary file (a pipe, a terminal) is written to as
        // it is. A link is followed, so that the file it leads to is the
        // one that is replaced.
        let in_place = std::fs::metadata(path).is_ok_and(|found| !found.is_file());
        let path = match std::fs::symlink_metadata(path) {
            Ok(found) if found.file_type().is_symlink() && !in_place => {
                std::fs::canonicalize(path).map_err(|e| Error::io(path, e))?
            }
            _ => path.to_path_buf(),
        };
        let part = (!in_place).then(|| part_path(&path));
        if part.is_some() {
            match std::fs::remove_file(&path) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                    return Err(Error::io(&path, e))
                }
                _ => {}
            }
        }
        let written = part.as_deref().unwrap_or(&path);
        let file = File::create(written).map_err(|e| Error::io(written, e))?;
        let writer = BufWriter::with_capacity(BUFFER, file);
        let writer = if gzip {
            Writer::Gzip(GzEncoder::new(writer, Compression::default()))
        } else {
            Writer::Plain(writer)
        };
        Ok(Output {
            path,
            part,
            writer: Some(writer),
        })
    }

    /// The name the file has when it is finished.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// End the file and give it its name.
    pub fn finish(mut self) -> Result<()> {
        let writer = self.writer.take().expect("an output is finished once");
        let ended = match writer {
            Writer::Plain(mut out) => out.flush(),
            Writer::Gzip(out) => out.finish().and_then(|mut out| out.flush()),
        };
        let renamed = ended.and_then(|()| match &self.part {
            Some(part) => std::fs::rename(part, &self.path),
            None => Ok(()),
        });
        renamed.map_err(|e| {
            self.discard();
            Error::io(&self.path, e)
        })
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

impl Write for Output {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        match self.writer.as_mut().expect("an unfinished output") {
            Writer::Plain(out) => out.write(bytes),
            Writer::Gzip(out) => out.write(bytes),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self.writer.as_mut().expect("an unfinished output") {
            Writer::Plain(out) => out.flush(),
            Writer::Gzip(out) => out.flush(),
        }
    }
}

/// Start the file at `path`, gzip-compressed when `gzip` is set. It must
/// be ended with [`Output::finish`].
pub fn create(path: &Path, gzip: bool) -> Result<Output> {
    Output::create(path, gzip)
}

/// Start the file at `path` as blocked gzip ([`bgzf`]). The writer must
/// be finished with [`bgzf::BgzfWriter::finish`], and what that returns
/// with [`Output::finish`].
pub fn create_blocked(path: &Path) -> Result<bgzf::BgzfWriter<Output>> {
    Ok(bgzf::BgzfWriter::new(Output::create(path, false)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_has_its_name_only_when_it_is_finished() {
        let dir = tempfile::tempdir().unwrap();
        for gzip in [false, true] {
            let path = dir
                .path()
                .join(if gzip { "table.tsv.gz" } else { "table.tsv" });
            std::fs::write(&path, "of an earlier run\n").unwrap();
            let mut out = create(&path, gzip).unwrap();
            out.write_all(b"case\tcount\nD1\t5\n").unwrap();
            // Until then nothing stands under the name: not the file of
            // the earlier run, not the part of this one.
            assert!(!path.exists());
            assert!(part_path(&path).exists());
            out.finish().unwrap();
            assert!(!part_path(&path).exists());
            assert_eq!(read_to_string(&path).unwrap(), "case\tcount\nD1\t5\n");
        }
    }

    #[test]
    fn a_file_that_was_not_finished_leaves_nothing_behind() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("table.tsv.gz");
        let mut out = create(&path, true).unwrap();
        out.write_all(b"case\tcount\n").unwrap();
        drop(out);
        assert!(!path.exists());
        assert!(!part_path(&path).exists());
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
