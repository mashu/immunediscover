//! Reading stretches of a genome from a `.2bit` file without reading the
//! file.
//!
//! A 2bit file holds every record of a genome with two bits per base,
//! behind an index that says where each record starts. A stretch of a
//! record is therefore a known range of bytes, and a server that sends
//! ranges of a file (UCSC does) gives a megabase of a chromosome for a
//! quarter of a megabyte, with a few small requests before it for the
//! index.
//!
//! The file is read through [`Ranges`]: from a disk, or from an address
//! with `curl`.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::error::{Error, Result};

/// Something of which any range of bytes can be read.
pub trait Ranges {
    /// `length` bytes from byte `offset` on; fewer only at the end.
    fn read(&mut self, offset: u64, length: usize) -> Result<Vec<u8>>;
    /// How it is called in messages.
    fn label(&self) -> String;
    /// For what is fetched from elsewhere: the requests made so far and
    /// the bytes they brought.
    fn fetched(&self) -> Option<(usize, usize)> {
        None
    }
}

impl Ranges for Box<dyn Ranges> {
    fn read(&mut self, offset: u64, length: usize) -> Result<Vec<u8>> {
        (**self).read(offset, length)
    }

    fn label(&self) -> String {
        (**self).label()
    }

    fn fetched(&self) -> Option<(usize, usize)> {
        (**self).fetched()
    }
}

/// A file on disk.
pub struct FileRanges {
    file: File,
    path: PathBuf,
}

impl FileRanges {
    pub fn open(path: &Path) -> Result<Self> {
        // Opened as every file the run reads: the record of the run
        // lists the genome.
        let file = super::compress::open(path)?;
        Ok(FileRanges {
            file,
            path: path.to_path_buf(),
        })
    }
}

impl Ranges for FileRanges {
    fn read(&mut self, offset: u64, length: usize) -> Result<Vec<u8>> {
        let io = |e| Error::io(&self.path, e);
        self.file.seek(SeekFrom::Start(offset)).map_err(io)?;
        let mut bytes = Vec::with_capacity(length);
        (&mut self.file)
            .take(length as u64)
            .read_to_end(&mut bytes)
            .map_err(io)?;
        Ok(bytes)
    }

    fn label(&self) -> String {
        self.path.display().to_string()
    }
}

/// A file behind an address, read range by range with `curl`. Every
/// request is counted, with the bytes it brought.
pub struct UrlRanges {
    url: String,
    pub requests: usize,
    pub bytes: usize,
}

impl UrlRanges {
    pub fn new(url: impl Into<String>) -> Self {
        UrlRanges {
            url: url.into(),
            requests: 0,
            bytes: 0,
        }
    }
}

impl Ranges for UrlRanges {
    fn read(&mut self, offset: u64, length: usize) -> Result<Vec<u8>> {
        if length == 0 {
            return Ok(Vec::new());
        }
        let last = offset + length as u64 - 1;
        // A server that does not send ranges would send the whole file:
        // curl gives up when more than the range is announced.
        let output = Command::new("curl")
            .args(["--fail", "--silent", "--show-error", "--location"])
            .args(["--retry", "3", "--connect-timeout", "30"])
            .args(["--max-filesize", &length.to_string()])
            .args(["--range", &format!("{offset}-{last}")])
            .arg(&self.url)
            .stdin(Stdio::null())
            .output()
            .map_err(|e| {
                Error::tool(
                    "curl",
                    format!(
                        "could not be started ({e}). Reading a genome from the internet needs curl; without it, download the .2bit file and give its path"
                    ),
                )
            })?;
        if !output.status.success() {
            let said = String::from_utf8_lossy(&output.stderr);
            return Err(Error::tool(
                "curl",
                format!(
                    "could not read bytes {offset} to {last} of {}: {}",
                    self.url,
                    said.trim()
                ),
            ));
        }
        self.requests += 1;
        self.bytes += output.stdout.len();
        Ok(output.stdout)
    }

    fn label(&self) -> String {
        self.url.clone()
    }

    fn fetched(&self) -> Option<(usize, usize)> {
        Some((self.requests, self.bytes))
    }
}

const SIGNATURE: u32 = 0x1A41_2743;
/// Bytes read at once for the index, and for the head of a record.
const INDEX_PIECE: usize = 64 * 1024;
const RECORD_HEAD: usize = 4 * 1024;
/// The bases two bits stand for, from 0 to 3.
const BASES: [u8; 4] = *b"TCAG";

/// Where a record lies in the file: its bases, and the stretches of it
/// that are unknown (`N`).
#[derive(Debug, Clone)]
struct Layout {
    length: usize,
    /// First packed byte of the bases.
    bases_at: u64,
    /// Stretches of unknown bases: start and length.
    unknown: Vec<(usize, usize)>,
}

/// A 2bit file opened for reading stretches.
pub struct TwoBit<R: Ranges> {
    source: R,
    swapped: bool,
    /// Names of the records in the order of the file, with where each starts.
    records: Vec<(String, u64)>,
    layouts: Vec<Option<Layout>>,
}

fn number(bytes: &[u8], at: usize, swapped: bool) -> Option<u32> {
    let four: [u8; 4] = bytes.get(at..at + 4)?.try_into().ok()?;
    Some(if swapped {
        u32::from_be_bytes(four)
    } else {
        u32::from_le_bytes(four)
    })
}

impl<R: Ranges> TwoBit<R> {
    /// Read the index of the file.
    pub fn open(mut source: R) -> Result<Self> {
        let label = source.label();
        let broken = |what: &str| Error::parse(&label, format!("not a 2bit file: {what}"));
        let mut bytes = source.read(0, INDEX_PIECE)?;
        let swapped = match number(&bytes, 0, false) {
            Some(SIGNATURE) => false,
            Some(other) if other.swap_bytes() == SIGNATURE => true,
            _ => return Err(broken("it does not start with the mark of the format")),
        };
        let version = number(&bytes, 4, swapped).ok_or_else(|| broken("it is too short"))?;
        if version != 0 {
            return Err(broken(
                "it is of a newer version of the format (for genomes over 4 billion bases), which is not read",
            ));
        }
        let count = number(&bytes, 8, swapped).ok_or_else(|| broken("it is too short"))? as usize;
        let mut records = Vec::with_capacity(count);
        let mut at = 16usize;
        while records.len() < count {
            // An entry: the length of the name, the name, where the record starts.
            let entry = bytes.get(at).map(|&size| size as usize).and_then(|size| {
                let name = bytes.get(at + 1..at + 1 + size)?;
                let offset = number(&bytes, at + 1 + size, swapped)?;
                Some((String::from_utf8_lossy(name).into_owned(), offset, size))
            });
            match entry {
                Some((name, offset, size)) => {
                    records.push((name, u64::from(offset)));
                    at += 1 + size + 4;
                }
                None => {
                    let more = source.read(bytes.len() as u64, INDEX_PIECE)?;
                    if more.is_empty() {
                        return Err(broken("its index ends before all records are named"));
                    }
                    bytes.extend_from_slice(&more);
                }
            }
        }
        let layouts = vec![None; records.len()];
        Ok(TwoBit {
            source,
            swapped,
            records,
            layouts,
        })
    }

    /// The names of the records, in the order of the file.
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.records.iter().map(|(name, _)| name.as_str())
    }

    pub fn source(&self) -> &R {
        &self.source
    }

    fn number_of(&self, name: &str) -> Result<usize> {
        self.records
            .iter()
            .position(|(known, _)| known == name)
            .ok_or_else(|| {
                Error::invalid(format!(
                    "{} has no record named {name}",
                    self.source.label()
                ))
            })
    }

    fn layout(&mut self, record: usize) -> Result<&Layout> {
        if self.layouts[record].is_none() {
            let start = self.records[record].1;
            let label = self.source.label();
            let name = self.records[record].0.clone();
            let short = || Error::parse(&label, format!("the record {name} is cut off"));
            let swapped = self.swapped;
            let mut head = self.source.read(start, RECORD_HEAD)?;
            let length = number(&head, 0, swapped).ok_or_else(short)? as usize;
            let unknown_count = number(&head, 4, swapped).ok_or_else(short)? as usize;
            // Up to the number of masked stretches, which only has to be skipped.
            let needed = 8 + 8 * unknown_count + 4;
            if head.len() < needed {
                let more = self
                    .source
                    .read(start + head.len() as u64, needed - head.len())?;
                head.extend_from_slice(&more);
            }
            let mut unknown = Vec::with_capacity(unknown_count);
            for i in 0..unknown_count {
                let from = number(&head, 8 + 4 * i, swapped).ok_or_else(short)?;
                let size = number(&head, 8 + 4 * (unknown_count + i), swapped).ok_or_else(short)?;
                unknown.push((from as usize, size as usize));
            }
            let masked = number(&head, needed - 4, swapped).ok_or_else(short)? as u64;
            self.layouts[record] = Some(Layout {
                length,
                bases_at: start + needed as u64 + 8 * masked + 4,
                unknown,
            });
        }
        Ok(self.layouts[record].as_ref().expect("just filled in"))
    }

    /// The number of bases of a record.
    pub fn length(&mut self, name: &str) -> Result<usize> {
        let record = self.number_of(name)?;
        Ok(self.layout(record)?.length)
    }

    /// The bases of a record from `start` (counted from 0) up to but not
    /// including `end`, in upper case; unknown bases are `N`. A stretch
    /// that reaches past the end of the record is cut there.
    pub fn bases(&mut self, name: &str, start: usize, end: usize) -> Result<Vec<u8>> {
        let record = self.number_of(name)?;
        let layout = self.layout(record)?.clone();
        let end = end.min(layout.length);
        if start >= end {
            return Ok(Vec::new());
        }
        let first = start / 4;
        let bytes = end.div_ceil(4) - first;
        let packed = self.source.read(layout.bases_at + first as u64, bytes)?;
        if packed.len() < bytes {
            return Err(Error::parse(
                self.source.label(),
                format!("the bases of {name} are cut off"),
            ));
        }
        let mut bases = Vec::with_capacity(end - start);
        for at in start..end {
            let byte = packed[at / 4 - first];
            bases.push(BASES[usize::from(byte >> (6 - 2 * (at % 4))) & 3]);
        }
        for &(from, size) in &layout.unknown {
            let (from, to) = (from.max(start), (from + size).min(end));
            if from < to {
                bases[from - start..to - start].fill(b'N');
            }
        }
        Ok(bases)
    }
}

/// Write records as a 2bit file. Bases other than A, C, G and T are
/// written as unknown. Used to build test inputs.
pub fn write_twobit(path: &Path, records: &[(&str, &[u8])]) -> Result<()> {
    let mut index_size = 16usize;
    for (name, _) in records {
        index_size += 1 + name.len() + 4;
    }
    let mut bodies: Vec<Vec<u8>> = Vec::new();
    for (_, bases) in records {
        let mut unknown: Vec<(u32, u32)> = Vec::new();
        for (at, base) in bases.iter().enumerate() {
            if !matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T') {
                match unknown.last_mut() {
                    Some(last) if (last.0 + last.1) as usize == at => last.1 += 1,
                    _ => unknown.push((at as u32, 1)),
                }
            }
        }
        let mut body = Vec::new();
        body.extend_from_slice(&(bases.len() as u32).to_le_bytes());
        body.extend_from_slice(&(unknown.len() as u32).to_le_bytes());
        for (from, _) in &unknown {
            body.extend_from_slice(&from.to_le_bytes());
        }
        for (_, size) in &unknown {
            body.extend_from_slice(&size.to_le_bytes());
        }
        // No masked stretches, and the reserved word.
        body.extend_from_slice(&0u32.to_le_bytes());
        body.extend_from_slice(&0u32.to_le_bytes());
        for four in bases.chunks(4) {
            let mut byte = 0u8;
            for (i, base) in four.iter().enumerate() {
                let two = match base.to_ascii_uppercase() {
                    b'C' => 1,
                    b'A' => 2,
                    b'G' => 3,
                    _ => 0,
                };
                byte |= two << (6 - 2 * i);
            }
            body.push(byte);
        }
        bodies.push(body);
    }
    let mut file = Vec::new();
    file.extend_from_slice(&SIGNATURE.to_le_bytes());
    file.extend_from_slice(&0u32.to_le_bytes());
    file.extend_from_slice(&(records.len() as u32).to_le_bytes());
    file.extend_from_slice(&0u32.to_le_bytes());
    let mut offset = index_size;
    for ((name, _), body) in records.iter().zip(&bodies) {
        file.push(name.len() as u8);
        file.extend_from_slice(name.as_bytes());
        file.extend_from_slice(&(offset as u32).to_le_bytes());
        offset += body.len();
    }
    for body in &bodies {
        file.extend_from_slice(body);
    }
    std::fs::write(path, file).map_err(|e| Error::io(path, e))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn made_up() -> (tempfile::TempDir, PathBuf, Vec<u8>, Vec<u8>) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.2bit");
        let mut state = 7u64;
        let mut base = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        };
        let mut first: Vec<u8> = (0..10_003).map(|_| base()).collect();
        first[100..250].fill(b'N');
        first[9_990..].fill(b'N');
        let second: Vec<u8> = (0..517).map(|_| base()).collect();
        write_twobit(&path, &[("chr14", &first), ("chr15_random", &second)]).unwrap();
        (dir, path, first, second)
    }

    #[test]
    fn any_stretch_of_a_record_is_read_as_it_was_written() {
        let (_dir, path, first, second) = made_up();
        let mut genome = TwoBit::open(FileRanges::open(&path).unwrap()).unwrap();
        assert_eq!(
            genome.names().collect::<Vec<_>>(),
            ["chr14", "chr15_random"]
        );
        assert_eq!(genome.length("chr14").unwrap(), first.len());
        assert_eq!(genome.length("chr15_random").unwrap(), second.len());
        for (start, end) in [
            (0, 10_003),
            (0, 1),
            (3, 4),
            (98, 253),
            (5, 9),
            (9_000, 10_003),
        ] {
            assert_eq!(
                genome.bases("chr14", start, end).unwrap(),
                &first[start..end],
                "{start}-{end}"
            );
        }
        assert_eq!(
            genome.bases("chr15_random", 1, 516).unwrap(),
            &second[1..516]
        );
        // Past the end the stretch is cut; an empty stretch is empty.
        assert_eq!(
            genome.bases("chr15_random", 500, 9_999).unwrap(),
            &second[500..]
        );
        assert!(genome.bases("chr15_random", 600, 700).unwrap().is_empty());
        assert!(genome.bases("chr1", 0, 10).is_err());
    }

    #[test]
    fn a_file_behind_an_address_is_read_range_by_range() {
        if Command::new("curl").arg("--version").output().is_err() {
            return;
        }
        let (_dir, path, first, _) = made_up();
        let url = format!("file://{}", path.display());
        let mut genome = TwoBit::open(UrlRanges::new(url)).unwrap();
        assert_eq!(
            genome.bases("chr14", 4_000, 4_400).unwrap(),
            &first[4_000..4_400]
        );
        // The index, the head of the record and the bases: three requests,
        // and of the bases only the hundred bytes that hold them.
        assert_eq!(genome.source().requests, 3);
        assert_eq!(
            genome.bases("chr14", 8_000, 8_004).unwrap(),
            &first[8_000..8_004]
        );
        assert_eq!(genome.source().requests, 4);
    }

    #[test]
    fn what_is_not_a_2bit_file_is_said_to_be_none() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.2bit");
        std::fs::write(&path, b">chr14\nACGT\n").unwrap();
        let error = TwoBit::open(FileRanges::open(&path).unwrap())
            .err()
            .unwrap();
        assert!(error.to_string().contains("not a 2bit file"), "{error}");
    }
}
