//! Blocked gzip (BGZF): a gzip file made of small blocks that can each
//! be unpacked by itself.
//!
//! Every block is a complete gzip member of at most 64 kB that says how
//! long it is, as `bgzip` of htslib writes them. Any program that reads
//! gzip reads such a file. Two things come with the blocks: they are
//! packed and unpacked on all cores, and a place in the file can be
//! reached without unpacking what stands before it. The index for that
//! (`.gzi`, as `bgzip -i` writes it) lists where every block starts in
//! the file and in the unpacked text.

use std::io::{self, Read, Write};

use flate2::read::{DeflateDecoder, MultiGzDecoder};
use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc};
use rayon::prelude::*;

/// Bytes of text in one block. A block of this many bytes fits into
/// 64 kB even when it cannot be packed at all.
const BLOCK_TEXT: usize = 0xff00;
/// Blocks packed or unpacked together.
const BATCH: usize = 64;
/// Length of what stands before the packed bytes of a block.
const HEADER: usize = 18;
/// Length of what stands after them: checksum and length of the text.
const FOOTER: usize = 8;
/// The empty block that ends a file.
const END: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// Whether a file that starts with these bytes is blocked gzip.
pub fn is_bgzf(start: &[u8]) -> bool {
    start.len() >= HEADER
        && start[..4] == [0x1f, 0x8b, 0x08, 0x04]
        && start[10..12] == [6, 0]
        && start[12..16] == [b'B', b'C', 2, 0]
}

/// One block: `text` (at most [`BLOCK_TEXT`] bytes) packed, with header
/// and footer.
fn packed(text: &[u8]) -> io::Result<Vec<u8>> {
    let mut block = Vec::with_capacity(text.len() / 3 + HEADER + FOOTER);
    block.extend_from_slice(&END[..HEADER]);
    let mut encoder = DeflateEncoder::new(block, Compression::default());
    encoder.write_all(text)?;
    let mut block = encoder.finish()?;
    let mut crc = Crc::new();
    crc.update(text);
    block.extend_from_slice(&crc.sum().to_le_bytes());
    block.extend_from_slice(&(text.len() as u32).to_le_bytes());
    let size = u16::try_from(block.len() - 1)
        .map_err(|_| io::Error::other("a block of blocked gzip grew beyond 64 kB"))?;
    block[16..18].copy_from_slice(&size.to_le_bytes());
    Ok(block)
}

/// Writes blocked gzip. What is written is gathered, packed in blocks on
/// all cores and passed on in order. [`BgzfWriter::finish`] must be
/// called: it writes what is left and the block that ends the file.
pub struct BgzfWriter<W: Write> {
    out: W,
    pending: Vec<u8>,
    /// Where the next block starts: in the file, and in the text.
    at: (u64, u64),
    /// The starts of all blocks but the first, as the index lists them.
    starts: Vec<(u64, u64)>,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(out: W) -> Self {
        BgzfWriter {
            out,
            pending: Vec::with_capacity(BATCH * BLOCK_TEXT),
            at: (0, 0),
            starts: Vec::new(),
        }
    }

    /// Pack and write the complete blocks gathered so far, or, at the
    /// end, everything.
    fn write_blocks(&mut self, everything: bool) -> io::Result<()> {
        let complete = if everything {
            self.pending.len()
        } else {
            self.pending.len() / BLOCK_TEXT * BLOCK_TEXT
        };
        let blocks: Vec<io::Result<Vec<u8>>> = self.pending[..complete]
            .par_chunks(BLOCK_TEXT)
            .map(packed)
            .collect();
        for (block, text) in blocks
            .into_iter()
            .zip(self.pending[..complete].chunks(BLOCK_TEXT))
        {
            let block = block?;
            if self.at != (0, 0) {
                self.starts.push(self.at);
            }
            self.out.write_all(&block)?;
            self.at.0 += block.len() as u64;
            self.at.1 += text.len() as u64;
        }
        self.pending.drain(..complete);
        Ok(())
    }

    /// End the file. Returns what was written to, and the index: where
    /// every block but the first starts in the file and in the text.
    pub fn finish(mut self) -> io::Result<(W, Vec<(u64, u64)>)> {
        self.write_blocks(true)?;
        self.out.write_all(&END)?;
        self.out.flush()?;
        Ok((self.out, self.starts))
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.pending.extend_from_slice(bytes);
        if self.pending.len() >= BATCH * BLOCK_TEXT {
            self.write_blocks(false)?;
        }
        Ok(bytes.len())
    }

    /// Nothing is passed on before a block is full: a block cut short
    /// here would make the file larger for nothing.
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The index of a blocked gzip file as `bgzip -i` writes it (`.gzi`):
/// the number of entries, then for every block but the first where it
/// starts in the file and in the text, all as 64-bit numbers, low byte
/// first.
pub fn index_bytes(starts: &[(u64, u64)]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(8 + 16 * starts.len());
    bytes.extend_from_slice(&(starts.len() as u64).to_le_bytes());
    for (in_file, in_text) in starts {
        bytes.extend_from_slice(&in_file.to_le_bytes());
        bytes.extend_from_slice(&in_text.to_le_bytes());
    }
    bytes
}

fn broken(what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("the file is not complete blocked gzip: {what}"),
    )
}

/// The text of one block, checked against its length and checksum.
fn unpacked(block: &[u8]) -> io::Result<Vec<u8>> {
    let (data, footer) = block[HEADER..].split_at(block.len() - HEADER - FOOTER);
    let length = u32::from_le_bytes(footer[4..8].try_into().expect("four bytes")) as usize;
    let mut text = Vec::with_capacity(length);
    DeflateDecoder::new(data).read_to_end(&mut text)?;
    let mut crc = Crc::new();
    crc.update(&text);
    if text.len() != length || crc.sum().to_le_bytes() != footer[..4] {
        return Err(broken("a block does not hold what its checksum says"));
    }
    Ok(text)
}

/// Whether a block is the empty one that ends a file.
fn ends_the_file(block: &[u8]) -> bool {
    block[block.len() - 4..] == [0, 0, 0, 0]
}

/// What a file is taken for that lacks the empty block at its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WithoutEnd {
    /// It was cut off between two blocks, or the program that wrote it
    /// was stopped: what is there would read as a complete, shorter
    /// text, and reading it is an error. For the files of this program,
    /// which writes that block.
    CutOff,
    /// It is complete. For the files of a sequencing run: bcl2fastq
    /// writes blocked gzip and leaves the block out.
    Complete,
}

/// Whether blocked gzip ends with the empty block, by its last bytes
/// ([`END_LENGTH`] or more).
pub fn has_end(last: &[u8]) -> bool {
    last.ends_with(&END)
}

/// Length of the empty block that ends a file.
pub const END_LENGTH: usize = END.len();

/// The bytes a reader took from the file before it knew that they start
/// ordinary gzip, and the rest of the file.
type RestOfFile<R> = io::Chain<io::Cursor<Vec<u8>>, R>;

/// Where the text of a file comes from.
enum Source<R: Read> {
    /// Its blocks.
    Blocks(R),
    /// Ordinary gzip that follows the blocks in one file, as `cat` puts
    /// two files together: each part is complete gzip by itself.
    Gzip(Box<MultiGzDecoder<RestOfFile<R>>>),
    /// Nothing more.
    Ended,
}

/// Reads blocked gzip, unpacking its blocks on all cores.
///
/// The files of this program end with the empty block that writers of
/// blocked gzip put last; what a file without it is taken for is said
/// when it is opened ([`WithoutEnd`]).
pub struct BgzfReader<R: Read> {
    source: Source<R>,
    without_end: WithoutEnd,
    /// Text that was unpacked and not yet read.
    text: Vec<u8>,
    read: usize,
    /// Whether the block read last was the one that ends a file.
    closed: bool,
}

impl<R: Read> BgzfReader<R> {
    pub fn new(source: R, without_end: WithoutEnd) -> Self {
        BgzfReader {
            source: Source::Blocks(source),
            without_end,
            text: Vec::new(),
            read: 0,
            closed: false,
        }
    }

    /// Whether the blocks may end here: after the block that ends a
    /// file, or anywhere if a file may lack it.
    fn may_end(&self) -> io::Result<()> {
        if self.closed || self.without_end == WithoutEnd::Complete {
            return Ok(());
        }
        Err(broken(
            "it lacks the block that ends such a file, so it was cut off or the program that wrote it did not finish. Write the file again",
        ))
    }

    /// The next block as it stands in the file, or `None` where the
    /// blocks end: at the end of the file, or before ordinary gzip, from
    /// which the text is then read.
    fn next_block(&mut self) -> io::Result<Option<Vec<u8>>> {
        let Source::Blocks(source) = &mut self.source else {
            return Ok(None);
        };
        let mut block = vec![0u8; HEADER];
        let mut got = 0;
        while got < HEADER {
            match source.read(&mut block[got..])? {
                0 if got == 0 => {
                    self.may_end()?;
                    self.source = Source::Ended;
                    return Ok(None);
                }
                0 => return Err(broken("it ends inside a block")),
                n => got += n,
            }
        }
        if !is_bgzf(&block) {
            if !block.starts_with(&END[..3]) {
                return Err(broken("a block does not start as one"));
            }
            self.may_end()?;
            if let Source::Blocks(rest) = std::mem::replace(&mut self.source, Source::Ended) {
                let rest = io::Cursor::new(block).chain(rest);
                self.source = Source::Gzip(Box::new(MultiGzDecoder::new(rest)));
            }
            return Ok(None);
        }
        let size = u16::from_le_bytes([block[16], block[17]]) as usize + 1;
        if size < HEADER + FOOTER {
            return Err(broken("a block is too short"));
        }
        block.resize(size, 0);
        source
            .read_exact(&mut block[HEADER..])
            .map_err(|_| broken("it ends inside a block"))?;
        self.closed = ends_the_file(&block);
        Ok(Some(block))
    }

    /// Unpack the next blocks. Leaves `text` empty where the blocks end.
    fn refill(&mut self) -> io::Result<()> {
        self.text.clear();
        self.read = 0;
        while self.text.is_empty() && matches!(self.source, Source::Blocks(_)) {
            let mut blocks = Vec::with_capacity(BATCH);
            while blocks.len() < BATCH {
                match self.next_block()? {
                    Some(block) => blocks.push(block),
                    None => break,
                }
            }
            let texts: Vec<io::Result<Vec<u8>>> =
                blocks.par_iter().map(|block| unpacked(block)).collect();
            for text in texts {
                self.text.extend_from_slice(&text?);
            }
        }
        Ok(())
    }
}

impl<R: Read> Read for BgzfReader<R> {
    fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
        if self.read == self.text.len() {
            self.refill()?;
        }
        if self.text.is_empty() {
            return match &mut self.source {
                Source::Gzip(rest) => rest.read(into),
                Source::Blocks(_) | Source::Ended => Ok(0),
            };
        }
        let take = into.len().min(self.text.len() - self.read);
        into[..take].copy_from_slice(&self.text[self.read..self.read + take]);
        self.read += take;
        Ok(take)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Text that packs badly and well by turns, longer than a batch.
    fn text(length: usize) -> Vec<u8> {
        let mut state = 12345u32;
        (0..length)
            .map(|i| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                if (i / 5000) % 2 == 0 {
                    (state >> 24) as u8
                } else {
                    b"ACGT"[(i / 7) % 4]
                }
            })
            .collect()
    }

    fn written(text: &[u8], piece: usize) -> (Vec<u8>, Vec<(u64, u64)>) {
        let mut writer = BgzfWriter::new(Vec::new());
        for part in text.chunks(piece.max(1)) {
            writer.write_all(part).unwrap();
        }
        writer.finish().unwrap()
    }

    #[test]
    fn what_is_written_is_read_again_by_any_reader_of_gzip() {
        for length in [
            0,
            1,
            1000,
            BLOCK_TEXT,
            BLOCK_TEXT + 1,
            70 * BLOCK_TEXT + 123,
        ] {
            let text = text(length);
            let (file, starts) = written(&text, 100_000);
            assert!(is_bgzf(&file), "{length}");
            assert_eq!(&file[file.len() - END.len()..], &END);
            // Our reader, and an ordinary reader of gzip with several members.
            let mut ours = Vec::new();
            BgzfReader::new(&file[..], WithoutEnd::CutOff)
                .read_to_end(&mut ours)
                .unwrap();
            assert_eq!(ours, text, "{length}");
            let mut plain = Vec::new();
            flate2::read::MultiGzDecoder::new(&file[..])
                .read_to_end(&mut plain)
                .unwrap();
            assert_eq!(plain, text, "{length}");
            // However the text arrives, the file is the same.
            assert_eq!(written(&text, 7919).0, file);
            // The index: every block but the first, where it starts.
            assert_eq!(starts.len(), length.div_ceil(BLOCK_TEXT).saturating_sub(1));
            for (number, (in_file, in_text)) in starts.iter().enumerate() {
                assert_eq!(*in_text as usize, (number + 1) * BLOCK_TEXT);
                assert!(is_bgzf(&file[*in_file as usize..]));
                let size = u16::from_le_bytes([
                    file[*in_file as usize + 16],
                    file[*in_file as usize + 17],
                ]) as usize
                    + 1;
                let block = &file[*in_file as usize..*in_file as usize + size];
                let from = *in_text as usize;
                assert_eq!(
                    unpacked(block).unwrap(),
                    &text[from..(from + BLOCK_TEXT).min(length)]
                );
            }
            let index = index_bytes(&starts);
            assert_eq!(index.len(), 8 + 16 * starts.len());
            assert_eq!(index[..8], (starts.len() as u64).to_le_bytes());
        }
    }

    #[test]
    fn a_broken_file_is_said_to_be_broken() {
        let (file, _) = written(&text(200_000), 50_000);
        let read = |bytes: &[u8]| {
            let mut out = Vec::new();
            BgzfReader::new(bytes, WithoutEnd::CutOff)
                .read_to_end(&mut out)
                .map(|_| out)
        };
        // Cut inside a block; a changed byte inside the packed bytes.
        assert!(read(&file[..file.len() / 2]).is_err());
        // Cut between two blocks: every block that is there is sound, but
        // the one that ends the file is not. Also a file of no bytes.
        let second = {
            let size = u16::from_le_bytes([file[16], file[17]]) as usize + 1;
            assert!(is_bgzf(&file[size..]));
            size
        };
        for cut in [second, file.len() - END.len(), 0] {
            let error = read(&file[..cut]).unwrap_err();
            assert!(error.to_string().contains("cut off"), "{cut}: {error}");
        }
        // Two files one after the other are one file, as for any gzip.
        let twice = [&file[..], &file[..]].concat();
        assert_eq!(read(&twice).unwrap().len(), 400_000);
        let mut changed = file.clone();
        changed[HEADER + 100] ^= 0x55;
        assert!(read(&changed).is_err());
        // Ordinary gzip is not blocked gzip.
        assert!(!is_bgzf(&[
            0x1f, 0x8b, 0x08, 0, 0, 0, 0, 0, 0, 3, 1, 2, 3, 4, 5, 6, 7, 8
        ]));
    }

    #[test]
    fn a_file_that_may_lack_its_end_is_read_whole_without_it() {
        let text = text(200_000);
        let (file, _) = written(&text, 50_000);
        let read = |bytes: &[u8]| {
            let mut out = Vec::new();
            BgzfReader::new(bytes, WithoutEnd::Complete)
                .read_to_end(&mut out)
                .map(|_| out)
        };
        let without = &file[..file.len() - END_LENGTH];
        assert!(has_end(&file) && !has_end(without));
        assert_eq!(read(&file).unwrap(), text);
        assert_eq!(read(without).unwrap(), text);
        // A file cut inside a block is broken all the same.
        for cut in [without.len() - 1, without.len() / 2, 5] {
            assert!(read(&without[..cut]).is_err(), "{cut}");
        }
    }

    #[test]
    fn ordinary_gzip_after_the_blocks_belongs_to_the_text() {
        let text = text(200_000);
        let (file, _) = written(&text, 50_000);
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(b"the second file").unwrap();
        let gzip = gzip.finish().unwrap();
        let read = |bytes: &[u8], without_end| {
            let mut out = Vec::new();
            BgzfReader::new(bytes, without_end)
                .read_to_end(&mut out)
                .map(|_| out)
        };
        let whole = [&text[..], b"the second file"].concat();
        let both = [&file[..], &gzip].concat();
        assert_eq!(read(&both, WithoutEnd::CutOff).unwrap(), whole);
        assert_eq!(read(&both, WithoutEnd::Complete).unwrap(), whole);
        // More blocks after the ordinary gzip are gzip as well.
        let three = [&file[..], &gzip, &file[..]].concat();
        assert_eq!(
            read(&three, WithoutEnd::CutOff).unwrap(),
            [&whole[..], &text].concat()
        );
        // The first file lacks its end: only the files of a run may.
        let first_cut = [&file[..file.len() - END_LENGTH], &gzip].concat();
        let error = read(&first_cut, WithoutEnd::CutOff).unwrap_err();
        assert!(error.to_string().contains("cut off"), "{error}");
        assert_eq!(read(&first_cut, WithoutEnd::Complete).unwrap(), whole);
        // What follows is broken, or is no gzip at all.
        assert!(read(&both[..both.len() - 3], WithoutEnd::Complete).is_err());
        let garbage = [&file[..], b"something that is no gzip at all"].concat();
        assert!(read(&garbage, WithoutEnd::Complete).is_err());
    }
}
