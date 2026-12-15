//! Reads of a sequencing run, with qualities (FASTQ) or without (FASTA).

use std::io::Write;
use std::path::Path;

use super::compress;
use super::fasta::FastaStream;
use super::fastq::{FastqReader, FastqRecord};
use super::inputs::is_fasta;
use crate::error::Result;

/// Call `visit` for the reads of a FASTQ or FASTA file (possibly
/// gzip-compressed), one after the other, for as long as it answers
/// `true`: a caller that has seen enough reads need not read the rest
/// of the file. Reads of a FASTA file have an empty quality line. The
/// bases of a read are in upper case, whatever the file has: a read is
/// the same read in either layout and either case. Returns whether the
/// reads have qualities.
pub fn for_each_read_while(
    path: &Path,
    mut visit: impl FnMut(&FastqRecord) -> Result<bool>,
) -> Result<bool> {
    if !is_fasta(path) {
        let mut reader = FastqReader::open(path)?;
        let mut record = FastqRecord::default();
        while reader.read_into(&mut record)? && visit(&record)? {}
        return Ok(true);
    }
    let mut stream = FastaStream::new(compress::open_maybe_gzip(path)?, path.display().to_string());
    let mut sequence = Vec::new();
    let mut record = FastqRecord::default();
    while let Some(header) = stream.next_record(&mut sequence)? {
        record.description = header;
        record.sequence = String::from_utf8_lossy(&sequence).into_owned();
        if !visit(&record)? {
            break;
        }
    }
    Ok(false)
}

/// Call `visit` for every read of a FASTQ or FASTA file
/// ([`for_each_read_while`]).
pub fn for_each_read(
    path: &Path,
    mut visit: impl FnMut(&FastqRecord) -> Result<()>,
) -> Result<bool> {
    for_each_read_while(path, |record| visit(record).map(|()| true))
}

/// Write a read in the layout it is read back in: with its qualities as
/// a FASTQ record of four lines, without them as a FASTA record of two.
/// `name` is the whole name line without its first character.
pub fn write_read(
    out: &mut dyn Write,
    name: &str,
    bases: &[u8],
    qualities: Option<&[u8]>,
) -> std::io::Result<()> {
    out.write_all(if qualities.is_some() { b"@" } else { b">" })?;
    out.write_all(name.as_bytes())?;
    out.write_all(b"\n")?;
    out.write_all(bases)?;
    if let Some(qualities) = qualities {
        out.write_all(b"\n+\n")?;
        out.write_all(qualities)?;
    }
    out.write_all(b"\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reads_of(content: &str) -> (Vec<FastqRecord>, bool) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads");
        std::fs::write(&path, content).unwrap();
        let mut seen = Vec::new();
        let with_qualities = for_each_read(&path, |record| {
            seen.push(record.clone());
            Ok(())
        })
        .unwrap();
        (seen, with_qualities)
    }

    #[test]
    fn both_layouts_give_the_same_reads() {
        let (fastq, with_qualities) = reads_of("@r1 x\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n");
        assert!(with_qualities);
        let (fasta, without) = reads_of(">r1 x\nAC\nGT\n>r2\nGG\n");
        assert!(!without);
        assert_eq!(fastq.len(), 2);
        for (a, b) in fastq.iter().zip(&fasta) {
            assert_eq!((a.identifier(), &a.sequence), (b.identifier(), &b.sequence));
            assert!(b.quality.is_empty());
        }
    }

    /// Bases in lower case are the same bases: both layouts give them in
    /// upper case.
    #[test]
    fn bases_are_read_in_upper_case() {
        let (fastq, _) = reads_of("@r1\nacgtN\n+\nIIIII\n");
        let (fasta, _) = reads_of(">r1\nacgtn\n");
        assert_eq!(fastq[0].sequence, "ACGTN");
        assert_eq!(fasta[0].sequence, "ACGTN");
        assert_eq!(fastq[0].quality, "IIIII");
    }

    /// A caller that has seen enough is given no further read, in
    /// either layout.
    #[test]
    fn reading_stops_when_enough_was_seen() {
        for content in [
            "@r1\nAC\n+\nII\n@r2\nGG\n+\nII\n@r3\nTT\n+\nII\n",
            ">r1\nAC\n>r2\nGG\n>r3\nTT\n",
        ] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("reads");
            std::fs::write(&path, content).unwrap();
            let mut seen = Vec::new();
            for_each_read_while(&path, |record| {
                seen.push(record.identifier().to_string());
                Ok(seen.len() < 2)
            })
            .unwrap();
            assert_eq!(seen, ["r1", "r2"]);
        }
    }

    /// What is written is read back as the same read.
    #[test]
    fn a_read_is_written_in_the_layout_it_is_read_back_in() {
        let mut fastq = Vec::new();
        write_read(&mut fastq, "r1 first", b"ACGT", Some(b"II#I")).unwrap();
        write_read(&mut fastq, "r2", b"GG", Some(b"!~")).unwrap();
        assert_eq!(fastq, b"@r1 first\nACGT\n+\nII#I\n@r2\nGG\n+\n!~\n");
        let mut fasta = Vec::new();
        write_read(&mut fasta, "r1 first", b"ACGT", None).unwrap();
        assert_eq!(fasta, b">r1 first\nACGT\n");

        let (read_back, with_qualities) = reads_of(std::str::from_utf8(&fastq).unwrap());
        assert!(with_qualities);
        assert_eq!(read_back.len(), 2);
        assert_eq!(
            (
                read_back[0].description.as_str(),
                read_back[0].sequence.as_str(),
                read_back[0].quality.as_str()
            ),
            ("r1 first", "ACGT", "II#I")
        );
        assert_eq!(read_back[1].quality, "!~");
    }
}
