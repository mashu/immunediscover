//! Reads of a sequencing run, with qualities (FASTQ) or without (FASTA).

use std::path::Path;

use super::compress;
use super::fasta::FastaStream;
use super::fastq::{FastqReader, FastqRecord};
use super::inputs::is_fasta;
use crate::error::Result;

/// Call `visit` for every read of a FASTQ or FASTA file (possibly
/// gzip-compressed). Reads of a FASTA file have an empty quality line.
/// The bases of a read are in upper case, whatever the file has: a read
/// is the same read in either layout and either case. Returns whether
/// the reads have qualities.
pub fn for_each_read(
    path: &Path,
    mut visit: impl FnMut(&FastqRecord) -> Result<()>,
) -> Result<bool> {
    if !is_fasta(path) {
        let mut reader = FastqReader::open(path)?;
        let mut record = FastqRecord::default();
        while reader.read_into(&mut record)? {
            record.sequence.make_ascii_uppercase();
            visit(&record)?;
        }
        return Ok(true);
    }
    let mut stream = FastaStream::new(compress::open_maybe_gzip(path)?, path.display().to_string());
    let mut sequence = Vec::new();
    let mut record = FastqRecord::default();
    while let Some(header) = stream.next_record(&mut sequence)? {
        record.description = header;
        record.sequence = String::from_utf8_lossy(&sequence).into_owned();
        visit(&record)?;
    }
    Ok(false)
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
    /// upper case. (Those of a FASTQ file were left as they stood, and
    /// such a read carried no index and no allele.)
    #[test]
    fn bases_are_read_in_upper_case() {
        let (fastq, _) = reads_of("@r1\nacgtN\n+\nIIIII\n");
        let (fasta, _) = reads_of(">r1\nacgtn\n");
        assert_eq!(fastq[0].sequence, "ACGTN");
        assert_eq!(fasta[0].sequence, "ACGTN");
        assert_eq!(fastq[0].quality, "IIIII");
    }
}
