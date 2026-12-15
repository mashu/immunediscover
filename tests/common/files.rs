//! The files of a folder: written by a test, read back after a run.

use std::collections::BTreeSet;
use std::io::Read as _;
use std::path::Path;

/// The text of a file of the folder.
pub fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name))
        .unwrap_or_else(|e| panic!("{}: {e}", dir.join(name).display()))
}

/// Write a file into the folder.
pub fn write(dir: &Path, name: &str, content: impl AsRef<[u8]>) {
    std::fs::write(dir.join(name), content).unwrap_or_else(|e| panic!("{name}: {e}"));
}

/// The names of the files of a folder.
pub fn files(dir: &Path) -> BTreeSet<String> {
    std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect()
}

/// The text of a file of the folder compressed with gzip, which it must
/// be.
pub fn unpacked(dir: &Path, name: &str) -> String {
    let bytes = std::fs::read(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(
        bytes.get(..2),
        Some(&[0x1f, 0x8b][..]),
        "{name} is no gzip file"
    );
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(&bytes[..])
        .read_to_string(&mut text)
        .unwrap_or_else(|e| panic!("{name}: {e}"));
    text
}

/// The records of a FASTA file of the folder: the line of the name
/// without `>`, and the sequence.
pub fn fasta_records(dir: &Path, name: &str) -> Vec<(String, String)> {
    let mut records: Vec<(String, String)> = Vec::new();
    for line in text(dir, name).lines() {
        match line.strip_prefix('>') {
            Some(header) => records.push((header.to_string(), String::new())),
            None => records.last_mut().expect("a name first").1.push_str(line),
        }
    }
    records
}
