//! Output path conventions.

use std::path::{Path, PathBuf};

/// Return `path` with a `.gz` suffix, appending it when absent.
pub fn always_gz(path: &Path) -> PathBuf {
    if named_gz(path) {
        path.to_path_buf()
    } else {
        let mut with_suffix = path.as_os_str().to_os_string();
        with_suffix.push(".gz");
        PathBuf::from(with_suffix)
    }
}

/// The name of a result that is written compressed, without `.gz`:
/// what its record and the files beside it are named after, so that
/// `exact.tsv` and `exact.tsv.gz` name one result.
pub fn without_gz(path: &Path) -> PathBuf {
    let text = path.as_os_str().to_string_lossy();
    match text.strip_suffix(".gz") {
        Some(plain) => PathBuf::from(plain),
        None => path.to_path_buf(),
    }
}

/// Whether a file of this name is written compressed: a name that ends
/// in `.gz` says that its content is gzip, and no other name does. Every
/// file the program writes under a name the user chose follows this.
pub fn named_gz(path: &Path) -> bool {
    path.as_os_str().to_string_lossy().ends_with(".gz")
}

/// The file a name leads to: the name itself, or for a link the file it
/// leads to. A result under the name of a link is written there, and the
/// link stays. A link that leads nowhere is an error.
pub fn target_of(name: &Path) -> std::io::Result<PathBuf> {
    match std::fs::symlink_metadata(name) {
        Ok(found) if found.file_type().is_symlink() => std::fs::canonicalize(name),
        _ => Ok(name.to_path_buf()),
    }
}

/// File name up to (not including) its first dot, e.g. `IGHV.v2.fasta` -> `IGHV`.
pub fn stem_before_first_dot(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    name.split('.').next().unwrap_or_default().to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gz_suffix_is_added_once() {
        assert_eq!(always_gz(Path::new("a.tsv")), PathBuf::from("a.tsv.gz"));
        assert_eq!(always_gz(Path::new("a.tsv.gz")), PathBuf::from("a.tsv.gz"));
    }

    #[test]
    fn only_a_name_that_ends_in_gz_says_gzip() {
        assert!(named_gz(Path::new("a.tsv.gz")));
        assert!(named_gz(Path::new("folder.d/novel.fasta.gz")));
        assert!(!named_gz(Path::new("a.tsv")));
        assert!(!named_gz(Path::new("a.gz.tsv")));
        assert!(!named_gz(Path::new("plate.gz/a.fasta")));
    }

    #[test]
    fn stem_stops_at_first_dot() {
        assert_eq!(stem_before_first_dot(Path::new("/x/IGHV.v2.fasta")), "IGHV");
    }
}
