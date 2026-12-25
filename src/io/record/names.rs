//! The names of the files of a run: where a name leads, what lies beside a
//! result, and how a record names the folder its files are meant from.

use std::path::{Component, Path, PathBuf};

/// What is added to the name of a result to name its record.
pub const ENDING: &str = ".run.tsv";

/// What is added to the name of the file of a result to name its lock.
pub const LOCK_ENDING: &str = ".lock";

/// The path without what does not lead anywhere: `./a//b` is `a/b`.
fn plain(path: &Path) -> PathBuf {
    let mut plain = PathBuf::new();
    for part in path.components() {
        match part {
            Component::CurDir => {}
            Component::ParentDir if plain.file_name().is_some() => {
                plain.pop();
            }
            other => plain.push(other),
        }
    }
    plain
}

/// Where a path leads, whether the file is there yet or not: two names
/// of one file give the same place.
pub(super) fn place_of(path: &Path) -> PathBuf {
    if let Ok(whole) = path.canonicalize() {
        return whole;
    }
    let folder = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    match (folder.canonicalize(), path.file_name()) {
        (Ok(folder), Some(name)) => folder.join(name),
        // Where the system does not say where a path leads (in a browser).
        _ => plain(path),
    }
}

pub(super) fn text_of(path: &Path) -> String {
    path.display().to_string()
}

/// The folder a file lies in.
pub(super) fn folder_of(path: &Path) -> &Path {
    match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    }
}

/// The way from the folder `from` to the folder `to`, both given from
/// the root: `.` when they are one, `..` when `to` is the folder above.
/// Where no way leads from one to the other (two drives), `to` itself.
fn way(from: &Path, to: &Path) -> String {
    let shared = from
        .components()
        .zip(to.components())
        .take_while(|(a, b)| a == b)
        .count();
    if shared == 0 && from.has_root() {
        return text_of(to);
    }
    let mut way = PathBuf::new();
    for _ in from.components().skip(shared) {
        way.push("..");
    }
    for part in to.components().skip(shared) {
        way.push(part);
    }
    if way.as_os_str().is_empty() {
        ".".to_string()
    } else {
        text_of(&way)
    }
}

/// The folder the command is run in, seen from the folder `record` lies
/// in. The names in a record are meant from the folder of its run: a
/// record whose folder is not the one a command is run in now names
/// other files than that command does.
pub(super) fn folder_seen_from(record: &Path) -> String {
    let beside = folder_of(record);
    let here = std::env::current_dir().unwrap_or_default();
    match (beside.canonicalize(), here.canonicalize()) {
        (Ok(from), Ok(to)) => way(&from, &to),
        // Where the system does not say where a path leads (in a browser).
        _ => way(&plain(&here.join(beside)), &plain(&here)),
    }
}

/// Whether two names stand for one file, be it there yet or not.
pub fn same_file(a: &Path, b: &Path) -> bool {
    place_of(a) == place_of(b)
}

/// Where the record of a result is kept.
pub fn record_of(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_os_string();
    name.push(ENDING);
    PathBuf::from(name)
}

/// Where the lock of the result written to `written` is kept while a
/// run writes it.
pub fn lock_of(written: &Path) -> PathBuf {
    let mut name = written.as_os_str().to_os_string();
    name.push(LOCK_ENDING);
    PathBuf::from(name)
}

#[cfg(test)]
mod tests {
    use super::super::tests::write;
    use super::*;

    #[test]
    fn two_names_of_one_file_are_one_place() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        std::fs::create_dir(at.join("sub")).unwrap();
        let file = write(at, "a.tsv", "a\n");
        assert_eq!(place_of(&file), place_of(&at.join("sub/../a.tsv")));
        assert_eq!(place_of(&file), place_of(&at.join("./a.tsv")));
        // A file that is not there yet has a place as well.
        assert_eq!(
            place_of(&at.join("new.tsv")),
            place_of(&at.join("sub/../new.tsv"))
        );
        assert_ne!(place_of(&at.join("new.tsv")), place_of(&file));
        // Where the system knows no places, the names are compared as
        // they are written.
        assert_eq!(plain(Path::new("./a//b/../c.tsv")), Path::new("a/c.tsv"));
        assert_eq!(plain(Path::new("../c.tsv")), Path::new("../c.tsv"));
        assert_eq!(plain(Path::new("/a/./c.tsv")), Path::new("/a/c.tsv"));
    }

    /// A record says where its run was made, seen from where the record
    /// lies: that stays true when both are moved together, and is not
    /// true for a run in another folder.
    #[test]
    fn a_record_knows_the_folder_of_its_run_from_its_own_place() {
        let way = |from: &str, to: &str| way(Path::new(from), Path::new(to));
        assert_eq!(way("/data/plate1", "/data/plate1"), ".");
        assert_eq!(way("/data/plate1/results", "/data/plate1"), "..");
        assert_eq!(way("/data/plate1/a/b", "/data/plate1"), "../..");
        assert_eq!(way("/data", "/data/plate1"), "plate1");
        assert_eq!(way("/shared/results", "/data/plate1"), "../../data/plate1");
        assert_eq!(way("/", "/data"), "data");
        // Moved together: the same way.
        assert_eq!(way("/moved/plate1/results", "/moved/plate1"), "..");
        // Without a root (where the system knows no places).
        assert_eq!(way("", ""), ".");
        assert_eq!(way("results", ""), "..");

        // The folder of this run, seen from a record in a folder below
        // it and from one beside it.
        let here = std::env::current_dir().unwrap().canonicalize().unwrap();
        let dir = tempfile::tempdir_in(&here).unwrap();
        let below = dir.path().file_name().unwrap().to_str().unwrap();
        assert_eq!(folder_seen_from(&dir.path().join("out.tsv.run.tsv")), "..");
        std::fs::create_dir(dir.path().join("deeper")).unwrap();
        assert_eq!(
            folder_seen_from(&dir.path().join("deeper/../deeper/out.tsv.run.tsv")),
            "../.."
        );
        assert_eq!(folder_seen_from(Path::new("out.tsv.run.tsv")), ".");
        assert_eq!(
            folder_seen_from(&Path::new(below).join("..").join("out.tsv.run.tsv")),
            "."
        );
        // A run in another folder sees another way to the same record.
        let other = tempfile::tempdir().unwrap();
        let elsewhere = folder_seen_from(&other.path().join("out.tsv.run.tsv"));
        assert_ne!(elsewhere, "..");
        assert_eq!(
            plain(&other.path().canonicalize().unwrap().join(&elsewhere)),
            here
        );
    }
}
