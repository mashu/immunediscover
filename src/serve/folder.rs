//! A folder of the serving computer that the page keeps its analyses in
//! (`immunediscover serve --workdir`).
//!
//! The page lists, reads, writes and removes files below the folder
//! through addresses that begin with [`ADDRESS`]. Unlike the page, this
//! touches the disk, so every request is checked twice: that it comes
//! from the page itself ([`super::access`]), and that the name it gives
//! lies inside the folder and is a plain name ([`is_plain_name`]).
//!
//! A file is written under a hidden name and renamed when it is whole.
//! What a stopped server left of a file is removed when the server
//! starts, and whenever another file is written beside it, once nothing
//! can be writing to it any more.
//!
//! A folder belongs to one server: the server holds its lock ([`LOCK`],
//! the number of its process) for as long as it runs, and a second
//! server on the folder is refused before it touches anything.

use std::borrow::Cow;
use std::fs;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, SystemTime};

use super::http::{self, Answer, Content, Method, Request};
use crate::error::{Error, Result};
use crate::io::lock::{process_named, Lock, Refused};

/// Where the folder is in the addresses of the page: `workdir/a/b.tsv`
/// is the file `a/b.tsv` of the folder, `workdir/a/` what `a` holds.
pub const ADDRESS: &str = "workdir/";

/// The name of the page's note in `index.html` that says where its
/// analyses are kept.
pub const NOTE: &str = "immunediscover-workdir";

/// The largest file that is taken. The page sends no larger one
/// (`LARGEST_SERVED` in `web/js/kept.js`).
pub const LARGEST_FILE: u64 = 500 * 1024 * 1024;

/// The longest name a file or folder may have, in bytes.
pub const LONGEST_NAME: usize = 255;
/// How deep below the folder a file may lie.
pub const DEEPEST: usize = 8;

/// The beginning of the names files have while they are written.
const PART: &str = ".part-";
/// The lock of the folder, held by the server that keeps its analyses
/// there. A hidden name: the page neither lists nor writes it.
pub const LOCK: &str = ".serve.lock";
/// A file being written that has not grown for this long is written by
/// no one: a write that waits longer than the patience of the server for
/// the next piece fails, and removes its file.
const STALE: Duration = Duration::from_secs(4 * super::PATIENCE.as_secs());

/// Counts the files being written, so that no two share a name.
static WRITING: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
pub struct Folder {
    /// The folder, without links on the way to it.
    root: PathBuf,
    /// Held while the server runs: the folder is this server's.
    _lock: Lock,
}

/// What a request asks of the folder.
#[derive(Debug, PartialEq, Eq)]
enum Asked {
    List(PathBuf),
    Read(PathBuf),
    Write(PathBuf),
    Remove(PathBuf),
}

/// The characters that change how a text is shown without being seen
/// (Unicode's "format" characters: marks of the direction of writing,
/// joiners, soft hyphens, tags). `web/js/kept.js` has the same list.
const INVISIBLE: [(u32, u32); 21] = [
    (0x00AD, 0x00AD),
    (0x0600, 0x0605),
    (0x061C, 0x061C),
    (0x06DD, 0x06DD),
    (0x070F, 0x070F),
    (0x0890, 0x0891),
    (0x08E2, 0x08E2),
    (0x180E, 0x180E),
    (0x200B, 0x200F),
    (0x202A, 0x202E),
    (0x2060, 0x2064),
    (0x2066, 0x206F),
    (0xFEFF, 0xFEFF),
    (0xFFF9, 0xFFFB),
    (0x110BD, 0x110BD),
    (0x110CD, 0x110CD),
    (0x13430, 0x1343F),
    (0x1BCA0, 0x1BCA3),
    (0x1D173, 0x1D17A),
    (0xE0001, 0xE0001),
    (0xE0020, 0xE007F),
];

/// Whether `name` names one file or folder, is what it shows and is safe
/// to type: not empty and at most [`LONGEST_NAME`] bytes, no way up or
/// down (`/`, `\`), not hidden (a dot first, which is also how files
/// being written are named), not taken for an option (a minus first),
/// no blank at either end, and no character that is not seen (controls,
/// [`INVISIBLE`]). The cases in `tests/data/names.json` hold this and
/// the page (`isPlainName` in `web/js/kept.js`) to one rule.
pub fn is_plain_name(name: &str) -> bool {
    let unseen = |letter: char| {
        letter.is_control()
            || INVISIBLE
                .iter()
                .any(|(from, to)| (*from..=*to).contains(&u32::from(letter)))
    };
    !name.is_empty()
        && name.len() <= LONGEST_NAME
        && !name.starts_with(['.', '-'])
        && !name.starts_with(char::is_whitespace)
        && !name.ends_with(char::is_whitespace)
        && !name
            .chars()
            .any(|letter| unseen(letter) || matches!(letter, '/' | '\\'))
}

impl Folder {
    /// The folder at `path`, made when it is not there. A folder that
    /// another server keeps its analyses in is refused, before anything
    /// in it is touched. What a stopped server left of files it was
    /// writing is removed, however new: the folder is this server's from
    /// now on.
    pub fn open(path: &Path) -> Result<Folder> {
        let cannot = |error: io::Error| {
            Error::invalid(format!(
                "{} (--workdir): the folder for the analyses cannot be used: {}",
                path.display(),
                crate::error::describe_io(&error)
            ))
        };
        fs::create_dir_all(path).map_err(cannot)?;
        let root = path.canonicalize().map_err(cannot)?;
        let locked = root.join(LOCK);
        let lock = match Lock::take(&locked) {
            Ok(lock) => lock,
            Err(Refused::Held(owner)) => {
                return Err(Error::invalid(format!(
                    "{} (--workdir): another immunediscover serve{} keeps its analyses in this folder, and holds its lock {}. Stop that server first, or give this one another --workdir; if no such server is running, remove {}",
                    path.display(),
                    process_named(owner),
                    locked.display(),
                    locked.display()
                )))
            }
            Err(Refused::NoLock) => {
                return Err(Error::invalid(format!(
                    "{} (--workdir): the server keeps its lock under {}, and what lies there is no lock of immunediscover. Move it away, or give the server another --workdir",
                    path.display(),
                    locked.display()
                )))
            }
            Err(Refused::Failed(Error::Io { source, .. })) => return Err(cannot(source)),
            Err(Refused::Failed(error)) => return Err(error),
        };
        // Tried now, not when the first analysis is to be kept.
        let probe = root.join(format!("{PART}{}-probe", std::process::id()));
        fs::write(&probe, b"").map_err(cannot)?;
        let _ = fs::remove_file(&probe);
        sweep(&root, 0, Duration::ZERO);
        Ok(Folder { root, _lock: lock })
    }

    /// The folder as it is shown to people.
    pub fn shown(&self) -> String {
        self.root.display().to_string()
    }

    /// What `request` asks for, with the place it names inside the
    /// folder; `inside` is its address after [`ADDRESS`].
    fn asked(
        &self,
        request: &Request,
        inside: &str,
    ) -> std::result::Result<Asked, Answer<'static>> {
        let (names, listing) = match inside.strip_suffix('/') {
            Some(folder) => (folder, true),
            None => (inside, inside.is_empty()),
        };
        let link = || {
            http::said(
                403,
                "A link in the folder for the analyses is not followed.",
            )
        };
        let mut place = self.root.clone();
        let mut depth = 0;
        for name in names.split('/').filter(|_| !names.is_empty()) {
            depth += 1;
            if depth > DEEPEST {
                return Err(http::said(
                    400,
                    &format!("A file of an analysis lies at most {DEEPEST} folders deep in the folder for the analyses."),
                ));
            }
            if !is_plain_name(name) {
                return Err(http::said(
                    400,
                    &format!(
                        "The folder for the analyses does not take the name {name:?}: a name is at most {LONGEST_NAME} bytes, does not begin with a dot or a minus, has no blank at either end and no character that is not seen."
                    ),
                ));
            }
            // A link could lead out of the folder: none is followed.
            match fs::symlink_metadata(&place) {
                Ok(found) if found.file_type().is_symlink() => return Err(link()),
                // Below a file there is nothing, and nothing can be put.
                Ok(found) if !found.is_dir() => {
                    return Err(match request.method {
                        Method::Put => http::said(
                            409,
                            "A file of the analysis stands where this name needs a folder. Nothing was written.",
                        ),
                        Method::Delete => http::done(),
                        _ => http::said(404, "There is no such file or folder."),
                    })
                }
                _ => {}
            }
            place.push(name);
        }
        if fs::symlink_metadata(&place).is_ok_and(|found| found.file_type().is_symlink()) {
            return Err(link());
        }
        match (&request.method, listing) {
            (Method::Get, true) => Ok(Asked::List(place)),
            (Method::Get, false) => Ok(Asked::Read(place)),
            (Method::Put, false) => Ok(Asked::Write(place)),
            (Method::Delete, _) if depth > 0 => Ok(Asked::Remove(place)),
            _ => {
                let mut refused = http::said(405, "The folder for the analyses does not do this.");
                refused
                    .headers
                    .push(("Allow", "GET, PUT, DELETE".to_string()));
                Err(refused)
            }
        }
    }

    /// Do what `request` asks of the folder. `content` is what the
    /// request brought, for a file that is written.
    pub fn answer(
        &self,
        request: &Request,
        inside: &str,
        content: &mut impl Read,
    ) -> Answer<'static> {
        let asked = match self.asked(request, inside) {
            Ok(asked) => asked,
            Err(refused) => return refused,
        };
        let failed = |what: &str, error: io::Error| {
            http::said(
                500,
                &format!("{what}: {}.", crate::error::describe_io(&error)),
            )
        };
        let gone = |error: &io::Error| error.kind() == io::ErrorKind::NotFound;
        match asked {
            Asked::List(place)
                if fs::symlink_metadata(&place).is_ok_and(|found| !found.is_dir()) =>
            {
                http::said(404, "There is no such folder.")
            }
            Asked::List(place) => match names_in(&place) {
                Ok(names) => http::given(
                    "application/json",
                    Content::Held(Cow::Owned(
                        serde_json::json!(names).to_string().into_bytes(),
                    )),
                ),
                Err(error) if gone(&error) => http::said(404, "There is no such folder."),
                Err(error) => failed("The folder cannot be read", error),
            },
            Asked::Read(place) => {
                match fs::File::open(&place).and_then(|file| Ok((file.metadata()?, file))) {
                    Ok((found, file)) if found.is_file() => http::given(
                        "application/octet-stream",
                        Content::OnDisk(file, found.len()),
                    ),
                    Ok(_) => http::said(404, "There is no such file."),
                    Err(error) if gone(&error) => http::said(404, "There is no such file."),
                    Err(error) => failed("The file cannot be read", error),
                }
            }
            Asked::Write(place) => {
                let Some(length) = request.length else {
                    return http::said(411, "A file must come with its length.");
                };
                if length > LARGEST_FILE {
                    return http::said(
                        413,
                        &format!(
                            "The file is larger than {} MB, the most the folder for the analyses takes.",
                            LARGEST_FILE / (1024 * 1024)
                        ),
                    );
                }
                if fs::symlink_metadata(&place).is_ok_and(|found| found.is_dir()) {
                    return http::said(
                        409,
                        "A folder of the analysis stands where this file is to be written. Nothing was written.",
                    );
                }
                match write(&place, &mut content.take(length), length) {
                    Ok(()) => http::done(),
                    Err(Unwritten::Short(arrived)) => http::said(
                        400,
                        &format!("The file broke off: {arrived} of its {length} bytes arrived. Nothing was written."),
                    ),
                    Err(Unwritten::Slow) => http::said(
                        408,
                        "The file arrived too slowly. Nothing was written.",
                    ),
                    Err(Unwritten::Disk(error)) => failed("The file could not be written", error),
                }
            }
            Asked::Remove(place) => {
                let removed = match fs::symlink_metadata(&place) {
                    Ok(found) if found.is_dir() => fs::remove_dir_all(&place),
                    Ok(_) => fs::remove_file(&place),
                    // Not there: nothing to remove.
                    Err(error) if gone(&error) => Ok(()),
                    Err(error) => Err(error),
                };
                match removed {
                    Ok(()) => http::done(),
                    Err(error) => failed("It could not be removed", error),
                }
            }
        }
    }
}

/// The files and folders in `place`, in the order of their names;
/// hidden ones, which include files that are being written, stay out.
fn names_in(place: &Path) -> io::Result<Vec<String>> {
    let mut names: Vec<String> = fs::read_dir(place)?
        .flatten()
        .filter_map(|entry| entry.file_name().into_string().ok())
        .filter(|name| is_plain_name(name))
        .collect();
    names.sort();
    Ok(names)
}

/// Why a file was not written.
enum Unwritten {
    /// The sender stopped after so many bytes.
    Short(u64),
    /// The sender took too long.
    Slow,
    /// The disk did not take it.
    Disk(io::Error),
}

/// Write `content`, which must be `length` bytes, to `place`. The file
/// appears under its name only when it is whole: a file that broke off
/// on the way leaves the one that was there.
fn write(place: &Path, content: &mut impl Read, length: u64) -> std::result::Result<(), Unwritten> {
    let folder = place.parent().unwrap_or(place);
    fs::create_dir_all(folder).map_err(Unwritten::Disk)?;
    let partial = folder.join(format!(
        "{PART}{}-{}",
        std::process::id(),
        WRITING.fetch_add(1, Ordering::Relaxed)
    ));
    let written = (|| {
        let mut file = fs::File::create(&partial).map_err(Unwritten::Disk)?;
        let copied = io::copy(content, &mut file).map_err(|error| match error.kind() {
            io::ErrorKind::TimedOut | io::ErrorKind::WouldBlock => Unwritten::Slow,
            _ => Unwritten::Disk(error),
        })?;
        if copied != length {
            return Err(Unwritten::Short(copied));
        }
        file.sync_all().map_err(Unwritten::Disk)?;
        fs::rename(&partial, place).map_err(Unwritten::Disk)
    })();
    if written.is_err() {
        let _ = fs::remove_file(&partial);
    } else {
        sweep(folder, DEEPEST, STALE);
    }
    written
}

/// Remove what stopped servers left of files they were writing, in
/// `place` and the folders below it down to [`DEEPEST`] (`depth` is how
/// deep `place` lies). No link is followed.
fn sweep(place: &Path, depth: usize, unchanged_for: Duration) {
    let Ok(entries) = fs::read_dir(place) else {
        return;
    };
    for entry in entries.flatten() {
        let Ok(kind) = entry.file_type() else {
            continue;
        };
        let name = entry.file_name();
        if kind.is_dir() && depth < DEEPEST {
            sweep(&entry.path(), depth + 1, unchanged_for);
        } else if kind.is_file() && name.to_string_lossy().starts_with(PART) {
            let unchanged = entry
                .metadata()
                .and_then(|found| found.modified())
                .ok()
                .and_then(|modified| SystemTime::now().duration_since(modified).ok());
            if unchanged.is_some_and(|unchanged| unchanged >= unchanged_for) {
                let _ = fs::remove_file(entry.path());
            }
        }
    }
}

/// `index.html` with the note that tells the page where its analyses
/// are kept, or none when it has no head to put the note in.
pub fn noted(index: &str, shown: &str) -> Option<String> {
    super::page::noted(index, NOTE, shown)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn asking(method: &str, address: &str) -> Request {
        let head = format!("{method} /{address} HTTP/1.1\r\nHost: localhost:8765\r\n\r\n");
        http::parse(&head).unwrap()
    }

    /// What the folder says to a request: the status and what was sent.
    fn asked(folder: &Folder, method: &str, inside: &str, content: &[u8]) -> (u16, Vec<u8>) {
        let mut request = asking(method, &format!("{ADDRESS}{inside}"));
        request.length = (method == "PUT").then_some(content.len() as u64);
        let answer = folder.answer(&request, inside, &mut &content[..]);
        let mut sent = Vec::new();
        answer.send(&mut sent, true).unwrap();
        let end = sent
            .windows(4)
            .position(|window| window == b"\r\n\r\n")
            .unwrap();
        (answer.status, sent[end + 4..].to_vec())
    }

    #[test]
    fn files_of_analyses_are_written_listed_read_and_removed() {
        let scratch = tempfile::tempdir().unwrap();
        // The folder is made when it is not there.
        let folder = Folder::open(&scratch.path().join("kept/here")).unwrap();
        assert!(folder.shown().ends_with("here"));
        assert_eq!(asked(&folder, "GET", "", b""), (200, b"[]".to_vec()));

        assert_eq!(asked(&folder, "PUT", "one/analysis.json", b"{}").0, 204);
        assert_eq!(
            asked(&folder, "PUT", "one/files/merged.fastq.gz", b"reads").0,
            204
        );
        assert_eq!(asked(&folder, "PUT", "two/analysis.json", b"{}").0, 204);
        // They are files of the folder, under the names they were given.
        assert_eq!(
            fs::read(scratch.path().join("kept/here/one/files/merged.fastq.gz")).unwrap(),
            b"reads"
        );

        assert_eq!(
            asked(&folder, "GET", "", b""),
            (200, br#"["one","two"]"#.to_vec())
        );
        assert_eq!(
            asked(&folder, "GET", "one/", b""),
            (200, br#"["analysis.json","files"]"#.to_vec())
        );
        assert_eq!(
            asked(&folder, "GET", "one/files/merged.fastq.gz", b""),
            (200, b"reads".to_vec())
        );
        // A file is replaced as a whole.
        assert_eq!(
            asked(&folder, "PUT", "one/files/merged.fastq.gz", b"more reads").0,
            204
        );
        assert_eq!(
            asked(&folder, "GET", "one/files/merged.fastq.gz", b"").1,
            b"more reads"
        );
        // Nothing half-written is left or listed.
        assert_eq!(
            asked(&folder, "GET", "one/files/", b"").1,
            br#"["merged.fastq.gz"]"#
        );
        assert_eq!(
            fs::read_dir(scratch.path().join("kept/here/one/files"))
                .unwrap()
                .count(),
            1
        );

        // What is not there.
        assert_eq!(asked(&folder, "GET", "three/", b"").0, 404);
        assert_eq!(asked(&folder, "GET", "one/files/other.tsv", b"").0, 404);
        assert_eq!(asked(&folder, "GET", "one", b"").0, 404);

        // A file, then an analysis with all it holds; what is gone can go again.
        assert_eq!(
            asked(&folder, "DELETE", "one/files/merged.fastq.gz", b"").0,
            204
        );
        assert_eq!(asked(&folder, "DELETE", "one", b"").0, 204);
        assert_eq!(asked(&folder, "DELETE", "one", b"").0, 204);
        assert_eq!(asked(&folder, "GET", "", b"").1, br#"["two"]"#);
        // The folder itself stays.
        assert_eq!(asked(&folder, "DELETE", "", b"").0, 405);
        assert_eq!(asked(&folder, "POST", "two/analysis.json", b"").0, 405);
        assert_eq!(asked(&folder, "PUT", "two/", b"").0, 405);
    }

    #[test]
    fn a_file_that_breaks_off_leaves_the_one_that_was_there() {
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        assert_eq!(asked(&folder, "PUT", "one/table.tsv", b"whole").0, 204);
        // Ten bytes are announced and four arrive.
        let mut request = asking("PUT", "workdir/one/table.tsv");
        request.length = Some(10);
        let broke = folder.answer(&request, "one/table.tsv", &mut &b"half"[..]);
        assert_eq!(broke.status, 400);
        assert!(
            String::from_utf8_lossy(broke.body.held()).contains("4 of its 10 bytes arrived"),
            "{broke:?}"
        );
        assert_eq!(
            fs::read(scratch.path().join("one/table.tsv")).unwrap(),
            b"whole"
        );
        assert_eq!(fs::read_dir(scratch.path().join("one")).unwrap().count(), 1);
        // A file above the largest that is taken is refused before a byte of it is read.
        request.length = Some(LARGEST_FILE + 1);
        let refused = folder.answer(&request, "one/table.tsv", &mut &b"half"[..]);
        assert_eq!(refused.status, 413);
        assert!(String::from_utf8_lossy(refused.body.held()).contains("500 MB"));
        request.length = Some(LARGEST_FILE);
        assert_eq!(
            folder
                .answer(&request, "one/table.tsv", &mut &b"half"[..])
                .status,
            400
        );
        assert_eq!(
            fs::read(scratch.path().join("one/table.tsv")).unwrap(),
            b"whole"
        );
        // Without a length nothing is written.
        request.length = None;
        assert_eq!(
            folder
                .answer(&request, "one/table.tsv", &mut &b"half"[..])
                .status,
            411
        );
    }

    #[test]
    fn no_name_leads_out_of_the_folder() {
        let scratch = tempfile::tempdir().unwrap();
        fs::write(scratch.path().join("outside.txt"), b"not of the folder").unwrap();
        let folder = Folder::open(&scratch.path().join("kept")).unwrap();
        for name in [
            "../outside.txt",
            "one/../../outside.txt",
            "one//two",
            ".hidden",
            "one/.part-1-1",
            "one\\two",
            "one/\u{7}",
            "/etc/passwd",
        ] {
            for method in ["GET", "PUT", "DELETE"] {
                assert_eq!(asked(&folder, method, name, b"x").0, 400, "{method} {name}");
            }
        }
        assert_eq!(
            asked(
                &folder,
                "PUT",
                "a/".repeat(DEEPEST).trim_end_matches('/'),
                b"x"
            )
            .0,
            204
        );
        assert_eq!(
            asked(&folder, "PUT", &format!("{}b", "a/".repeat(DEEPEST)), b"x").0,
            400
        );
        assert_eq!(
            asked(&folder, "PUT", &"n".repeat(LONGEST_NAME + 1), b"x").0,
            400
        );
        assert_eq!(
            fs::read(scratch.path().join("outside.txt")).unwrap(),
            b"not of the folder"
        );

        // A link in the folder is not followed, whatever it points to.
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(scratch.path(), scratch.path().join("kept/link")).unwrap();
            assert_eq!(asked(&folder, "GET", "link/outside.txt", b"").0, 403);
            assert_eq!(asked(&folder, "PUT", "link/new.txt", b"x").0, 403);
            assert_eq!(asked(&folder, "GET", "link/", b"").0, 403);
            assert!(!scratch.path().join("new.txt").exists());
            // Nor is it removed through the page.
            assert_eq!(asked(&folder, "DELETE", "link", b"").0, 403);
            assert!(scratch.path().join("outside.txt").exists());
        }
    }

    /// The names the folder takes are those of the shared cases, which
    /// the page is held to as well.
    #[test]
    fn a_plain_name_is_one_of_the_shared_cases() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/names/names.json");
        let cases: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
        let names = cases["names"].as_array().unwrap();
        assert!(names.len() >= 30);
        for case in names {
            let name = case["name"].as_str().unwrap();
            assert_eq!(
                is_plain_name(name),
                case["plain"].as_bool().unwrap(),
                "{name:?}: {}",
                case["why"]
            );
        }
    }

    /// A name below a file is no file and no folder: it is not there to
    /// read or remove, and nothing can be written there.
    #[test]
    fn a_name_below_a_file_is_not_there() {
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        assert_eq!(asked(&folder, "PUT", "one/table.tsv", b"whole").0, 204);
        for inside in ["one/table.tsv/", "one/table.tsv/x", "one/table.tsv/x/"] {
            let (status, said) = asked(&folder, "GET", inside, b"");
            assert_eq!(status, 404, "{inside}");
            assert!(
                !String::from_utf8_lossy(&said).contains("os error"),
                "{inside}"
            );
        }
        assert_eq!(asked(&folder, "DELETE", "one/table.tsv/x", b"").0, 204);
        let (status, said) = asked(&folder, "PUT", "one/table.tsv/x", b"x");
        assert_eq!(status, 409, "{}", String::from_utf8_lossy(&said));
        assert_eq!(asked(&folder, "PUT", "one", b"x").0, 409);
        assert_eq!(
            fs::read(scratch.path().join("one/table.tsv")).unwrap(),
            b"whole"
        );
        assert_eq!(fs::read_dir(scratch.path().join("one")).unwrap().count(), 1);
    }

    /// What a stopped server left of a file is removed: all of it at the
    /// start, and when a file is written beside it, what has not changed
    /// for longer than any write waits. A file being written now is left
    /// alone.
    #[test]
    fn files_left_half_written_are_removed() {
        let scratch = tempfile::tempdir().unwrap();
        let below = scratch.path().join("one/files");
        fs::create_dir_all(&below).unwrap();
        let old = SystemTime::now() - STALE - Duration::from_secs(5);
        let left = |name: &str, modified: SystemTime| {
            let path = below.join(name);
            fs::write(&path, b"half").unwrap();
            fs::File::options()
                .write(true)
                .open(&path)
                .unwrap()
                .set_modified(modified)
                .unwrap();
            path
        };
        let stale = left(".part-19849-0", old);
        let just_left = left(".part-19850-0", SystemTime::now());
        let kept = left(".partly-mine.tsv", old);
        let folder = Folder::open(scratch.path()).unwrap();
        assert!(!stale.exists() && !just_left.exists() && kept.exists());
        // Written beside a file left by a server stopped since, and one being written.
        let again = left(".part-19851-0", old);
        let writing = left(".part-19852-0", SystemTime::now());
        assert_eq!(asked(&folder, "PUT", "one/files/table.tsv", b"x").0, 204);
        assert!(!again.exists() && writing.exists());
        fs::remove_file(&writing).unwrap();
        assert_eq!(
            asked(&folder, "GET", "one/files/", b"").1,
            br#"["table.tsv"]"#
        );
    }

    #[test]
    fn the_page_is_told_where_its_analyses_are_kept() {
        let index = "<html><head><title>page</title></head><body></body></html>";
        assert_eq!(
            noted(index, "/data/plates & \"more\"").unwrap(),
            "<html><head><title>page</title><meta name=\"immunediscover-workdir\" content=\"/data/plates &amp; &quot;more&quot;\">\n</head><body></body></html>"
        );
        assert_eq!(noted("<p>no head</p>", "/data"), None);
    }

    #[test]
    fn a_folder_that_cannot_be_used_is_named() {
        let scratch = tempfile::tempdir().unwrap();
        fs::write(scratch.path().join("file"), b"").unwrap();
        let error = Folder::open(&scratch.path().join("file/below"))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("--workdir") && error.contains("file"),
            "{error}"
        );
    }

    /// A folder belongs to one server: a second one is refused before it
    /// removes anything, and names the process of the first. When the
    /// first has stopped, the folder can be used again.
    #[test]
    fn a_folder_is_kept_by_one_server_at_a_time() {
        let scratch = tempfile::tempdir().unwrap();
        let first = Folder::open(scratch.path()).unwrap();
        let writing = scratch.path().join(".part-1-0");
        fs::write(&writing, b"half").unwrap();
        let refused = Folder::open(scratch.path()).unwrap_err().to_string();
        assert!(
            refused.contains(&format!(
                "(--workdir): another immunediscover serve (process {}) keeps its analyses in this folder",
                std::process::id()
            )),
            "{refused}"
        );
        assert!(writing.exists());
        assert_eq!(asked(&first, "GET", "", b"").1, b"[]");
        drop(first);
        assert!(!scratch.path().join(LOCK).exists());
        let _again = Folder::open(scratch.path()).unwrap();
        assert!(!writing.exists());
    }
}
