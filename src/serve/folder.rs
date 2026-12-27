//! A folder of the serving computer that the page keeps its analyses in
//! (`immunediscover serve --work-dir`).
//!
//! The page lists, reads, writes and removes files below the folder
//! through addresses that begin with [`ADDRESS`]. Unlike the page, this
//! touches the disk, so every request is checked twice: that it comes
//! from the page itself ([`super::access`]), and that the name it gives
//! lies inside the folder and is a plain name ([`is_plain_name`]).
//!
//! Browsers ask for many things at once, and each of them happens as a
//! whole or not at all. A file is written under a hidden name and
//! renamed when it is whole; a folder that is deleted is renamed to a
//! hidden name first, and removed then. The changes themselves (making
//! the folders of a file, giving it its name, taking something away)
//! are made one after the other ([`Folder::changing`]). What a stopped
//! server left under a hidden name is removed when the server starts.
//!
//! A small file is given with a tag made from its content (`ETag`). Who
//! writes it anew can name the tag of the file that was read
//! (`If-Match`), or say that there was none (`If-None-Match: *`): when
//! something else is there by now, nothing is written, and the answer is
//! 412. So of two browsers that change one analysis at the same moment
//! neither writes over what the other did.
//!
//! A folder belongs to one server: the server holds its lock ([`LOCK`],
//! the number of its process) for as long as it runs, and a second
//! server on the folder is refused before it touches anything.

use std::borrow::Cow;
use std::fs;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, MutexGuard, PoisonError};

use super::fingerprint::fingerprint;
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

/// The largest file that is given with a tag. The description of an
/// analysis (`analysis.json`) is far smaller; the tables, which are
/// written once and never anew, are sent without being read twice.
const LARGEST_TAGGED: u64 = 4 * 1024 * 1024;

/// The longest name a file or folder may have, in bytes.
pub const LONGEST_NAME: usize = 255;
/// How deep below the folder a file may lie.
pub const DEEPEST: usize = 8;

/// The beginning of the names files have while they are written.
const PART: &str = ".part-";
/// The beginning of the names folders have while they are removed.
const DELETED: &str = ".immunediscover-deleted-";
/// The lock of the folder, held by the server that keeps its analyses
/// there. A hidden name: the page neither lists nor writes it.
pub const LOCK: &str = ".serve.lock";

/// Counts the hidden names that were given, so that no two are the same.
static HIDDEN: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
pub struct Folder {
    /// The folder, without links on the way to it.
    root: PathBuf,
    /// See [`Folder::changing`].
    changes: Mutex<()>,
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
                "{} (--work-dir): the folder for the analyses cannot be used: {}",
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
                    "{} (--work-dir): another immunediscover serve{} keeps its analyses in this folder, and holds its lock {}. Stop that server first, or give this one another --work-dir; if no such server is running, remove {}",
                    path.display(),
                    process_named(owner),
                    locked.display(),
                    locked.display()
                )))
            }
            Err(Refused::NoLock) => {
                return Err(Error::invalid(format!(
                    "{} (--work-dir): the server keeps its lock under {}, and what lies there is no lock of immunediscover. Move it away, or give the server another --work-dir",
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
        sweep(&root, 0);
        Ok(Folder {
            root,
            changes: Mutex::new(()),
            _lock: lock,
        })
    }

    /// Held for a change of what lies in the folder, so that the changes
    /// are made one after the other: what one finds stays as it is until
    /// it has made its own. None takes longer than a moment: a file
    /// arrives before, and what was taken away is removed after.
    fn changing(&self) -> MutexGuard<'_, ()> {
        self.changes.lock().unwrap_or_else(PoisonError::into_inner)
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
            Asked::Read(place) => match Found::at(&place) {
                Ok(Some(Found { content, tag })) => {
                    let mut given = http::given("application/octet-stream", content);
                    given.headers.extend(tag.map(|tag| ("ETag", tag)));
                    given
                }
                Ok(None) => http::said(404, "There is no such file."),
                Err(error) => failed("The file cannot be read", error),
            },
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
                match self.write(&place, request, &mut content.take(length), length) {
                    Ok(tag) => {
                        let mut done = http::done();
                        done.headers.extend(tag.map(|tag| ("ETag", tag)));
                        done
                    }
                    Err(Unwritten::Short(arrived)) => http::said(
                        400,
                        &format!("The file broke off: {arrived} of its {length} bytes arrived. Nothing was written."),
                    ),
                    Err(Unwritten::Slow) => http::said(
                        408,
                        "The file arrived too slowly. Nothing was written.",
                    ),
                    Err(Unwritten::Other) => http::said(
                        412,
                        "The file is not the one that was to be replaced: it was written or deleted since. Nothing was written.",
                    ),
                    Err(Unwritten::Deleted) => http::said(
                        409,
                        "The folder of the file was deleted while the file arrived. Nothing was written.",
                    ),
                    Err(Unwritten::Disk(error)) => failed("The file could not be written", error),
                }
            }
            Asked::Remove(place) => match self.remove(&place) {
                Ok(()) => http::done(),
                Err(error) => failed("It could not be removed", error),
            },
        }
    }

    /// Write `content`, which must be `length` bytes, to `place`, where
    /// the file that lies there is one that `request` means to replace.
    /// The file appears under its name only when it is whole; one that
    /// is not written leaves the one that was there, and nothing of its
    /// own. Gives the tag of the file when the request asked for the
    /// comparison: who gets one knows that it was made.
    fn write(
        &self,
        place: &Path,
        request: &Request,
        content: &mut impl Read,
        length: u64,
    ) -> std::result::Result<Option<String>, Unwritten> {
        let (partial, mut file) = self.begin(place).map_err(Unwritten::Disk)?;
        let written = receive(content, length, &mut file).and_then(|()| {
            let tag = if request.replaces.is_some() || request.has.is_some() {
                let arrived = Found::at(&partial).map_err(Unwritten::Disk)?;
                arrived.and_then(|found| found.tag)
            } else {
                None
            };
            self.put_in_place(&partial, place, request).map(|()| tag)
        });
        if written.is_err() {
            self.discard(&partial);
        }
        written
    }

    /// The hidden file that is to become the one at `place`, with the
    /// folders it needs.
    fn begin(&self, place: &Path) -> io::Result<(PathBuf, fs::File)> {
        let _changing = self.changing();
        if let Some(folder) = place.parent() {
            fs::create_dir_all(folder)?;
        }
        let partial = hidden_beside(place, PART);
        let file = fs::File::create(&partial)?;
        Ok((partial, file))
    }

    /// Give the file `partial`, which has arrived whole, the name
    /// `place`, unless something else lies there than `request` says.
    fn put_in_place(
        &self,
        partial: &Path,
        place: &Path,
        request: &Request,
    ) -> std::result::Result<(), Unwritten> {
        let _changing = self.changing();
        let there = match (&request.replaces, &request.has) {
            (None, None) => None,
            _ => Found::at(place).map_err(Unwritten::Disk)?,
        };
        let is_there = |tags: &String| {
            there
                .as_ref()
                .is_some_and(|there| http::names_tag(tags, there.tag.as_deref()))
        };
        if !request.replaces.as_ref().is_none_or(is_there)
            || request.has.as_ref().is_some_and(is_there)
        {
            return Err(Unwritten::Other);
        }
        fs::rename(partial, place).map_err(|error| match error.kind() {
            io::ErrorKind::NotFound => Unwritten::Deleted,
            _ => Unwritten::Disk(error),
        })
    }

    /// Remove the hidden file of a write that came to nothing, and the
    /// folders above it that are empty without it.
    fn discard(&self, partial: &Path) {
        let _changing = self.changing();
        let _ = fs::remove_file(partial);
        for folder in partial.ancestors().skip(1) {
            if folder == self.root || fs::remove_dir(folder).is_err() {
                break;
            }
        }
    }

    /// Take away the file or folder at `place`; one that is not there is
    /// no error. A folder is gone at once with all it holds, also for a
    /// file that is on its way there, and is removed from the disk then.
    fn remove(&self, place: &Path) -> io::Result<()> {
        let hidden = hidden_beside(place, DELETED);
        {
            let _changing = self.changing();
            match fs::symlink_metadata(place) {
                Ok(found) if found.is_dir() => fs::rename(place, &hidden)?,
                Ok(_) => return fs::remove_file(place),
                Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(()),
                Err(error) => return Err(error),
            }
        }
        if let Err(error) = fs::remove_dir_all(&hidden) {
            eprintln!(
                "immunediscover serve: {} was deleted, and what it held still takes space, in {}: {}. The next start of the server removes it.",
                place.display(),
                hidden.display(),
                crate::error::describe_io(&error)
            );
        }
        Ok(())
    }
}

/// A file of the folder, as it was when it was opened: a file that takes
/// its place later does not change it.
struct Found {
    content: Content<'static>,
    /// What tells its content from any other; none for a file larger
    /// than [`LARGEST_TAGGED`].
    tag: Option<String>,
}

impl Found {
    /// The file at `place`, or none when there is no file of that name.
    fn at(place: &Path) -> io::Result<Option<Found>> {
        let mut file = match fs::File::open(place) {
            Ok(file) => file,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error),
        };
        let found = file.metadata()?;
        if !found.is_file() {
            return Ok(None);
        }
        if found.len() > LARGEST_TAGGED {
            return Ok(Some(Found {
                content: Content::OnDisk(file, found.len()),
                tag: None,
            }));
        }
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)?;
        let tag = format!("\"{:x}-{:016x}\"", bytes.len(), fingerprint(&bytes));
        Ok(Some(Found {
            content: Content::Held(Cow::Owned(bytes)),
            tag: Some(tag),
        }))
    }
}

/// A name of its own beside `place` that the page neither lists nor asks
/// for, beginning with `kind`.
fn hidden_beside(place: &Path, kind: &str) -> PathBuf {
    place.with_file_name(format!(
        "{kind}{}-{}",
        std::process::id(),
        HIDDEN.fetch_add(1, Ordering::Relaxed)
    ))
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
    /// Something else lies there than the writer means to replace.
    Other,
    /// Its folder was deleted meanwhile, and what had arrived with it.
    Deleted,
    /// The disk did not take it.
    Disk(io::Error),
}

/// Write `content`, which must be `length` bytes, into `file`, down to
/// the disk.
fn receive(
    content: &mut impl Read,
    length: u64,
    file: &mut fs::File,
) -> std::result::Result<(), Unwritten> {
    let copied = io::copy(content, file).map_err(|error| match error.kind() {
        io::ErrorKind::TimedOut | io::ErrorKind::WouldBlock => Unwritten::Slow,
        _ => Unwritten::Disk(error),
    })?;
    if copied != length {
        return Err(Unwritten::Short(copied));
    }
    file.sync_all().map_err(Unwritten::Disk)
}

/// Remove what a stopped server left under hidden names, in `place` and
/// the folders below it down to [`DEEPEST`] (`depth` is how deep `place`
/// lies): files it was writing, and folders it was removing. No link is
/// followed.
fn sweep(place: &Path, depth: usize) {
    let Ok(entries) = fs::read_dir(place) else {
        return;
    };
    for entry in entries.flatten() {
        let Ok(kind) = entry.file_type() else {
            continue;
        };
        let name = entry.file_name();
        let begins_with = |hidden: &str| name.to_string_lossy().starts_with(hidden);
        if kind.is_dir() && begins_with(DELETED) {
            let _ = fs::remove_dir_all(entry.path());
        } else if kind.is_dir() && depth < DEEPEST {
            sweep(&entry.path(), depth + 1);
        } else if kind.is_file() && begins_with(PART) {
            let _ = fs::remove_file(entry.path());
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

    /// What a stopped server left of files it was writing and folders it
    /// was removing is removed at the start, and nothing else is.
    #[test]
    fn what_a_stopped_server_left_is_removed_at_the_start() {
        let scratch = tempfile::tempdir().unwrap();
        let below = scratch.path().join("one/files");
        fs::create_dir_all(&below).unwrap();
        let deleted = scratch.path().join(format!("{DELETED}19849-3"));
        fs::create_dir_all(deleted.join("files")).unwrap();
        fs::write(deleted.join("files/table.tsv"), b"whole").unwrap();
        for name in [".part-19849-0", ".partly-mine.tsv", "table.tsv"] {
            fs::write(below.join(name), b"half").unwrap();
        }
        let folder = Folder::open(scratch.path()).unwrap();
        assert!(!deleted.exists() && !below.join(".part-19849-0").exists());
        assert!(below.join(".partly-mine.tsv").exists());
        assert_eq!(
            asked(&folder, "GET", "one/files/", b"").1,
            br#"["table.tsv"]"#
        );
    }

    /// A file that is arriving is let be by the files that are written
    /// beside it, also when the clock of the computer was put forward or
    /// the computer slept meanwhile.
    #[test]
    fn a_file_that_is_arriving_is_left_alone_however_old_it_looks() {
        /// Content that has something done before its second half.
        struct Halved<F: FnMut()>(Vec<&'static [u8]>, F);
        impl<F: FnMut()> Read for Halved<F> {
            fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
                let Some(piece) = self.0.pop() else {
                    return Ok(0);
                };
                if self.0.is_empty() {
                    self.1();
                }
                into[..piece.len()].copy_from_slice(piece);
                Ok(piece.len())
            }
        }
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        let meanwhile = || {
            let arriving = fs::read_dir(scratch.path().join("one"))
                .unwrap()
                .map(|entry| entry.unwrap().path())
                .find(|path| path.to_string_lossy().contains(PART))
                .unwrap();
            let long_ago = std::time::SystemTime::now() - std::time::Duration::from_secs(7200);
            let file = fs::File::options().write(true).open(arriving).unwrap();
            file.set_modified(long_ago).unwrap();
            assert_eq!(asked(&folder, "PUT", "one/other.tsv", b"x").0, 204);
        };
        let mut request = asking("PUT", "workdir/one/table.tsv");
        request.length = Some(8);
        let content = &mut Halved(vec![b"half", b"half"], meanwhile);
        let answer = folder.answer(&request, "one/table.tsv", content);
        assert_eq!(answer.status, 204, "{answer:?}");
        assert_eq!(
            fs::read(scratch.path().join("one/table.tsv")).unwrap(),
            b"halfhalf"
        );
    }

    /// The tag of a file says what it holds. A writer that names it, or
    /// says that there is no file, writes only where that is so; a large
    /// file has no tag, and is there all the same.
    #[test]
    fn a_file_is_replaced_only_where_it_is_the_one_that_was_meant() {
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        let name = "one/analysis.json";
        let tag_of = |answer: &Answer<'_>| {
            let found = answer.headers.iter().find(|(name, _)| *name == "ETag");
            found.map(|(_, tag)| tag.clone())
        };
        let read = |name: &str| {
            tag_of(&folder.answer(
                &asking("GET", &format!("workdir/{name}")),
                name,
                &mut io::empty(),
            ))
        };
        let put = |content: &[u8], replaces: Option<&str>, has: Option<&str>| {
            let mut request = asking("PUT", "workdir/one/analysis.json");
            request.length = Some(content.len() as u64);
            request.replaces = replaces.map(str::to_string);
            request.has = has.map(str::to_string);
            let answer = folder.answer(&request, name, &mut &content[..]);
            (answer.status, tag_of(&answer))
        };
        // A file that is not there has no tag, and is replaced by none.
        assert_eq!(put(b"{}", Some("*"), None), (412, None));
        assert_eq!(put(b"{}", Some("\"2-0\""), None), (412, None));
        assert!(!scratch.path().join("one").exists());
        let (status, first) = put(b"{}", None, Some("*"));
        assert_eq!((status, &first), (204, &read(name)));
        let first = first.unwrap();
        assert_eq!(put(b"{1}", None, Some("*")), (412, None));
        // The one that was read, also among others and marked as weak on the way.
        let (status, second) = put(b"{2}", Some(&format!("\"x\", W/{first}")), None);
        assert_eq!((status, &second), (204, &read(name)));
        assert_ne!(second.as_ref(), Some(&first));
        assert_eq!(put(b"{3}", Some(&first), None), (412, None));
        assert_eq!(asked(&folder, "GET", name, b"").1, b"{2}");
        // The same content again is the same file.
        assert_eq!(put(b"{}", Some("*"), None), (204, Some(first)));
        // Who says nothing replaces what is there, and is given no tag.
        assert_eq!(put(b"{4}", None, None), (204, None));

        let large = vec![b'x'; LARGEST_TAGGED as usize + 1];
        fs::write(scratch.path().join(name), &large).unwrap();
        assert_eq!(read(name), None);
        assert_eq!(put(b"{5}", None, Some("*")), (412, None));
        assert!(asked(&folder, "GET", name, b"").1 == large);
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
            error.contains("--work-dir") && error.contains("file"),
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
                "(--work-dir): another immunediscover serve (process {}) keeps its analyses in this folder",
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
