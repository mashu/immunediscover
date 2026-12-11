//! A folder of the serving computer that the page keeps its analyses in
//! (`immunediscover serve --workdir`).
//!
//! The page lists, reads, writes and removes files below the folder
//! through addresses that begin with [`ADDRESS`]. Unlike the page, this
//! touches the disk, so every request is checked twice: that it comes
//! from the page itself, and that the name it gives lies inside the
//! folder.

use std::borrow::Cow;
use std::fs;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use super::http::{self, Answer, Content, Request};
use crate::error::{Error, Result};

/// Where the folder is in the addresses of the page: `workdir/a/b.tsv`
/// is the file `a/b.tsv` of the folder, `workdir/a/` what `a` holds.
pub const ADDRESS: &str = "workdir/";

/// The name of the page's note in `index.html` that says where its
/// analyses are kept.
pub const NOTE: &str = "immunediscover-workdir";

/// The largest file that is taken. The page sends no larger one
/// (`LARGEST_SERVED` in `web/js/kept.js`).
pub const LARGEST_FILE: u64 = 500 * 1024 * 1024;

/// The longest name a file or folder may have.
const LONGEST_NAME: usize = 255;
/// How deep below the folder a file may lie.
const DEEPEST: usize = 8;

/// Counts the files being written, so that no two share a name.
static WRITING: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
pub struct Folder {
    /// The folder, without links on the way to it.
    root: PathBuf,
}

/// What a request asks of the folder.
#[derive(Debug, PartialEq, Eq)]
enum Asked {
    List(PathBuf),
    Read(PathBuf),
    Write(PathBuf),
    Remove(PathBuf),
}

impl Folder {
    /// The folder at `path`, made when it is not there.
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
        // Tried now, not when the first analysis is to be kept.
        let probe = root.join(format!(".part-{}-probe", std::process::id()));
        fs::write(&probe, b"").map_err(cannot)?;
        let _ = fs::remove_file(&probe);
        Ok(Folder { root })
    }

    /// The folder as it is shown to people.
    pub fn shown(&self) -> String {
        self.root.display().to_string()
    }

    /// Why a request is not answered, or none when it may be. A request
    /// must come from the page this server sent: a page of another site
    /// that is open in the same browser must not reach the folder.
    /// `local_only` says that the server listens on this computer alone;
    /// its address then has one of three names, and a request that uses
    /// another was led here by a foreign name.
    pub fn refusal(&self, request: &Request, local_only: bool) -> Option<Answer<'static>> {
        let refused = || {
            Some(http::said(
                403,
                "The folder for the analyses is open to the page of this server only, at the address the server printed.",
            ))
        };
        let Some(host) = request.host.as_deref() else {
            return refused();
        };
        if local_only {
            let name = match host.strip_prefix('[') {
                Some(rest) => rest.split(']').next().unwrap_or_default(),
                None => host.split(':').next().unwrap_or_default(),
            };
            if !matches!(name, "localhost" | "127.0.0.1" | "::1") {
                return refused();
            }
        }
        if let Some(origin) = request.origin.as_deref() {
            if origin != format!("http://{host}") {
                return refused();
            }
        }
        if let Some(site) = request.site.as_deref() {
            if !matches!(site, "same-origin" | "none") {
                return refused();
            }
        }
        None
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
        let mut place = self.root.clone();
        let mut depth = 0;
        for name in names.split('/').filter(|_| !names.is_empty()) {
            depth += 1;
            if !is_plain_name(name) || depth > DEEPEST {
                return Err(http::said(
                    400,
                    "This is no name for a file of an analysis.",
                ));
            }
            // A link could lead out of the folder: none is followed.
            if fs::symlink_metadata(&place).is_ok_and(|found| found.file_type().is_symlink()) {
                return Err(http::said(
                    403,
                    "A link in the folder for the analyses is not followed.",
                ));
            }
            place.push(name);
        }
        if fs::symlink_metadata(&place).is_ok_and(|found| found.file_type().is_symlink()) {
            return Err(http::said(
                403,
                "A link in the folder for the analyses is not followed.",
            ));
        }
        match (request.method.as_str(), listing) {
            ("GET", true) => Ok(Asked::List(place)),
            ("GET", false) => Ok(Asked::Read(place)),
            ("PUT", false) => Ok(Asked::Write(place)),
            ("DELETE", _) if depth > 0 => Ok(Asked::Remove(place)),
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
                &format!("{what}: {}", crate::error::describe_io(&error)),
            )
        };
        match asked {
            Asked::List(place) => match names_in(&place) {
                Ok(names) => http::given(
                    "application/json",
                    Content::Held(Cow::Owned(
                        serde_json::json!(names).to_string().into_bytes(),
                    )),
                ),
                Err(error) if error.kind() == io::ErrorKind::NotFound => {
                    http::said(404, "There is no such folder.")
                }
                Err(error) => failed("The folder cannot be read", error),
            },
            Asked::Read(place) => {
                match fs::File::open(&place).and_then(|file| Ok((file.metadata()?, file))) {
                    Ok((found, file)) if found.is_file() => http::given(
                        "application/octet-stream",
                        Content::OnDisk(file, found.len()),
                    ),
                    Ok(_) => http::said(404, "There is no such file."),
                    Err(error) if error.kind() == io::ErrorKind::NotFound => {
                        http::said(404, "There is no such file.")
                    }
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
                match write(&place, &mut content.take(length), length) {
                    Ok(()) => http::done(),
                    Err(error) => failed("The file could not be written", error),
                }
            }
            Asked::Remove(place) => {
                let removed = match fs::symlink_metadata(&place) {
                    Ok(found) if found.is_dir() => fs::remove_dir_all(&place),
                    Ok(_) => fs::remove_file(&place),
                    // Not there: nothing to remove.
                    Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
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

/// Whether `name` names one file or folder and nothing else: no way up
/// or down, nothing hidden, nothing a terminal would stumble over.
fn is_plain_name(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= LONGEST_NAME
        && !name.starts_with('.')
        && !name
            .chars()
            .any(|letter| letter.is_control() || matches!(letter, '/' | '\\'))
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

/// Write `content`, which must be `length` bytes, to `place`. The file
/// appears under its name only when it is whole: a file that broke off
/// on the way leaves the one that was there.
fn write(place: &Path, content: &mut impl Read, length: u64) -> io::Result<()> {
    let folder = place.parent().unwrap_or(place);
    fs::create_dir_all(folder)?;
    let partial = folder.join(format!(
        ".part-{}-{}",
        std::process::id(),
        WRITING.fetch_add(1, Ordering::Relaxed)
    ));
    let written = fs::File::create(&partial).and_then(|mut file| {
        let copied = io::copy(content, &mut file)?;
        if copied != length {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("{copied} of {length} bytes arrived"),
            ));
        }
        file.sync_all()
    });
    match written.and_then(|()| fs::rename(&partial, place)) {
        Ok(()) => Ok(()),
        Err(error) => {
            let _ = fs::remove_file(&partial);
            Err(error)
        }
    }
}

/// `index.html` with the note that tells the page where its analyses
/// are kept, or none when it has no head to put the note in.
pub fn noted(index: &str, shown: &str) -> Option<String> {
    let escaped = shown
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;");
    let at = index.find("</head>")?;
    Some(format!(
        "{}<meta name=\"{NOTE}\" content=\"{escaped}\">\n{}",
        &index[..at],
        &index[at..]
    ))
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
        assert_eq!(
            folder
                .answer(&request, "one/table.tsv", &mut &b"half"[..])
                .status,
            500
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
            500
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

    #[test]
    fn only_the_page_of_the_server_reaches_the_folder() {
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        let from =
            |host: Option<&str>, origin: Option<&str>, site: Option<&str>, local_only: bool| {
                let mut request = asking("PUT", "workdir/one/table.tsv");
                request.host = host.map(str::to_string);
                request.origin = origin.map(str::to_string);
                request.site = site.map(str::to_string);
                folder
                    .refusal(&request, local_only)
                    .map(|answer| answer.status)
            };
        // The page itself, under each name of this computer.
        assert_eq!(
            from(
                Some("localhost:8765"),
                Some("http://localhost:8765"),
                Some("same-origin"),
                true
            ),
            None
        );
        assert_eq!(
            from(
                Some("127.0.0.1:8765"),
                Some("http://127.0.0.1:8765"),
                None,
                true
            ),
            None
        );
        assert_eq!(from(Some("[::1]:8765"), None, Some("none"), true), None);
        // A page of another site, open in the same browser.
        assert_eq!(
            from(
                Some("localhost:8765"),
                Some("https://elsewhere.example"),
                Some("cross-site"),
                true
            ),
            Some(403)
        );
        assert_eq!(
            from(Some("localhost:8765"), None, Some("cross-site"), true),
            Some(403)
        );
        assert_eq!(
            from(Some("localhost:8765"), Some("null"), None, true),
            Some(403)
        );
        // A foreign name that was pointed at this computer.
        assert_eq!(
            from(
                Some("elsewhere.example:8765"),
                Some("http://elsewhere.example:8765"),
                Some("same-origin"),
                true
            ),
            Some(403)
        );
        assert_eq!(from(None, None, None, true), Some(403));
        // Served to other computers, the server has the names they call it by.
        assert_eq!(
            from(
                Some("server.lab:8765"),
                Some("http://server.lab:8765"),
                Some("same-origin"),
                false
            ),
            None
        );
        assert_eq!(
            from(
                Some("server.lab:8765"),
                Some("http://elsewhere.example"),
                None,
                false
            ),
            Some(403)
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
}
