//! The web app from this program: `immunediscover serve`.
//!
//! A released program carries the page of the web app as it was when the
//! program was built ([`page`]). Served from the computer it runs on, the
//! page works without the internet and is of the same version as the
//! program. The analyses still run in the browser.

pub mod access;
mod fingerprint;
pub mod folder;
pub mod http;
pub mod page;

use std::io::{self, Cursor, Read, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::path::PathBuf;
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

use crate::error::{Error, Result};
use access::Reach;
use folder::Folder;
use page::File;

/// This computer alone.
pub const DEFAULT_HOST: &str = "127.0.0.1";
/// One port for every run: a browser keeps the analyses of every address apart.
pub const DEFAULT_PORT: u16 = 8765;

/// How long a browser may take to send the head of a request, and to
/// send or take the next piece of a file.
const PATIENCE: Duration = Duration::from_secs(30);

/// What the server allows the browsers that connect to it.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// How long the head of a request may take to arrive, and how long
    /// the server waits for the next piece of a file it reads or sends.
    pub patience: Duration,
    /// How slowly a file may arrive at most, in bytes per second: a file
    /// of `n` bytes has the patience and `n` divided by this to arrive.
    pub slowest: u64,
    /// How many connections are answered at once. Further browsers wait
    /// until one of them ends.
    pub connections: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            patience: PATIENCE,
            // 500 MB in a little over four hours.
            slowest: 32 * 1024,
            connections: connections_for(open_files_allowed()),
        }
    }
}

/// The most connections that are answered at once. A browser opens six
/// connections to a server at most.
const MOST_CONNECTIONS: usize = 64;

/// The files a connection holds open at once at most: its own, the file
/// that arrives, and the file it replaces, which is read to be compared
/// (`folder.rs`).
const FILES_OF_A_CONNECTION: u64 = 3;

/// The files the server keeps open beside its connections: the standard
/// streams, the address it listens on, the lock of its folder, and the
/// folders that are open while one is removed.
const FILES_OF_THE_SERVER: u64 = 16;

/// How many connections are answered at once when the process may hold
/// `allowed` files open: as many as leave every one of them room for the
/// files it opens, so that no request fails for want of one and no
/// connection waits to be accepted while places seem free. One at least.
fn connections_for(allowed: u64) -> usize {
    let room = allowed.saturating_sub(FILES_OF_THE_SERVER) / FILES_OF_A_CONNECTION;
    usize::try_from(room).map_or(MOST_CONNECTIONS, |room| room.clamp(1, MOST_CONNECTIONS))
}

/// How many files the process may hold open (`ulimit -n`).
fn open_files_allowed() -> u64 {
    #[cfg(unix)]
    {
        rustix::process::getrlimit(rustix::process::Resource::Nofile)
            .current
            .unwrap_or(u64::MAX)
    }
    #[cfg(not(unix))]
    {
        u64::MAX
    }
}

/// How long the server waits before it accepts again when accepting a
/// connection failed (for instance when it has no open files left).
const PAUSE: Duration = Duration::from_millis(250);

#[derive(Debug, Clone)]
pub struct Params {
    pub host: String,
    pub port: u16,
    /// A folder of this computer that the page keeps its analyses in,
    /// instead of the storage of each browser.
    pub work_dir: Option<PathBuf>,
}

/// What is served: the page, and the folder for its analyses when there
/// is one.
pub struct Site<'a> {
    pub files: Vec<File<'a>>,
    pub folder: Option<Folder>,
    /// The names of the server that browsers may use.
    pub reach: Reach,
    pub limits: Limits,
}

/// Serve the page until the program is stopped.
pub fn run(params: &Params, version: &str) -> Result<()> {
    let files = page::built_in().ok_or_else(|| {
        Error::invalid(
            "this immunediscover was built without the web app, so it has no page to open. \
             The programs of a release carry it. Built from the sources, the page comes in \
             with: scripts/web-app.sh build, then cargo build --release --features serve",
        )
    })?;
    let folder = params.work_dir.as_deref().map(Folder::open).transpose()?;
    // The page learns from notes in it which version it is, and where its
    // analyses are kept.
    let of_page = version_of(files, crate::io::record::BUILD);
    let shown = folder.as_ref().map(Folder::shown);
    let (index, tag) = with_notes(files, &of_page, shown.as_deref())?;
    let mut files = files.to_vec();
    for file in files.iter_mut().filter(|file| file.path == page::INDEX) {
        *file = File {
            path: page::INDEX,
            body: index.as_bytes(),
            packed: false,
            tag: &tag,
        };
    }
    let listener = listen(&params.host, params.port)?;
    let reach = match listener.local_addr() {
        Ok(bound) => Reach::of(&params.host, bound),
        Err(error) => {
            return Err(Error::invalid(format!(
                "the page cannot be served on {}: {}",
                params.host,
                crate::error::describe_io(&error)
            )))
        }
    };
    let site = Site {
        files,
        folder,
        reach,
        limits: Limits::default(),
    };
    for line in opening(&listener, &params.host, version, site.folder.as_ref()) {
        // The page is served whether or not anybody reads where it is.
        let _ = crate::logging::streams::print_line(&line);
    }
    serve(&listener, &site);
    Ok(())
}

/// The version of the page that is served: the build of the program,
/// and a fingerprint of the name and the tag of every file of the page.
/// A tab of the page compares it with that of the page the server has
/// now before it starts a step (`web/js/current.js`): a tab opened before
/// the program was updated and started again is told to reload, and does
/// not run its code with the files of another build.
fn version_of(files: &[File<'_>], build: &str) -> String {
    let of_files = files.iter().fold(fingerprint::FNV_START, |hash, file| {
        [file.path.as_bytes(), b"\0", file.tag.as_bytes(), b"\0"]
            .iter()
            .fold(hash, |hash, part| fingerprint::fnv(hash, part))
    });
    format!("{build}-{of_files:016x}")
}

/// The page with its notes: which `version` it is, and the folder that
/// keeps its analyses when there is one (`shown`); with a tag that no
/// page with other notes has.
fn with_notes(files: &[File<'_>], version: &str, shown: Option<&str>) -> Result<(String, String)> {
    let broken = || Error::invalid("the page that was built into this program cannot be read");
    let index = files
        .iter()
        .find(|file| file.path == page::INDEX)
        .ok_or_else(broken)?;
    let mut plain = Vec::new();
    if index.packed {
        flate2::read::GzDecoder::new(index.body)
            .read_to_end(&mut plain)
            .map_err(|_| broken())?;
    } else {
        plain.extend_from_slice(index.body);
    }
    let plain = String::from_utf8(plain).map_err(|_| broken())?;
    let mut noted = page::noted(&plain, page::VERSION_NOTE, version).ok_or_else(broken)?;
    if let Some(shown) = shown {
        noted = folder::noted(&noted, shown).ok_or_else(broken)?;
    }
    let of_notes =
        fingerprint::fingerprint(format!("{version}\0{}", shown.unwrap_or("")).as_bytes());
    Ok((noted, format!("{}-{of_notes:016x}", index.tag)))
}

/// Take the address, or say why it cannot be had.
fn listen(host: &str, port: u16) -> Result<TcpListener> {
    TcpListener::bind((host, port)).map_err(|error| {
        let why = match error.kind() {
            std::io::ErrorKind::AddrInUse => format!(
                "port {port} is in use on {host}. If another immunediscover serves the page there, \
                 open that one; otherwise choose another port with --port. The browser keeps the \
                 analyses of every port apart: those kept under one are not shown under another"
            ),
            std::io::ErrorKind::PermissionDenied => {
                format!("this account may not listen on port {port} of {host}. Ports from 1024 on are open to everyone")
            }
            _ => format!(
                "the page cannot be served on {host}, port {port}: {}. --host takes a name or an address of this computer",
                crate::error::describe_io(&error)
            ),
        };
        Error::invalid(why)
    })
}

/// What is said when the page is up: where it is, where its analyses
/// are kept, what to expect when it is opened from another computer, and
/// how to stop.
fn opening(
    listener: &TcpListener,
    host: &str,
    version: &str,
    folder: Option<&Folder>,
) -> Vec<String> {
    let Ok(address) = listener.local_addr() else {
        return vec![format!("immunediscover {version} serves the web app.")];
    };
    let port = address.port();
    let here = format!("http://localhost:{port}/");
    let kept = folder.map(|folder| format!("Analyses are kept in {}", folder.shown()));
    let mut lines = Vec::new();
    if matches!(host, "127.0.0.1" | "localhost") {
        lines.push(format!("immunediscover {version} is open at {here}"));
        lines.extend(kept);
    } else if address.ip().is_loopback() {
        lines.push(format!(
            "immunediscover {version} is open at http://{address}/"
        ));
        lines.extend(kept);
    } else {
        let from_elsewhere = if address.ip().is_unspecified() {
            format!("http://<name or address of this computer>:{port}/")
        } else {
            format!("http://{address}/")
        };
        lines.push(format!(
            "immunediscover {version} is open at {from_elsewhere}"
        ));
        if address.ip().is_unspecified() {
            lines.push(format!("On this computer: {here}"));
        }
        match kept {
            Some(kept) => {
                lines.push(kept);
                lines.push(
                    "Everyone who can reach that address can open, change and delete the analyses in the folder."
                        .to_string(),
                );
                lines.push(
                    "Opened from another computer, the page works on one core: browsers allow more \
                     only on the computer that serves the page."
                        .to_string(),
                );
                lines.push(format!(
                    "To have all cores there, open a tunnel from the other computer: \
                     ssh -L {port}:localhost:{port} <this computer>, then {here}"
                ));
            }
            None => {
                lines.push(
                    "Opened from another computer, the page works on one core and cannot keep analyses: \
                     browsers allow both only on the computer that serves the page."
                        .to_string(),
                );
                lines.push(format!(
                    "To have both there, leave out --host and open a tunnel from the other computer: \
                     ssh -L {port}:localhost:{port} <this computer>, then {here}"
                ));
            }
        }
    }
    lines.push("Press Ctrl+C to stop.".to_string());
    lines
}

/// Answer every browser that comes, each on a thread of its own, as
/// many at once as the limits allow.
pub fn serve(listener: &TcpListener, site: &Site<'_>) {
    serve_from(
        std::iter::repeat_with(|| listener.accept().map(|(stream, _)| stream)),
        site,
        PAUSE,
    );
}

/// The places for connections that are answered at once.
struct Places {
    taken: Mutex<usize>,
    freed: Condvar,
}

impl Places {
    /// Wait until a place is free, and take it.
    fn take(&self, most: usize) {
        let mut taken = self
            .taken
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        while *taken >= most.max(1) {
            taken = self
                .freed
                .wait(taken)
                .unwrap_or_else(|poisoned| poisoned.into_inner());
        }
        *taken += 1;
    }

    fn give_back(&self) {
        let mut taken = self
            .taken
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        *taken = taken.saturating_sub(1);
        self.freed.notify_one();
    }
}

/// A place given back when the connection that took it ends.
struct Taken<'a>(&'a Places);

impl Drop for Taken<'_> {
    fn drop(&mut self) {
        self.0.give_back();
    }
}

/// Answer the connections `incoming` brings until it ends. A connection
/// waits for a free place before it is accepted. When accepting fails,
/// the server says so once and tries again after `pause`.
fn serve_from(
    incoming: impl Iterator<Item = io::Result<TcpStream>>,
    site: &Site<'_>,
    pause: Duration,
) {
    let places = Places {
        taken: Mutex::new(0),
        freed: Condvar::new(),
    };
    let places = &places;
    std::thread::scope(|scope| {
        let mut failing = false;
        let mut incoming = incoming;
        loop {
            places.take(site.limits.connections);
            let taken = Taken(places);
            let Some(arrived) = incoming.next() else {
                break;
            };
            let stream = match arrived {
                Ok(stream) => {
                    failing = false;
                    stream
                }
                Err(error) => {
                    if !failing {
                        eprintln!(
                            "immunediscover serve: a connection could not be accepted ({}); the server tries again. When this repeats, the computer has no open files left for the server: close other programs, or allow more open files (ulimit -n).",
                            crate::error::describe_io(&error)
                        );
                    }
                    failing = true;
                    drop(taken);
                    std::thread::sleep(pause);
                    continue;
                }
            };
            let spawned = std::thread::Builder::new().spawn_scoped(scope, move || {
                let _taken = taken;
                // A browser that went away is no one to tell.
                let _ = answer(stream, site);
            });
            if spawned.is_err() {
                // The connection is closed with the thread that was not made.
                std::thread::sleep(pause);
            }
        }
    });
}

/// Read from a connection until a moment, and no piece later than the
/// patience after the one before it.
struct Paced<'a> {
    stream: &'a TcpStream,
    until: Instant,
    patience: Duration,
    /// How many bytes were read.
    read: u64,
}

impl<'a> Paced<'a> {
    fn new(stream: &'a TcpStream, within: Duration, patience: Duration) -> Self {
        Paced {
            stream,
            until: Instant::now() + within,
            patience,
            read: 0,
        }
    }
}

impl Read for Paced<'_> {
    fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
        let left = self.until.saturating_duration_since(Instant::now());
        if left.is_zero() {
            return Err(io::Error::new(io::ErrorKind::TimedOut, "the time is up"));
        }
        self.stream
            .set_read_timeout(Some(left.min(self.patience)))?;
        let count = (&*self.stream).read(into)?;
        self.read += count as u64;
        Ok(count)
    }
}

fn answer(stream: TcpStream, site: &Site<'_>) -> io::Result<()> {
    let limits = site.limits;
    stream.set_write_timeout(Some(limits.patience))?;
    let mut sending = &stream;
    // The whole head within the patience: a browser sends it at once.
    let read = http::read_head(&mut Paced::new(&stream, limits.patience, limits.patience))?;
    let parsed =
        read.and_then(|(head, arrived)| http::parse(&head).map(|request| (request, arrived)));
    let (request, arrived) = match parsed {
        Ok(parsed) => parsed,
        Err(unreadable) => {
            // A connection on which nothing was asked is closed without a word.
            let Some(answer) = unreadable.answer() else {
                return Ok(());
            };
            noted(None, &answer);
            answer.send(&mut sending, true)?;
            return finish(&stream, None, limits);
        }
    };
    let with_body = request.method.takes_content();
    let content_length = request.length.unwrap_or(0);
    // What arrived with the head, then the rest as it arrives, at the pace allowed.
    let within = limits.patience + Duration::from_secs(content_length / limits.slowest.max(1));
    let mut paced = Paced::new(&stream, within, limits.patience);
    paced.read = arrived.len() as u64;
    let early = arrived.len() as u64;
    let answered = if let Some(refused) = site.reach.refusal(&request) {
        refused
    } else {
        let of_folder = site
            .folder
            .as_ref()
            .zip(request.path.strip_prefix(folder::ADDRESS));
        match of_folder {
            None => http::answer(&request, &site.files),
            Some(_) if !access::from_the_page(&request) => http::said(
                403,
                "The folder for the analyses is open to the page of this server only, at the address the server printed.",
            ),
            Some((folder, inside)) => {
                // A sender that waits for a word gets it, unless what it would send is refused for its size.
                if request.waits && content_length <= folder::LARGEST_FILE {
                    sending.write_all(b"HTTP/1.1 100 Continue\r\n\r\n")?;
                }
                let mut content = Cursor::new(arrived).chain(&mut paced);
                folder.answer(&request, inside, &mut content)
            }
        }
    };
    noted(Some(&request), &answered);
    answered.send(&mut sending, with_body)?;
    // What the request still had to send was not read.
    let unread = content_length.saturating_sub(paced.read.max(early));
    finish(&stream, Some((&mut paced, unread)), limits)
}

/// End a connection after its answer. The rest of what the request
/// sends is read and dropped first, as far as it is not larger than a
/// file may be: a connection closed with content unread is reset, and
/// the browser would not see the answer.
fn finish(
    stream: &TcpStream,
    rest: Option<(&mut Paced<'_>, u64)>,
    limits: Limits,
) -> io::Result<()> {
    stream.shutdown(Shutdown::Write)?;
    match rest {
        Some((content, unread)) if unread <= folder::LARGEST_FILE => {
            let _ = io::copy(&mut content.take(unread), &mut io::sink());
        }
        Some(_) => {}
        None => {
            // What came after a head that was refused: until the sender stops, for a second at most.
            let brief = limits.patience.min(Duration::from_secs(1));
            let _ = io::copy(&mut Paced::new(stream, brief, brief), &mut io::sink());
        }
    }
    Ok(())
}

/// What the server says in its terminal about a request it did not do,
/// or did not do fully: the request, its status and why.
fn noted(request: Option<&http::Request>, answer: &http::Answer<'_>) {
    if answer.status < 400 {
        return;
    }
    let what = match request {
        Some(request) => {
            let method = match &request.method {
                http::Method::Get => "GET",
                http::Method::Head => "HEAD",
                http::Method::Put => "PUT",
                http::Method::Delete => "DELETE",
                http::Method::Other(other) => other.as_str(),
            };
            format!("{method} /{}", request.path)
        }
        None => "a request".to_string(),
    };
    // The page asking for a file that is not there is how it finds out.
    if answer.status == 404 {
        return;
    }
    let why = String::from_utf8_lossy(answer.body.held());
    eprintln!(
        "immunediscover serve: {}",
        printable(&format!("{what}: {} {}", answer.status, why.trim()))
    );
}

/// `text` with the letters that a terminal obeys instead of showing them
/// written as `\u{1b}`. Every page open in a browser can send a request,
/// and its path is said also when the request is refused.
fn printable(text: &str) -> String {
    text.chars()
        .map(|letter| match letter.is_control() {
            true => letter.escape_default().to_string(),
            false => letter.to_string(),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};

    /// The path of a refused request was printed as it was sent: another
    /// site could clear the terminal, set its title or write lines of its
    /// own into it.
    #[test]
    fn a_request_writes_no_codes_into_the_terminal() {
        assert_eq!(
            printable("GET /a\u{1b}[2J\nx\u{7}\u{9b}é 'b': 403"),
            "GET /a\\u{1b}[2J\\nx\\u{7}\\u{9b}é 'b': 403"
        );
    }

    /// What a server on `listener` says to `request`.
    fn asked(address: std::net::SocketAddr, request: &str) -> String {
        let mut stream = TcpStream::connect(address).unwrap();
        stream.write_all(request.as_bytes()).unwrap();
        let mut said = Vec::new();
        stream.read_to_end(&mut said).unwrap();
        String::from_utf8_lossy(&said).into_owned()
    }

    /// A server for a page of one file, with a folder for analyses when
    /// one is given; it runs until the tests end.
    fn serving(folder: Option<Folder>) -> std::net::SocketAddr {
        serving_with(folder, Limits::default())
    }

    fn serving_with(folder: Option<Folder>, limits: Limits) -> std::net::SocketAddr {
        let listener = listen("127.0.0.1", 0).unwrap();
        let address = listener.local_addr().unwrap();
        std::thread::spawn(move || {
            let site = Site {
                files: vec![File {
                    path: "index.html",
                    body: b"<p>the page</p>",
                    packed: false,
                    tag: "aa",
                }],
                folder,
                reach: Reach::ThisComputer,
                limits,
            };
            serve(&listener, &site);
        });
        address
    }

    /// How many files and folders the page has made in the folder: all
    /// but the lock of the server.
    fn kept_in(dir: &std::path::Path) -> usize {
        std::fs::read_dir(dir)
            .unwrap()
            .filter(|entry| entry.as_ref().unwrap().file_name() != folder::LOCK)
            .count()
    }

    /// The status of an answer.
    fn status_of(answer: &str) -> u16 {
        answer
            .split(' ')
            .nth(1)
            .and_then(|status| status.parse().ok())
            .unwrap_or(0)
    }

    /// A head longer than the most that is read is refused whole: what
    /// lies behind the cut is not taken for the file.
    #[test]
    fn a_head_that_is_too_long_writes_nothing() {
        let scratch = tempfile::tempdir().unwrap();
        let address = serving(Some(Folder::open(scratch.path()).unwrap()));
        let host = format!("localhost:{}", address.port());
        let put = |cookie: usize| {
            asked(
                address,
                &format!(
                    "PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: {host}\r\nOrigin: http://{host}\r\nContent-Length: 17\r\nCookie: {}\r\n\r\ndonor\tcount\nD1\t5\n",
                    "S".repeat(cookie)
                ),
            )
        };
        let long = put(20_000);
        assert_eq!(status_of(&long), 431, "{long}");
        assert!(!scratch.path().join("a").exists());
        // A short head with the same file is taken.
        assert_eq!(status_of(&put(2000)), 204);
        assert_eq!(
            std::fs::read(scratch.path().join("a/b.tsv")).unwrap(),
            b"donor\tcount\nD1\t5\n"
        );
        // Nor is a page answered to a head that long.
        let page = asked(
            address,
            &format!(
                "GET / HTTP/1.1\r\nHost: {host}\r\nCookie: {}\r\n\r\n",
                "S".repeat(20_000)
            ),
        );
        assert_eq!(status_of(&page), 431, "{page}");
    }

    /// A request is done only when it arrived whole and in a form the
    /// server reads: a head that broke off and content in chunks change
    /// nothing.
    #[test]
    fn a_request_that_is_not_read_whole_changes_nothing() {
        let scratch = tempfile::tempdir().unwrap();
        let address = serving(Some(Folder::open(scratch.path()).unwrap()));
        let host = format!("localhost:{}", address.port());
        assert_eq!(
            status_of(&asked(address, &format!("PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: {host}\r\nContent-Length: 5\r\n\r\nwhole"))),
            204
        );
        // The head of a DELETE ends before its empty line.
        let mut stream = TcpStream::connect(address).unwrap();
        write!(
            stream,
            "DELETE /workdir/a/b.tsv HTTP/1.1\r\nHost: {host}\r\n"
        )
        .unwrap();
        stream.shutdown(Shutdown::Write).unwrap();
        let mut said = String::new();
        stream.read_to_string(&mut said).unwrap();
        assert_eq!(status_of(&said), 400, "{said}");
        assert_eq!(
            std::fs::read(scratch.path().join("a/b.tsv")).unwrap(),
            b"whole"
        );
        // Content in chunks, with a length beside it.
        let chunked = asked(address, &format!("PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: {host}\r\nContent-Length: 10\r\nTransfer-Encoding: chunked\r\n\r\n5\r\nhello\r\n0\r\n\r\n"));
        assert_eq!(status_of(&chunked), 501, "{chunked}");
        assert_eq!(
            std::fs::read(scratch.path().join("a/b.tsv")).unwrap(),
            b"whole"
        );
        // Two lengths.
        let twice = asked(address, &format!("PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: {host}\r\nContent-Length: 3\r\nContent-Length: 3\r\n\r\nabc"));
        assert_eq!(status_of(&twice), 400, "{twice}");
        assert_eq!(
            std::fs::read(scratch.path().join("a/b.tsv")).unwrap(),
            b"whole"
        );
        // A name the server was not started with, for the page and for the folder.
        let foreign = asked(address, "GET / HTTP/1.1\r\nHost: evil.example\r\n\r\n");
        assert_eq!(status_of(&foreign), 403, "{foreign}");
        assert!(!foreign.contains("the page"), "{foreign}");
        let foreign = asked(
            address,
            "DELETE /workdir/a HTTP/1.1\r\nHost: evil.example\r\n\r\n",
        );
        assert_eq!(status_of(&foreign), 403, "{foreign}");
        assert!(scratch.path().join("a/b.tsv").exists());
    }

    /// A request that is refused before its content is read still gets
    /// its answer: the content is taken and dropped, and the connection
    /// is not reset under the browser.
    #[test]
    fn a_refusal_arrives_while_the_content_is_still_sent() {
        let scratch = tempfile::tempdir().unwrap();
        let address = serving(Some(Folder::open(scratch.path()).unwrap()));
        let host = format!("localhost:{}", address.port());
        let content = vec![b'x'; 5 * 1024 * 1024];
        for (address_in_folder, origin, status) in [
            ("a/.hidden", format!("http://{host}"), 400),
            ("a/b.tsv", "https://elsewhere.example".to_string(), 403),
        ] {
            let mut stream = TcpStream::connect(address).unwrap();
            write!(stream, "PUT /workdir/{address_in_folder} HTTP/1.1\r\nHost: {host}\r\nOrigin: {origin}\r\nContent-Length: {}\r\n\r\n", content.len()).unwrap();
            stream.write_all(&content).unwrap();
            let mut said = Vec::new();
            stream.read_to_end(&mut said).unwrap();
            let said = String::from_utf8_lossy(&said);
            assert_eq!(status_of(&said), status, "{said}");
        }
        assert_eq!(kept_in(scratch.path()), 0);
    }

    /// The connections answered at once leave room for the files every
    /// one of them opens, under whatever number of open files the
    /// process is allowed.
    #[test]
    fn connections_leave_room_for_the_files_they_open() {
        assert_eq!(connections_for(u64::MAX), MOST_CONNECTIONS);
        assert_eq!(connections_for(1024), MOST_CONNECTIONS);
        assert_eq!(connections_for(256), MOST_CONNECTIONS);
        assert_eq!(connections_for(40), 8);
        assert_eq!(connections_for(16), 1);
        assert_eq!(connections_for(0), 1);
        for allowed in 0..400 {
            let connections = connections_for(allowed) as u64;
            assert!(
                connections == 1
                    || FILES_OF_THE_SERVER + connections * FILES_OF_A_CONNECTION <= allowed,
                "{allowed}"
            );
        }
        let allowed = open_files_allowed();
        assert_eq!(Limits::default().connections, connections_for(allowed));
    }

    /// Connections are limited, and one that does not send its head in
    /// time is closed: a browser is answered after silent connections
    /// took every place, and one that sends a byte now and then is
    /// closed as well.
    #[test]
    fn silent_connections_do_not_keep_the_browser_out() {
        let limits = Limits {
            patience: Duration::from_millis(400),
            slowest: 1000,
            connections: 3,
        };
        let address = serving_with(None, limits);
        let silent: Vec<TcpStream> = (0..3)
            .map(|_| TcpStream::connect(address).unwrap())
            .collect();
        // One more sends a byte every tenth of a second, and never ends its head.
        let mut trickling = TcpStream::connect(address).unwrap();
        let started = Instant::now();
        let mut browser = TcpStream::connect(address).unwrap();
        browser
            .write_all(b"GET / HTTP/1.1\r\nHost: localhost\r\n\r\n")
            .unwrap();
        for _ in 0..20 {
            if trickling.write_all(b"G").is_err() {
                break;
            }
            std::thread::sleep(Duration::from_millis(100));
        }
        let mut page = String::new();
        browser.read_to_string(&mut page).unwrap();
        assert!(page.ends_with("<p>the page</p>"), "{page}");
        assert!(
            started.elapsed() < Duration::from_secs(5),
            "{:?}",
            started.elapsed()
        );
        // The silent ones asked nothing, and were closed without an answer;
        // the one whose head did not arrive in time was told so.
        for mut stream in silent {
            let mut said = String::new();
            stream.read_to_string(&mut said).unwrap();
            assert_eq!(said, "");
        }
        let mut said = Vec::new();
        let _ = trickling.read_to_end(&mut said);
        assert_eq!(status_of(&String::from_utf8_lossy(&said)), 408);
    }

    /// A file that arrives more slowly than the limits allow is not
    /// written, however steadily its bytes come.
    #[test]
    fn a_file_that_arrives_too_slowly_is_not_written() {
        let scratch = tempfile::tempdir().unwrap();
        let limits = Limits {
            patience: Duration::from_millis(300),
            slowest: 10,
            connections: 4,
        };
        let address = serving_with(Some(Folder::open(scratch.path()).unwrap()), limits);
        let mut stream = TcpStream::connect(address).unwrap();
        // Ten bytes may take the patience and one second.
        write!(
            stream,
            "PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: localhost\r\nContent-Length: 10\r\n\r\n"
        )
        .unwrap();
        for _ in 0..10 {
            if stream.write_all(b"x").is_err() {
                break;
            }
            std::thread::sleep(Duration::from_millis(200));
        }
        let mut said = Vec::new();
        let _ = stream.read_to_end(&mut said);
        let said = String::from_utf8_lossy(&said);
        assert_eq!(status_of(&said), 408, "{said}");
        assert!(!scratch.path().join("a/b.tsv").exists());
    }

    /// When connections cannot be accepted, the server waits before it
    /// tries again, and says so once.
    #[test]
    fn a_failing_accept_is_tried_again_after_a_pause() {
        let site = Site {
            files: Vec::new(),
            folder: None,
            reach: Reach::ThisComputer,
            limits: Limits::default(),
        };
        let failures = (0..5).map(|_| Err(io::Error::other("no open files left")));
        let started = Instant::now();
        serve_from(failures, &site, Duration::from_millis(40));
        assert!(
            started.elapsed() >= Duration::from_millis(200),
            "{:?}",
            started.elapsed()
        );
    }

    #[test]
    fn a_page_is_served_to_whoever_connects() {
        let address = serving(None);
        let page = asked(address, "GET / HTTP/1.1\r\nHost: localhost\r\n\r\n");
        assert!(page.starts_with("HTTP/1.1 200 OK\r\n"), "{page}");
        assert!(page.ends_with("\r\n\r\n<p>the page</p>"), "{page}");
        // The next browser is answered as well, and nonsense politely.
        assert!(
            asked(address, "GET /nothing HTTP/1.1\r\nHost: localhost\r\n\r\n")
                .starts_with("HTTP/1.1 404 ")
        );
        assert!(asked(address, "hello\r\n\r\n").starts_with("HTTP/1.1 400 "));
        assert!(asked(address, "GET / HTTP/1.1\r\n\r\n").starts_with("HTTP/1.1 400 "));
        assert!(asked(address, "HEAD / HTTP/1.1\r\nHost: localhost\r\n\r\n").ends_with("\r\n\r\n"));
        // Without a folder for analyses there is none to reach, and nothing to write to.
        assert!(
            asked(address, "GET /workdir/ HTTP/1.1\r\nHost: localhost\r\n\r\n")
                .starts_with("HTTP/1.1 404 ")
        );
        assert!(asked(
            address,
            "PUT /workdir/a HTTP/1.1\r\nHost: localhost\r\nContent-Length: 1\r\n\r\nx"
        )
        .starts_with("HTTP/1.1 405 "));
    }

    #[test]
    fn analyses_are_kept_in_the_folder_through_the_server() {
        let scratch = tempfile::tempdir().unwrap();
        let address = serving(Some(Folder::open(scratch.path()).unwrap()));
        let host = format!("Host: localhost:{}", address.port());
        // The page is there as before.
        assert!(asked(address, &format!("GET / HTTP/1.1\r\n{host}\r\n\r\n"))
            .ends_with("<p>the page</p>"));

        // A file arrives with the head of its request, or after it, in pieces.
        let kept = asked(address, &format!("PUT /workdir/one/analysis.json HTTP/1.1\r\n{host}\r\nContent-Length: 2\r\n\r\n{{}}"));
        assert!(kept.starts_with("HTTP/1.1 204 "), "{kept}");
        let mut slow = TcpStream::connect(address).unwrap();
        write!(slow, "PUT /workdir/one/files/table%20one.tsv HTTP/1.1\r\n{host}\r\nContent-Length: 11\r\nExpect: 100-continue\r\n\r\n").unwrap();
        let mut go_on = [0u8; 25];
        slow.read_exact(&mut go_on).unwrap();
        assert_eq!(&go_on, b"HTTP/1.1 100 Continue\r\n\r\n");
        for piece in ["donor\t", "count", ""] {
            slow.write_all(piece.as_bytes()).unwrap();
            slow.flush().unwrap();
            std::thread::sleep(Duration::from_millis(20));
        }
        let mut kept = String::new();
        slow.read_to_string(&mut kept).unwrap();
        assert!(kept.starts_with("HTTP/1.1 204 "), "{kept}");
        assert_eq!(
            std::fs::read(scratch.path().join("one/files/table one.tsv")).unwrap(),
            b"donor\tcount"
        );

        // Listed, read back and removed.
        let listed = asked(
            address,
            &format!("GET /workdir/ HTTP/1.1\r\n{host}\r\n\r\n"),
        );
        assert!(listed.ends_with("\r\n\r\n[\"one\"]"), "{listed}");
        assert!(listed.contains("Cache-Control: no-store"), "{listed}");
        let read = asked(
            address,
            &format!("GET /workdir/one/files/table%20one.tsv HTTP/1.1\r\n{host}\r\n\r\n"),
        );
        assert!(
            read.contains("Content-Length: 11\r\n") && read.ends_with("\r\n\r\ndonor\tcount"),
            "{read}"
        );
        assert!(asked(
            address,
            &format!("DELETE /workdir/one HTTP/1.1\r\n{host}\r\n\r\n")
        )
        .starts_with("HTTP/1.1 204 "));
        assert!(!scratch.path().join("one").exists());

        // A page of another site does not reach the folder, nor does a name that leads out of it.
        let foreign = asked(address, &format!("PUT /workdir/two/x HTTP/1.1\r\n{host}\r\nOrigin: https://elsewhere.example\r\nContent-Length: 1\r\n\r\nx"));
        assert!(foreign.starts_with("HTTP/1.1 403 "), "{foreign}");
        let outside = asked(
            address,
            &format!("PUT /workdir/../x HTTP/1.1\r\n{host}\r\nContent-Length: 1\r\n\r\nx"),
        );
        assert!(outside.starts_with("HTTP/1.1 400 "), "{outside}");
        assert_eq!(kept_in(scratch.path()), 0);
    }

    #[test]
    fn the_page_names_the_folder_it_keeps_analyses_in() {
        let files = [File {
            path: "index.html",
            body: b"<html><head></head></html>",
            packed: false,
            tag: "aa",
        }];
        let (index, tag) = with_notes(&files, "v1", Some("/data/plates")).unwrap();
        assert!(
            index.contains("<meta name=\"immunediscover-workdir\" content=\"/data/plates\">"),
            "{index}"
        );
        // Another folder, another page: a browser does not show the stored one.
        let (_, other) = with_notes(&files, "v1", Some("/data/others")).unwrap();
        assert!(
            tag.starts_with("aa-") && other.starts_with("aa-") && tag != other,
            "{tag} {other}"
        );
        // Without a folder the page names none.
        let (alone, without) = with_notes(&files, "v1", None).unwrap();
        assert!(!alone.contains("immunediscover-workdir"), "{alone}");
        assert!(without != tag && without != other, "{without}");
    }

    /// The page names its version, which changes with the build of the
    /// program and with every file of the page, and with nothing else:
    /// a tab of another version is told so (`web/js/current.js`).
    #[test]
    fn the_page_names_its_version() {
        let page = |main: &'static str| {
            [
                File {
                    path: "index.html",
                    body: b"<html><head></head></html>",
                    packed: false,
                    tag: "aa",
                },
                File {
                    path: "js/main.js",
                    body: b"",
                    packed: false,
                    tag: main,
                },
            ]
        };
        let version = version_of(&page("bb"), "0123456789abcdef");
        assert!(version.starts_with("0123456789abcdef-"), "{version}");
        assert_eq!(version, version_of(&page("bb"), "0123456789abcdef"));
        assert_ne!(version, version_of(&page("bc"), "0123456789abcdef"));
        assert_ne!(version, version_of(&page("bb"), "0123456789abcdee"));

        let (index, tag) = with_notes(&page("bb"), &version, None).unwrap();
        assert_eq!(
            index,
            format!("<html><head><meta name=\"immunediscover-page\" content=\"{version}\">\n</head></html>")
        );
        // Another version, another page: a browser does not show the stored one.
        let (_, other) = with_notes(&page("bb"), "another", None).unwrap();
        assert!(tag.starts_with("aa-") && tag != other, "{tag} {other}");
        // With a folder, both notes.
        let (both, _) = with_notes(&page("bb"), &version, Some("/data")).unwrap();
        assert!(
            both.contains(&format!("content=\"{version}\"")) && both.contains("content=\"/data\""),
            "{both}"
        );
    }

    #[test]
    fn the_address_of_the_page_is_said() {
        let listener = listen("127.0.0.1", 0).unwrap();
        let port = listener.local_addr().unwrap().port();
        assert_eq!(
            opening(&listener, "127.0.0.1", "1.2.3", None),
            [
                format!("immunediscover 1.2.3 is open at http://localhost:{port}/"),
                "Press Ctrl+C to stop.".to_string()
            ]
        );
        // With a folder for the analyses, that is named.
        let scratch = tempfile::tempdir().unwrap();
        let folder = Folder::open(scratch.path()).unwrap();
        assert_eq!(
            opening(&listener, "127.0.0.1", "1.2.3", Some(&folder))[1],
            format!("Analyses are kept in {}", folder.shown())
        );
        // Open to other computers: what they can expect is said.
        let Ok(open) = listen("0.0.0.0", 0) else {
            return;
        };
        let port = open.local_addr().unwrap().port();
        let said = opening(&open, "0.0.0.0", "1.2.3", None);
        assert_eq!(
            said[0],
            format!(
                "immunediscover 1.2.3 is open at http://<name or address of this computer>:{port}/"
            )
        );
        assert_eq!(
            said[1],
            format!("On this computer: http://localhost:{port}/")
        );
        assert!(said[2].contains("cannot keep analyses"), "{said:?}");
        assert!(
            said[3].contains(&format!("ssh -L {port}:localhost:{port} ")),
            "{said:?}"
        );
        // With a folder, analyses are kept there, and who can reach them is said.
        let said = opening(&open, "0.0.0.0", "1.2.3", Some(&folder));
        assert_eq!(said[2], format!("Analyses are kept in {}", folder.shown()));
        assert!(
            said[3].contains("Everyone who can reach that address"),
            "{said:?}"
        );
        assert!(
            !said
                .iter()
                .any(|line| line.contains("cannot keep analyses")),
            "{said:?}"
        );
    }

    #[test]
    fn a_port_in_use_is_named() {
        let first = listen("127.0.0.1", 0).unwrap();
        let port = first.local_addr().unwrap().port();
        let error = listen("127.0.0.1", port).unwrap_err().to_string();
        assert!(
            error.contains(&format!("port {port} is in use")) && error.contains("--port"),
            "{error}"
        );
        let error = listen("no such computer", 8765).unwrap_err().to_string();
        assert!(error.contains("--host"), "{error}");
    }
}
