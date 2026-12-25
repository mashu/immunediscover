//! Just enough of HTTP to hand the files of a page to a browser.
//!
//! One request per connection, read completely and exactly before
//! anything is done: a head that is too long, that breaks off before its
//! empty line or that does not keep to the rules below is refused with
//! the status that says why, and nothing is acted on. A request names
//! the server it is for (`Host`, once), gives the length of what it
//! sends (`Content-Length`, once, in digits) and sends it as it is: a
//! coding of the content (`Transfer-Encoding`) is not taken.
//!
//! The page itself is answered here: `GET` and `HEAD` only, and only for
//! the files in the list, so no address can lead outside the page. What
//! is asked of the folder for analyses is answered in [`super::folder`].

use std::borrow::Cow;
use std::fs;
use std::io::{self, Read, Write};

use super::page::File;

/// The longest head of a request that is taken. A browser sends far
/// less, unless the cookies it holds for `localhost` grew large.
pub const LONGEST_HEAD: usize = 16 * 1024;

/// What a request asks to be done.
#[derive(Debug, PartialEq, Eq, Clone)]
pub enum Method {
    Get,
    Head,
    Put,
    Delete,
    /// Any other, which the server does not do.
    Other(String),
}

impl Method {
    fn of(word: &str) -> Method {
        match word {
            "GET" => Method::Get,
            "HEAD" => Method::Head,
            "PUT" => Method::Put,
            "DELETE" => Method::Delete,
            other => Method::Other(other.to_string()),
        }
    }

    /// Whether the answer is sent with its content: to `HEAD` without.
    pub fn takes_content(&self) -> bool {
        *self != Method::Head
    }
}

/// What a browser asked for.
#[derive(Debug, PartialEq, Eq)]
pub struct Request {
    pub method: Method,
    /// The file asked for, as the list names it: `js/main.js`.
    pub path: String,
    /// Whether the answer may be gzip-compressed.
    pub takes_gzip: bool,
    /// The tags of the copies the browser has (`If-None-Match`); of a
    /// file that is written, the tags it must not have by now.
    pub has: Option<String>,
    /// The tags one of which a file that is written over must have
    /// (`If-Match`).
    pub replaces: Option<String>,
    /// The name the browser used for this server (`Host`).
    pub host: String,
    /// The page that sent the request, when the browser says so (`Origin`).
    pub origin: Option<String>,
    /// How that page relates to this server (`Sec-Fetch-Site`).
    pub site: Option<String>,
    /// The length of what follows the head (`Content-Length`).
    pub length: Option<u64>,
    /// Whether the sender waits for a word before it sends that
    /// (`Expect: 100-continue`).
    pub waits: bool,
}

/// What is sent back.
#[derive(Debug)]
pub struct Answer<'a> {
    pub status: u16,
    pub headers: Vec<(&'static str, String)>,
    pub body: Content<'a>,
}

/// The content of an answer: held in memory, or a file of so many bytes
/// that is sent piece by piece.
#[derive(Debug)]
pub enum Content<'a> {
    Held(Cow<'a, [u8]>),
    OnDisk(fs::File, u64),
}

impl Content<'_> {
    pub fn len(&self) -> u64 {
        match self {
            Content::Held(bytes) => bytes.len() as u64,
            Content::OnDisk(_, length) => *length,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The bytes of content that is held in memory.
    pub fn held(&self) -> &[u8] {
        match self {
            Content::Held(bytes) => bytes,
            Content::OnDisk(..) => &[],
        }
    }
}

/// Why what arrived is no request the server acts on.
#[derive(Debug, PartialEq, Eq)]
pub enum Unreadable {
    /// Not a byte arrived before the connection ended or the time ran
    /// out: a browser opens such connections ahead and closes them
    /// unused. No request was made, and none is answered.
    Silent,
    /// The head is longer than [`LONGEST_HEAD`].
    TooLong,
    /// The connection ended before the empty line that ends the head.
    BrokenOff,
    /// The head did not arrive in the time a browser is given.
    TooSlow,
    /// The content is sent in a coding the server does not read.
    Coded,
    /// The head does not keep to the rules; the words say which.
    Malformed(&'static str),
}

impl Unreadable {
    /// The answer that says why; none for a connection on which nothing
    /// was asked.
    pub fn answer(&self) -> Option<Answer<'static>> {
        Some(match self {
            Unreadable::Silent => return None,
            Unreadable::TooLong => said(
                431,
                &format!(
                    "The head of the request is longer than {} KB, the most this server reads. Nothing was done. Remove the cookies the browser keeps for this address, then try again.",
                    LONGEST_HEAD / 1024
                ),
            ),
            Unreadable::BrokenOff => said(
                400,
                "The request broke off before its head was complete. Nothing was done.",
            ),
            Unreadable::TooSlow => said(
                408,
                "The request did not arrive in time. Nothing was done.",
            ),
            Unreadable::Coded => said(
                501,
                "This server takes what is sent with its length, not in a coding (Transfer-Encoding). Nothing was done.",
            ),
            Unreadable::Malformed(why) => said(
                400,
                &format!("This is not a request the server can answer: {why}. Nothing was done."),
            ),
        })
    }
}

/// The head of a request, up to the empty line that ends it, and what
/// arrived with it of the content that follows. An error of the stream
/// that says it waited too long (`TimedOut`, `WouldBlock`) is
/// [`Unreadable::TooSlow`], or [`Unreadable::Silent`] when not a byte
/// had arrived; any other is passed on.
pub fn read_head(stream: &mut impl Read) -> io::Result<Result<(String, Vec<u8>), Unreadable>> {
    let mut read = Vec::new();
    let mut piece = [0u8; 1024];
    loop {
        // Only the bytes that came last can complete the empty line.
        let from = read.len().saturating_sub(piece.len() + 3);
        if let Some(at) = read[from..]
            .windows(4)
            .position(|window| window == b"\r\n\r\n")
        {
            let end = from + at + 4;
            if end > LONGEST_HEAD {
                return Ok(Err(Unreadable::TooLong));
            }
            let rest = read.split_off(end);
            return Ok(match String::from_utf8(read) {
                Ok(head) => Ok((head, rest)),
                Err(_) => Err(Unreadable::Malformed("its head is not text in UTF-8")),
            });
        }
        if read.len() > LONGEST_HEAD {
            return Ok(Err(Unreadable::TooLong));
        }
        let count = match stream.read(&mut piece) {
            Ok(count) => count,
            Err(error)
                if matches!(
                    error.kind(),
                    io::ErrorKind::TimedOut | io::ErrorKind::WouldBlock
                ) =>
            {
                return Ok(Err(if read.is_empty() {
                    Unreadable::Silent
                } else {
                    Unreadable::TooSlow
                }))
            }
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        };
        if count == 0 {
            return Ok(Err(if read.is_empty() {
                Unreadable::Silent
            } else {
                Unreadable::BrokenOff
            }));
        }
        read.extend_from_slice(&piece[..count]);
    }
}

/// The request in `head`, which ends with its empty line.
pub fn parse(head: &str) -> Result<Request, Unreadable> {
    let malformed = Unreadable::Malformed;
    let mut lines = head.split("\r\n");
    let first = lines.next().unwrap_or_default();
    let mut words = first.split(' ');
    let (Some(method), Some(target), Some(version), None) =
        (words.next(), words.next(), words.next(), words.next())
    else {
        return Err(malformed(
            "its first line is not a method, an address and a version",
        ));
    };
    if !matches!(version, "HTTP/1.1" | "HTTP/1.0") {
        return Err(malformed("it is not HTTP/1.1"));
    }
    let path = path_of(target).ok_or(malformed("its address is not a path in UTF-8"))?;
    let (mut host, mut length) = (None, None);
    let mut request = Request {
        method: Method::of(method),
        path,
        takes_gzip: false,
        has: None,
        replaces: None,
        host: String::new(),
        origin: None,
        site: None,
        length: None,
        waits: false,
    };
    for line in lines.take_while(|line| !line.is_empty()) {
        let (name, value) = line
            .split_once(':')
            .ok_or(malformed("a line of its head is no header"))?;
        if name.is_empty()
            || name
                .bytes()
                .any(|byte| byte.is_ascii_whitespace() || byte.is_ascii_control())
        {
            return Err(malformed("a line of its head is no header"));
        }
        let value = value.trim_matches([' ', '\t']);
        if name.eq_ignore_ascii_case("accept-encoding") {
            request.takes_gzip = value.split(',').any(|coding| {
                let mut parts = coding.split(';').map(str::trim);
                let named = parts
                    .next()
                    .is_some_and(|name| name.eq_ignore_ascii_case("gzip"));
                let refused = parts.any(|part| {
                    matches!(
                        part.replace(' ', "").as_str(),
                        "q=0" | "q=0.0" | "q=0.00" | "q=0.000"
                    )
                });
                named && !refused
            });
        } else if name.eq_ignore_ascii_case("if-none-match") {
            request.has = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("if-match") {
            request.replaces = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("host") {
            if host.replace(value.to_string()).is_some() {
                return Err(malformed("it names the server twice (Host)"));
            }
        } else if name.eq_ignore_ascii_case("origin") {
            request.origin = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("sec-fetch-site") {
            request.site = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("content-length") {
            // Digits only: no sign, no blank, no list.
            let given = (!value.is_empty() && value.bytes().all(|byte| byte.is_ascii_digit()))
                .then(|| value.parse::<u64>().ok())
                .flatten()
                .ok_or(malformed(
                    "its length (Content-Length) is not a number in digits",
                ))?;
            if length.replace(given).is_some() {
                return Err(malformed("it gives its length twice (Content-Length)"));
            }
        } else if name.eq_ignore_ascii_case("transfer-encoding") {
            return Err(Unreadable::Coded);
        } else if name.eq_ignore_ascii_case("expect") {
            request.waits = value.eq_ignore_ascii_case("100-continue");
        }
    }
    request.host = host
        .filter(|host| !host.is_empty())
        .ok_or(malformed("it does not name the server it is for (Host)"))?;
    request.length = length;
    Ok(request)
}

/// The file an address names: without what follows `?` or `#`, with
/// `%20` and the like read as the letters they stand for, and the page
/// itself for `/`.
fn path_of(target: &str) -> Option<String> {
    let plain = target.split(['?', '#']).next()?;
    let path = plain.strip_prefix('/')?;
    let mut bytes = Vec::with_capacity(path.len());
    let mut rest = path.bytes();
    while let Some(byte) = rest.next() {
        if byte == b'%' {
            let digits = [rest.next()?, rest.next()?];
            if !digits.iter().all(u8::is_ascii_hexdigit) {
                return None;
            }
            bytes.push(u8::from_str_radix(std::str::from_utf8(&digits).ok()?, 16).ok()?);
        } else {
            bytes.push(byte);
        }
    }
    let path = String::from_utf8(bytes).ok()?;
    Some(if path.is_empty() {
        "index.html".to_string()
    } else {
        path
    })
}

/// What a browser is told a file is.
fn kind_of(path: &str) -> &'static str {
    match path.rsplit('.').next().unwrap_or_default() {
        "html" => "text/html; charset=utf-8",
        "js" | "mjs" => "text/javascript; charset=utf-8",
        "css" => "text/css; charset=utf-8",
        "json" => "application/json",
        "wasm" => "application/wasm",
        "woff2" => "font/woff2",
        "svg" => "image/svg+xml",
        "png" => "image/png",
        "gz" => "application/gzip",
        "tsv" => "text/tab-separated-values; charset=utf-8",
        "txt" | "md" | "fasta" | "fa" => "text/plain; charset=utf-8",
        _ => "application/octet-stream",
    }
}

/// What the page may load and run (`Content-Security-Policy`): its own
/// files, WebAssembly compiled from its program, the genomes it reads
/// from the server of UCSC, and its icon, which is written into the page.
/// Nothing else: no script written into the page or brought in from
/// elsewhere, no plugin, no other base for its addresses, no form sent
/// elsewhere. It is the policy that `web/index.html` carries itself, for
/// the copy on the web, whose server sends no such header; only a header
/// can add `frame-ancestors`, so that no other site shows the page in a
/// frame of its own.
pub const POLICY: &str = "default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; \
    connect-src 'self' https://hgdownload.soe.ucsc.edu; img-src 'self' data:; \
    object-src 'none'; base-uri 'none'; form-action 'self'; frame-ancestors 'none'";

/// The headers of every answer. The first three let the page share
/// memory between its workers, which the program needs to use all cores:
/// a browser allows that only on a page that asks to be kept apart from
/// other sites. The next three keep the browser to what the page is
/// meant to do: what it may load ([`POLICY`]), files taken for what the
/// server says they are, and the address of the page told to no other
/// site. A file is checked with the server before a stored copy is used,
/// so the page is always that of the program that serves it.
fn usual_headers() -> Vec<(&'static str, String)> {
    vec![
        ("Cross-Origin-Opener-Policy", "same-origin".to_string()),
        ("Cross-Origin-Embedder-Policy", "require-corp".to_string()),
        ("Cross-Origin-Resource-Policy", "same-origin".to_string()),
        ("Content-Security-Policy", POLICY.to_string()),
        ("X-Content-Type-Options", "nosniff".to_string()),
        ("Referrer-Policy", "no-referrer".to_string()),
        ("Cache-Control", "no-cache".to_string()),
        ("Connection", "close".to_string()),
    ]
}

/// An answer in words.
pub fn said(status: u16, words: &str) -> Answer<'static> {
    let mut headers = usual_headers();
    headers.push(("Content-Type", "text/plain; charset=utf-8".to_string()));
    Answer {
        status,
        headers,
        body: Content::Held(Cow::Owned(format!("{words}\n").into_bytes())),
    }
}

/// An answer with content that is not a file of the page: it is never
/// taken from a stored copy.
pub fn given(kind: &str, body: Content<'static>) -> Answer<'static> {
    let mut headers = usual_headers();
    headers.retain(|(name, _)| *name != "Cache-Control");
    headers.push(("Cache-Control", "no-store".to_string()));
    headers.push(("Content-Type", kind.to_string()));
    Answer {
        status: 200,
        headers,
        body,
    }
}

/// The answer to something done that leaves nothing to say.
pub fn done() -> Answer<'static> {
    Answer {
        status: 204,
        headers: usual_headers(),
        body: Content::Held(Cow::Borrowed(&[])),
    }
}

/// Whether `tags`, as `If-Match` and `If-None-Match` list them, name the
/// file with this `tag`, or any file (`*`). A tag that something on the
/// way marked as weak (`W/`) counts as the tag it was.
pub fn names_tag(tags: &str, tag: Option<&str>) -> bool {
    let plain = |tag: &str| tag.trim().trim_start_matches("W/").to_string();
    tags.split(',')
        .any(|named| named.trim() == "*" || tag.is_some_and(|tag| plain(named) == plain(tag)))
}

/// The answer to `request` from the files of the page.
pub fn answer<'a>(request: &Request, files: &[File<'a>]) -> Answer<'a> {
    if !matches!(request.method, Method::Get | Method::Head) {
        let mut refused = said(405, "The page can only be read.");
        refused.headers.push(("Allow", "GET, HEAD".to_string()));
        return refused;
    }
    let Some(file) = files.iter().find(|file| file.path == request.path) else {
        return said(404, "The page has no such file.");
    };
    let tag = format!("W/\"{}\"", file.tag);
    let mut headers = usual_headers();
    headers.push(("ETag", tag.clone()));
    headers.push(("Vary", "Accept-Encoding".to_string()));
    // The browser has this very file already.
    let has_it = request
        .has
        .as_deref()
        .is_some_and(|tags| names_tag(tags, Some(&tag)));
    if has_it {
        return Answer {
            status: 304,
            headers,
            body: Content::Held(Cow::Borrowed(&[])),
        };
    }
    headers.push(("Content-Type", kind_of(file.path).to_string()));
    let body = if !file.packed {
        Cow::Borrowed(file.body)
    } else if request.takes_gzip {
        headers.push(("Content-Encoding", "gzip".to_string()));
        Cow::Borrowed(file.body)
    } else {
        let mut plain = Vec::new();
        match flate2::read::GzDecoder::new(file.body).read_to_end(&mut plain) {
            Ok(_) => Cow::Owned(plain),
            Err(_) => return said(500, "A file of the page cannot be read."),
        }
    };
    Answer {
        status: 200,
        headers,
        body: Content::Held(body),
    }
}

impl Answer<'_> {
    /// Send the answer; to `HEAD` without the content.
    pub fn send(&self, stream: &mut impl Write, with_body: bool) -> io::Result<()> {
        let reason = match self.status {
            200 => "OK",
            204 => "No Content",
            304 => "Not Modified",
            400 => "Bad Request",
            403 => "Forbidden",
            404 => "Not Found",
            405 => "Method Not Allowed",
            408 => "Request Timeout",
            409 => "Conflict",
            411 => "Length Required",
            412 => "Precondition Failed",
            413 => "Content Too Large",
            431 => "Request Header Fields Too Large",
            501 => "Not Implemented",
            503 => "Service Unavailable",
            _ => "Internal Server Error",
        };
        let mut head = format!("HTTP/1.1 {} {reason}\r\n", self.status);
        for (name, value) in &self.headers {
            head.push_str(&format!("{name}: {value}\r\n"));
        }
        if !matches!(self.status, 204 | 304) {
            head.push_str(&format!("Content-Length: {}\r\n", self.body.len()));
        }
        head.push_str("\r\n");
        stream.write_all(head.as_bytes())?;
        if with_body {
            match &self.body {
                Content::Held(bytes) => stream.write_all(bytes)?,
                Content::OnDisk(file, length) => {
                    io::copy(&mut file.take(*length), stream)?;
                }
            }
        }
        stream.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gzipped(content: &[u8]) -> Vec<u8> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(content).unwrap();
        encoder.finish().unwrap()
    }

    /// The request in `head`; one that names no server is given one.
    fn asked(head: &str) -> Request {
        let head = if head.to_ascii_lowercase().contains("\r\nhost:") {
            head.to_string()
        } else {
            head.replacen("\r\n", "\r\nHost: localhost\r\n", 1)
        };
        parse(&head).expect("a request")
    }

    fn header<'a>(answer: &'a Answer<'_>, name: &str) -> Option<&'a str> {
        answer
            .headers
            .iter()
            .find(|(has, _)| *has == name)
            .map(|(_, value)| value.as_str())
    }

    #[test]
    fn a_request_names_a_file_of_the_page() {
        let request = asked("GET /js/main.js?v=3 HTTP/1.1\r\nHost: localhost\r\nAccept-Encoding: gzip, deflate, br\r\n\r\n");
        assert_eq!(
            (&request.method, request.path.as_str(), request.takes_gzip),
            (&Method::Get, "js/main.js", true)
        );
        assert_eq!(request.host, "localhost");
        // The page itself, with and without its name; letters written as numbers.
        assert_eq!(
            asked("GET / HTTP/1.1\r\nHost: x\r\n\r\n").path,
            "index.html"
        );
        assert_eq!(
            asked("GET /#steps HTTP/1.0\r\nHost: x\r\n\r\n").path,
            "index.html"
        );
        assert_eq!(
            asked("GET /db/a%20b.fasta HTTP/1.1\r\nHost: x\r\n\r\n").path,
            "db/a b.fasta"
        );
        // Compression is used only where it is accepted.
        assert!(
            !asked("GET / HTTP/1.1\r\nHost: x\r\nAccept-Encoding: gzip;q=0, identity\r\n\r\n")
                .takes_gzip
        );
        assert!(!asked("GET / HTTP/1.1\r\nHost: x\r\naccept-encoding: br\r\n\r\n").takes_gzip);
        assert!(
            asked("GET / HTTP/1.1\r\nHost: x\r\naccept-encoding: br, GZIP;q=0.5\r\n\r\n")
                .takes_gzip
        );
        // Methods the server does not know are methods all the same.
        assert_eq!(
            asked("BREW / HTTP/1.1\r\nHost: x\r\n\r\n").method,
            Method::Other("BREW".to_string())
        );
    }

    /// A head that does not keep to the rules is no request, and the
    /// answer says why with its own status.
    #[test]
    fn a_head_that_does_not_keep_to_the_rules_is_refused() {
        let refused = |head: &str| match parse(head) {
            Err(Unreadable::Malformed(why)) => why,
            other => panic!("{head:?} gives {other:?}"),
        };
        for (head, why) in [
            (
                "",
                "its first line is not a method, an address and a version",
            ),
            (
                "GET /\r\n\r\n",
                "its first line is not a method, an address and a version",
            ),
            (
                "GET / HTTP/1.1 more\r\nHost: x\r\n\r\n",
                "its first line is not a method, an address and a version",
            ),
            (
                "GET index.html HTTP/1.1\r\nHost: x\r\n\r\n",
                "its address is not a path in UTF-8",
            ),
            (
                "GET /%zz HTTP/1.1\r\nHost: x\r\n\r\n",
                "its address is not a path in UTF-8",
            ),
            (
                "GET /%+1 HTTP/1.1\r\nHost: x\r\n\r\n",
                "its address is not a path in UTF-8",
            ),
            ("GET / HTTP/2\r\nHost: x\r\n\r\n", "it is not HTTP/1.1"),
            (
                "GET / HTTP/1.1\r\nHost: x\r\nno colon\r\n\r\n",
                "a line of its head is no header",
            ),
            (
                "GET / HTTP/1.1\r\nHost: x\r\n folded: on\r\n\r\n",
                "a line of its head is no header",
            ),
            (
                "GET / HTTP/1.1\r\n\r\n",
                "it does not name the server it is for (Host)",
            ),
            (
                "GET / HTTP/1.1\r\nHost:\r\n\r\n",
                "it does not name the server it is for (Host)",
            ),
            (
                "GET / HTTP/1.1\r\nHost: a\r\nHost: b\r\n\r\n",
                "it names the server twice (Host)",
            ),
        ] {
            assert_eq!(refused(head), why, "{head:?}");
        }
        // A length is digits, given once.
        for length in [
            "many",
            "+3",
            "-1",
            " ",
            "3, 3",
            "0x3",
            "18446744073709551616",
        ] {
            assert_eq!(
                refused(&format!(
                    "PUT /workdir/a HTTP/1.1\r\nHost: x\r\nContent-Length: {length}\r\n\r\n"
                )),
                "its length (Content-Length) is not a number in digits",
                "{length:?}"
            );
        }
        assert_eq!(
            refused("PUT /workdir/a HTTP/1.1\r\nHost: x\r\nContent-Length: 3\r\nContent-Length: 3\r\n\r\n"),
            "it gives its length twice (Content-Length)"
        );
        // Content in a coding is not read, whatever the coding.
        for coding in ["chunked", "gzip, chunked", "identity"] {
            assert_eq!(
                parse(&format!("PUT /workdir/a HTTP/1.1\r\nHost: x\r\nContent-Length: 5\r\nTransfer-Encoding: {coding}\r\n\r\n")),
                Err(Unreadable::Coded)
            );
        }
        // Each reason has its status, and says that nothing was done.
        for (unreadable, status) in [
            (Unreadable::TooLong, 431),
            (Unreadable::BrokenOff, 400),
            (Unreadable::TooSlow, 408),
            (Unreadable::Coded, 501),
            (Unreadable::Malformed("why"), 400),
        ] {
            let answer = unreadable.answer().unwrap();
            assert_eq!(answer.status, status, "{unreadable:?}");
            assert!(
                String::from_utf8_lossy(answer.body.held()).contains("Nothing was done."),
                "{unreadable:?}"
            );
        }
        // A connection on which nothing was asked gets no answer.
        assert!(Unreadable::Silent.answer().is_none());
    }

    /// The head is read to its empty line, and no further than the most
    /// that is taken; a head that ends before it is none.
    #[test]
    fn a_head_is_read_whole_or_not_at_all() {
        let read = |bytes: Vec<u8>| read_head(&mut io::Cursor::new(bytes)).unwrap();
        // A cookie that makes the head longer than the most that is taken,
        // with the length before it and the content after it.
        let head = |cookie: usize| {
            format!(
                "PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: localhost\r\nContent-Length: 17\r\nCookie: {}\r\n\r\ndonor\tcount\nD1\t5\n",
                "S".repeat(cookie)
            )
            .into_bytes()
        };
        let (taken, rest) = read(head(2000)).unwrap();
        assert!(taken.ends_with("\r\n\r\n"));
        assert_eq!(rest, b"donor\tcount\nD1\t5\n");
        assert_eq!(read(head(20_000)), Err(Unreadable::TooLong));
        // Just at the most that is taken, and one byte over.
        let at = LONGEST_HEAD - "GET / HTTP/1.1\r\nHost: x\r\nCookie: \r\n\r\n".len();
        let exactly = format!(
            "GET / HTTP/1.1\r\nHost: x\r\nCookie: {}\r\n\r\n",
            "c".repeat(at)
        );
        assert_eq!(exactly.len(), LONGEST_HEAD);
        assert!(read(exactly.clone().into_bytes()).is_ok());
        let over = exactly.replacen("Cookie: ", "Cookie: c", 1);
        assert_eq!(read(over.into_bytes()), Err(Unreadable::TooLong));
        // A head that breaks off before its empty line, after one line or none.
        assert_eq!(
            read(b"DELETE /workdir/a HTTP/1.1\r\nHost: x\r\n".to_vec()),
            Err(Unreadable::BrokenOff)
        );
        // A connection that ends before a byte arrived asked nothing.
        assert_eq!(read(Vec::new()), Err(Unreadable::Silent));
        assert_eq!(
            read(b"GET / HTTP/1.1\r\nHost: \xff\r\n\r\n".to_vec()),
            Err(Unreadable::Malformed("its head is not text in UTF-8"))
        );
        // A stream that waited too long, after a part of a head or before anything.
        struct Slow(&'static [u8]);
        impl Read for Slow {
            fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
                if self.0.is_empty() {
                    return Err(io::Error::new(io::ErrorKind::WouldBlock, "waited"));
                }
                let count = self.0.len().min(into.len());
                into[..count].copy_from_slice(&self.0[..count]);
                self.0 = &self.0[count..];
                Ok(count)
            }
        }
        assert_eq!(
            read_head(&mut Slow(b"GET / HTT")).unwrap(),
            Err(Unreadable::TooSlow)
        );
        assert_eq!(read_head(&mut Slow(b"")).unwrap(), Err(Unreadable::Silent));
    }

    /// The page carries the policy of the server itself, for the copy on
    /// the web, whose server sends no such header; `frame-ancestors` is
    /// the one part a page cannot say of itself.
    #[test]
    fn the_page_carries_the_policy_of_the_server() {
        let index = include_str!("../../web/index.html");
        let before = "<meta http-equiv=\"Content-Security-Policy\" content=\"";
        let carried = index
            .split_once(before)
            .and_then(|(_, rest)| rest.split_once('"'))
            .map(|(policy, _)| policy)
            .expect("web/index.html carries a Content-Security-Policy");
        assert_eq!(format!("{carried}; frame-ancestors 'none'"), POLICY);
        // Before anything that it governs.
        assert!(index.find(before) < index.find("<script"));
        assert!(index.find(before) < index.find("<link"));
    }

    #[test]
    fn files_are_answered_as_the_browser_can_take_them() {
        let packed = gzipped(b"export const one = 1;\n");
        let files = [
            File {
                path: "index.html",
                body: b"<!doctype html>",
                packed: false,
                tag: "aa",
            },
            File {
                path: "js/one.js",
                body: &packed,
                packed: true,
                tag: "bb",
            },
            File {
                path: "example/plate.fastq.gz",
                body: b"\x1f\x8b",
                packed: false,
                tag: "cc",
            },
        ];
        let get = |head: &str| answer(&asked(head), &files);

        let page = get("GET / HTTP/1.1\r\n\r\n");
        assert_eq!(
            (page.status, page.body.held()),
            (200, &b"<!doctype html>"[..])
        );
        assert_eq!(
            header(&page, "Content-Type"),
            Some("text/html; charset=utf-8")
        );
        assert_eq!(header(&page, "Content-Encoding"), None);
        // The headers that let the page use all cores.
        assert_eq!(
            header(&page, "Cross-Origin-Opener-Policy"),
            Some("same-origin")
        );
        assert_eq!(
            header(&page, "Cross-Origin-Embedder-Policy"),
            Some("require-corp")
        );
        // What the page may load and run, and that it is taken for what it is.
        assert_eq!(header(&page, "Content-Security-Policy"), Some(POLICY));
        assert_eq!(header(&page, "X-Content-Type-Options"), Some("nosniff"));
        assert_eq!(header(&page, "Referrer-Policy"), Some("no-referrer"));

        // Compressed as kept where the browser takes that, unpacked otherwise.
        let script = get("GET /js/one.js HTTP/1.1\r\nAccept-Encoding: gzip\r\n\r\n");
        assert_eq!(
            (
                script.status,
                script.body.held(),
                header(&script, "Content-Encoding")
            ),
            (200, &packed[..], Some("gzip"))
        );
        assert_eq!(
            header(&script, "Content-Type"),
            Some("text/javascript; charset=utf-8")
        );
        let plain = get("GET /js/one.js HTTP/1.1\r\n\r\n");
        assert_eq!(
            (plain.body.held(), header(&plain, "Content-Encoding")),
            (&b"export const one = 1;\n"[..], None)
        );
        // A compressed file of the page is handed on as the file it is.
        let reads = get("GET /example/plate.fastq.gz HTTP/1.1\r\nAccept-Encoding: gzip\r\n\r\n");
        assert_eq!(
            (
                header(&reads, "Content-Type"),
                header(&reads, "Content-Encoding")
            ),
            (Some("application/gzip"), None)
        );

        // A copy the browser has is not sent again.
        let tag = header(&script, "ETag").unwrap().to_string();
        let again = get(&format!(
            "GET /js/one.js HTTP/1.1\r\nIf-None-Match: \"zz\", {tag}\r\n\r\n"
        ));
        assert_eq!((again.status, again.body.len()), (304, 0));
        assert_eq!(
            get("GET /js/one.js HTTP/1.1\r\nIf-None-Match: \"zz\"\r\n\r\n").status,
            200
        );

        // Only the files of the page, and only to be read.
        for address in [
            "/js/two.js",
            "/js/",
            "/js",
            "/../Cargo.toml",
            "/js/../index.html",
            "//index.html",
            "/%2e%2e/secret",
        ] {
            assert_eq!(
                get(&format!("GET {address} HTTP/1.1\r\n\r\n")).status,
                404,
                "{address}"
            );
        }
        let post = get("POST / HTTP/1.1\r\n\r\n");
        assert_eq!(
            (post.status, header(&post, "Allow")),
            (405, Some("GET, HEAD"))
        );
    }

    #[test]
    fn an_answer_is_written_with_its_length() {
        let files = [File {
            path: "index.html",
            body: b"<p>page</p>",
            packed: false,
            tag: "aa",
        }];
        let page = answer(&asked("GET / HTTP/1.1\r\n\r\n"), &files);
        let mut sent = Vec::new();
        page.send(&mut sent, true).unwrap();
        let sent = String::from_utf8(sent).unwrap();
        assert!(sent.starts_with("HTTP/1.1 200 OK\r\n"), "{sent}");
        assert!(sent.contains("\r\nContent-Length: 11\r\n"), "{sent}");
        assert!(sent.ends_with("\r\n\r\n<p>page</p>"), "{sent}");
        // Asked for the head alone, the content stays behind.
        let mut head = Vec::new();
        page.send(&mut head, false).unwrap();
        assert!(String::from_utf8(head)
            .unwrap()
            .ends_with("Content-Length: 11\r\n\r\n"));
        // The head of a request ends at the empty line, however it arrives.
        let mut arriving = io::Cursor::new(b"GET / HTTP/1.1\r\nHost: x\r\n\r\n".to_vec());
        let (head, rest) = read_head(&mut arriving).unwrap().unwrap();
        assert_eq!(
            parse(&head).map(|request| request.path),
            Ok("index.html".to_string())
        );
        assert!(rest.is_empty());
        // What follows the head is handed on, and what the head says of it is read.
        let mut sending = io::Cursor::new(
            b"PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: localhost:8765\r\nOrigin: http://localhost:8765\r\nSec-Fetch-Site: same-origin\r\nContent-Length: 5\r\nExpect: 100-continue\r\n\r\nab".to_vec(),
        );
        let (head, rest) = read_head(&mut sending).unwrap().unwrap();
        let request = parse(&head).unwrap();
        assert_eq!(rest, b"ab");
        assert_eq!(
            (&request.method, request.path.as_str()),
            (&Method::Put, "workdir/a/b.tsv")
        );
        assert_eq!(
            (request.host.as_str(), request.origin.as_deref()),
            ("localhost:8765", Some("http://localhost:8765"))
        );
        assert_eq!(
            (request.site.as_deref(), request.length, request.waits),
            (Some("same-origin"), Some(5), true)
        );
    }
}
