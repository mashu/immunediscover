//! Just enough of HTTP to hand the files of a page to a browser.
//!
//! One request per connection. The page itself is answered here: `GET`
//! and `HEAD` only, and only for the files in the list, so no address
//! can lead outside the page. What is asked of the folder for analyses
//! is answered in [`super::folder`].

use std::borrow::Cow;
use std::fs;
use std::io::{self, Read, Write};

use super::page::File;

/// The longest head of a request that is read.
const LONGEST_HEAD: usize = 16 * 1024;

/// What a browser asked for.
#[derive(Debug, PartialEq, Eq)]
pub struct Request {
    pub method: String,
    /// The file asked for, as the list names it: `js/main.js`.
    pub path: String,
    /// Whether the answer may be gzip-compressed.
    pub takes_gzip: bool,
    /// The tags of the copies the browser has (`If-None-Match`).
    pub has: Option<String>,
    /// The address the browser used for this server (`Host`).
    pub host: Option<String>,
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

/// The head of a request, up to the empty line that ends it, and what
/// arrived with it of the content that follows.
pub fn read_head(stream: &mut impl Read) -> io::Result<(String, Vec<u8>)> {
    let mut read = Vec::new();
    let mut piece = [0u8; 1024];
    let end = loop {
        if let Some(end) = read.windows(4).position(|window| window == b"\r\n\r\n") {
            break end + 4;
        }
        let count = stream.read(&mut piece)?;
        if count == 0 || read.len() + count > LONGEST_HEAD {
            break read.len();
        }
        read.extend_from_slice(&piece[..count]);
    };
    let rest = read.split_off(end);
    Ok((String::from_utf8_lossy(&read).into_owned(), rest))
}

/// The request in `head`, or none when it is not one.
pub fn parse(head: &str) -> Option<Request> {
    let mut lines = head.split("\r\n");
    let mut first = lines.next()?.split(' ');
    let (method, target, version) = (first.next()?, first.next()?, first.next()?);
    if first.next().is_some() || !version.starts_with("HTTP/1.") {
        return None;
    }
    let mut request = Request {
        method: method.to_string(),
        path: path_of(target)?,
        takes_gzip: false,
        has: None,
        host: None,
        origin: None,
        site: None,
        length: None,
        waits: false,
    };
    for line in lines.take_while(|line| !line.is_empty()) {
        let (name, value) = line.split_once(':')?;
        let value = value.trim();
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
        } else if name.eq_ignore_ascii_case("host") {
            request.host = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("origin") {
            request.origin = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("sec-fetch-site") {
            request.site = Some(value.to_string());
        } else if name.eq_ignore_ascii_case("content-length") {
            request.length = Some(value.parse().ok()?);
        } else if name.eq_ignore_ascii_case("expect") {
            request.waits = value.eq_ignore_ascii_case("100-continue");
        }
    }
    Some(request)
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

/// The headers of every answer. The first three let the page share
/// memory between its workers, which the program needs to use all cores:
/// a browser allows that only on a page that asks to be kept apart from
/// other sites. A file is checked with the server before a stored copy
/// is used, so the page is always that of the program that serves it.
fn usual_headers() -> Vec<(&'static str, String)> {
    vec![
        ("Cross-Origin-Opener-Policy", "same-origin".to_string()),
        ("Cross-Origin-Embedder-Policy", "require-corp".to_string()),
        ("Cross-Origin-Resource-Policy", "same-origin".to_string()),
        ("X-Content-Type-Options", "nosniff".to_string()),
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

/// The answer to what could not be read as a request.
pub fn not_understood() -> Answer<'static> {
    said(400, "This is not a request the page can answer.")
}

/// The answer to `request` from the files of the page.
pub fn answer<'a>(request: &Request, files: &[File<'a>]) -> Answer<'a> {
    if !matches!(request.method.as_str(), "GET" | "HEAD") {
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
    let has_it = request.has.as_deref().is_some_and(|tags| {
        tags.split(',')
            .map(str::trim)
            .any(|has| has == "*" || has.trim_start_matches("W/") == tag.trim_start_matches("W/"))
    });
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
            411 => "Length Required",
            413 => "Content Too Large",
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

    fn asked(head: &str) -> Request {
        parse(head).expect("a request")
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
            (
                request.method.as_str(),
                request.path.as_str(),
                request.takes_gzip
            ),
            ("GET", "js/main.js", true)
        );
        // The page itself, with and without its name; letters written as numbers.
        assert_eq!(asked("GET / HTTP/1.1\r\n\r\n").path, "index.html");
        assert_eq!(asked("GET /#steps HTTP/1.0\r\n\r\n").path, "index.html");
        assert_eq!(
            asked("GET /db/a%20b.fasta HTTP/1.1\r\n\r\n").path,
            "db/a b.fasta"
        );
        // Compression is used only where it is accepted.
        assert!(!asked("GET / HTTP/1.1\r\nAccept-Encoding: gzip;q=0, identity\r\n\r\n").takes_gzip);
        assert!(!asked("GET / HTTP/1.1\r\naccept-encoding: br\r\n\r\n").takes_gzip);
        assert!(asked("GET / HTTP/1.1\r\naccept-encoding: br, GZIP;q=0.5\r\n\r\n").takes_gzip);
        // What is no request.
        for head in [
            "",
            "GET /\r\n\r\n",
            "GET index.html HTTP/1.1\r\n\r\n",
            "GET / HTTP/2\r\n\r\n",
            "GET /%zz HTTP/1.1\r\n\r\n",
            "GET / HTTP/1.1\r\nno colon\r\n\r\n",
        ] {
            assert_eq!(parse(head), None, "{head:?}");
        }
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
        let (head, rest) = read_head(&mut arriving).unwrap();
        assert_eq!(
            parse(&head).map(|request| request.path),
            Some("index.html".to_string())
        );
        assert!(rest.is_empty());
        // What follows the head is handed on, and what the head says of it is read.
        let mut sending = io::Cursor::new(
            b"PUT /workdir/a/b.tsv HTTP/1.1\r\nHost: localhost:8765\r\nOrigin: http://localhost:8765\r\nSec-Fetch-Site: same-origin\r\nContent-Length: 5\r\nExpect: 100-continue\r\n\r\nab".to_vec(),
        );
        let (head, rest) = read_head(&mut sending).unwrap();
        let request = parse(&head).unwrap();
        assert_eq!(rest, b"ab");
        assert_eq!(
            (request.method.as_str(), request.path.as_str()),
            ("PUT", "workdir/a/b.tsv")
        );
        assert_eq!(
            (request.host.as_deref(), request.origin.as_deref()),
            (Some("localhost:8765"), Some("http://localhost:8765"))
        );
        assert_eq!(
            (request.site.as_deref(), request.length, request.waits),
            (Some("same-origin"), Some(5), true)
        );
        // A length that is no number makes it no request.
        assert_eq!(
            parse("PUT /workdir/a HTTP/1.1\r\nContent-Length: many\r\n\r\n"),
            None
        );
    }
}
