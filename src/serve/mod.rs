//! The web app from this program: `immunediscover serve`.
//!
//! A released program carries the page of the web app as it was when the
//! program was built ([`page`]). Served from the computer it runs on, the
//! page works without the internet and is of the same version as the
//! program. The analyses still run in the browser.

pub mod folder;
pub mod http;
pub mod page;

use std::io::{Cursor, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::PathBuf;
use std::time::Duration;

use crate::error::{Error, Result};
use folder::Folder;
use page::File;

/// This computer alone.
pub const DEFAULT_HOST: &str = "127.0.0.1";
/// One port for every run: a browser keeps the analyses of every address apart.
pub const DEFAULT_PORT: u16 = 8765;

/// How long a browser may take to say what it wants, and to take it.
const PATIENCE: Duration = Duration::from_secs(30);

#[derive(Debug, Clone)]
pub struct Params {
    pub host: String,
    pub port: u16,
    /// A folder of this computer that the page keeps its analyses in,
    /// instead of the storage of each browser.
    pub workdir: Option<PathBuf>,
}

/// What is served: the page, and the folder for its analyses when there
/// is one.
pub struct Site<'a> {
    pub files: Vec<File<'a>>,
    pub folder: Option<Folder>,
    /// Whether only this computer can reach the server.
    pub local_only: bool,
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
    let folder = params.workdir.as_deref().map(Folder::open).transpose()?;
    // The page learns from a note in it where its analyses are kept.
    let noted = match &folder {
        Some(folder) => Some(with_note(files, &folder.shown())?),
        None => None,
    };
    let mut files = files.to_vec();
    if let Some((index, tag)) = &noted {
        for file in files.iter_mut().filter(|file| file.path == page::INDEX) {
            *file = File {
                path: page::INDEX,
                body: index.as_bytes(),
                packed: false,
                tag,
            };
        }
    }
    let listener = listen(&params.host, params.port)?;
    let local_only = listener
        .local_addr()
        .is_ok_and(|address| address.ip().is_loopback());
    let site = Site {
        files,
        folder,
        local_only,
    };
    for line in opening(&listener, &params.host, version, site.folder.as_ref()) {
        // The page is served whether or not anybody reads where it is.
        let _ = crate::logging::streams::print_line(&line);
    }
    serve(&listener, &site);
    Ok(())
}

/// The page with the note that names the folder, and a tag for it that
/// no page without the note has.
fn with_note(files: &[File<'_>], shown: &str) -> Result<(String, String)> {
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
    let noted = folder::noted(&plain, shown).ok_or_else(broken)?;
    let of_folder = shown
        .bytes()
        .fold(0xcbf2_9ce4_8422_2325, |hash: u64, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
        });
    Ok((noted, format!("{}-{of_folder:016x}", index.tag)))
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

/// Answer every browser that comes, each on a thread of its own.
pub fn serve(listener: &TcpListener, site: &Site<'_>) {
    std::thread::scope(|scope| {
        for stream in listener.incoming().flatten() {
            scope.spawn(move || {
                // A browser that went away is no one to tell.
                let _ = answer(stream, site);
            });
        }
    });
}

fn answer(mut stream: TcpStream, site: &Site<'_>) -> std::io::Result<()> {
    stream.set_read_timeout(Some(PATIENCE))?;
    stream.set_write_timeout(Some(PATIENCE))?;
    let (head, arrived) = http::read_head(&mut stream)?;
    let Some(request) = http::parse(&head) else {
        return http::not_understood().send(&mut stream, true);
    };
    let with_body = request.method != "HEAD";
    let of_folder = site
        .folder
        .as_ref()
        .zip(request.path.strip_prefix(folder::ADDRESS));
    let Some((folder, inside)) = of_folder else {
        return http::answer(&request, &site.files).send(&mut stream, with_body);
    };
    if let Some(refused) = folder.refusal(&request, site.local_only) {
        return refused.send(&mut stream, with_body);
    }
    // A sender that waits for a word gets it, unless what it would send is refused for its size.
    if request.waits
        && request
            .length
            .is_none_or(|length| length <= folder::LARGEST_FILE)
    {
        stream.write_all(b"HTTP/1.1 100 Continue\r\n\r\n")?;
    }
    // What came with the head, then the rest as it arrives.
    let mut content = Cursor::new(arrived).chain(&stream);
    let answered = folder.answer(&request, inside, &mut content);
    answered.send(&mut (&stream), with_body)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};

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
                local_only: true,
            };
            serve(&listener, &site);
        });
        address
    }

    #[test]
    fn a_page_is_served_to_whoever_connects() {
        let address = serving(None);
        let page = asked(address, "GET / HTTP/1.1\r\nHost: localhost\r\n\r\n");
        assert!(page.starts_with("HTTP/1.1 200 OK\r\n"), "{page}");
        assert!(page.ends_with("\r\n\r\n<p>the page</p>"), "{page}");
        // The next browser is answered as well, and nonsense politely.
        assert!(asked(address, "GET /nothing HTTP/1.1\r\n\r\n").starts_with("HTTP/1.1 404 "));
        assert!(asked(address, "hello\r\n\r\n").starts_with("HTTP/1.1 400 "));
        assert!(asked(address, "HEAD / HTTP/1.1\r\n\r\n").ends_with("\r\n\r\n"));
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
        assert_eq!(std::fs::read_dir(scratch.path()).unwrap().count(), 0);
    }

    #[test]
    fn the_page_names_the_folder_it_keeps_analyses_in() {
        let files = [File {
            path: "index.html",
            body: b"<html><head></head></html>",
            packed: false,
            tag: "aa",
        }];
        let (index, tag) = with_note(&files, "/data/plates").unwrap();
        assert!(
            index.contains("<meta name=\"immunediscover-workdir\" content=\"/data/plates\">"),
            "{index}"
        );
        // Another folder, another page: a browser does not show the stored one.
        let (_, other) = with_note(&files, "/data/others").unwrap();
        assert!(
            tag.starts_with("aa-") && other.starts_with("aa-") && tag != other,
            "{tag} {other}"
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
