//! The web app from this program: `immunediscover serve`.
//!
//! A released program carries the page of the web app as it was when the
//! program was built ([`page`]). Served from the computer it runs on, the
//! page works without the internet and is of the same version as the
//! program. The analyses still run in the browser.

pub mod http;
pub mod page;

use std::net::{TcpListener, TcpStream};
use std::time::Duration;

use crate::error::{Error, Result};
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
    let listener = listen(&params.host, params.port)?;
    for line in opening(&listener, &params.host, version) {
        println!("{line}");
    }
    serve(&listener, files);
    Ok(())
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

/// What is said when the page is up: where it is, what to expect when it
/// is opened from another computer, and how to stop.
fn opening(listener: &TcpListener, host: &str, version: &str) -> Vec<String> {
    let Ok(address) = listener.local_addr() else {
        return vec![format!("immunediscover {version} serves the web app.")];
    };
    let port = address.port();
    let here = format!("http://localhost:{port}/");
    let mut lines = Vec::new();
    if matches!(host, "127.0.0.1" | "localhost") {
        lines.push(format!("immunediscover {version} is open at {here}"));
    } else if address.ip().is_loopback() {
        lines.push(format!(
            "immunediscover {version} is open at http://{address}/"
        ));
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
    lines.push("Press Ctrl+C to stop.".to_string());
    lines
}

/// Answer every browser that comes, each on a thread of its own.
pub fn serve(listener: &TcpListener, files: &[File<'_>]) {
    std::thread::scope(|scope| {
        for stream in listener.incoming().flatten() {
            scope.spawn(move || {
                // A browser that went away is no one to tell.
                let _ = answer(stream, files);
            });
        }
    });
}

fn answer(mut stream: TcpStream, files: &[File<'_>]) -> std::io::Result<()> {
    stream.set_read_timeout(Some(PATIENCE))?;
    stream.set_write_timeout(Some(PATIENCE))?;
    let head = http::read_head(&mut stream)?;
    match http::parse(&head) {
        Some(request) => http::answer(&request, files).send(&mut stream, request.method != "HEAD"),
        None => http::not_understood().send(&mut stream, true),
    }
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

    #[test]
    fn a_page_is_served_to_whoever_connects() {
        let listener = listen("127.0.0.1", 0).unwrap();
        let address = listener.local_addr().unwrap();
        std::thread::spawn(move || {
            let files = [File {
                path: "index.html",
                body: b"<p>the page</p>",
                packed: false,
                tag: "aa",
            }];
            serve(&listener, &files);
        });
        let page = asked(address, "GET / HTTP/1.1\r\nHost: localhost\r\n\r\n");
        assert!(page.starts_with("HTTP/1.1 200 OK\r\n"), "{page}");
        assert!(page.ends_with("\r\n\r\n<p>the page</p>"), "{page}");
        // The next browser is answered as well, and nonsense politely.
        assert!(asked(address, "GET /nothing HTTP/1.1\r\n\r\n").starts_with("HTTP/1.1 404 "));
        assert!(asked(address, "hello\r\n\r\n").starts_with("HTTP/1.1 400 "));
        assert!(asked(address, "HEAD / HTTP/1.1\r\n\r\n").ends_with("\r\n\r\n"));
    }

    #[test]
    fn the_address_of_the_page_is_said() {
        let listener = listen("127.0.0.1", 0).unwrap();
        let port = listener.local_addr().unwrap().port();
        assert_eq!(
            opening(&listener, "127.0.0.1", "1.2.3"),
            [
                format!("immunediscover 1.2.3 is open at http://localhost:{port}/"),
                "Press Ctrl+C to stop.".to_string()
            ]
        );
        // Open to other computers: what they can expect is said.
        let Ok(open) = listen("0.0.0.0", 0) else {
            return;
        };
        let port = open.local_addr().unwrap().port();
        let said = opening(&open, "0.0.0.0", "1.2.3");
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
        assert!(
            said[3].contains(&format!("ssh -L {port}:localhost:{port} ")),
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
