//! `immunediscover serve`: the web app from the program itself.
//!
//! A program built with the feature `serve` carries the page; the test
//! of that needs the program for the browser (`scripts/web-app.sh
//! build`) and runs where the page is tested. Without the feature the
//! command says how a program with the page is had.

use std::process::Command;

#[cfg(not(feature = "serve"))]
#[test]
fn a_program_without_the_page_says_how_to_get_one() {
    let folder = tempfile::tempdir().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .arg("serve")
        .current_dir(folder.path())
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    let said = String::from_utf8_lossy(&output.stderr);
    assert!(
        said.contains("built without the web app") && said.contains("--features serve"),
        "{said}"
    );
    // Nothing was computed: no log is kept.
    assert_eq!(std::fs::read_dir(folder.path()).unwrap().count(), 0);
}

#[test]
fn the_help_says_what_the_address_means() {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["serve", "--help"])
        .output()
        .unwrap();
    let help = String::from_utf8_lossy(&output.stdout);
    for part in [
        "--port <PORT>",
        "[default: 8765]",
        "--host <HOST>",
        "[default: 127.0.0.1]",
    ] {
        assert!(help.contains(part), "{part} is not in:\n{help}");
    }
}

#[cfg(feature = "serve")]
mod with_the_page {
    use std::io::{BufRead, BufReader, Read, Write};
    use std::net::TcpStream;
    use std::path::{Path, PathBuf};
    use std::process::{Child, Command, Stdio};

    /// The server, stopped when the test ends.
    struct Server(Child);

    impl Drop for Server {
        fn drop(&mut self) {
            let _ = self.0.kill();
            let _ = self.0.wait();
        }
    }

    /// The status, the headers and the content of the answer to a `GET`.
    fn get(port: u16, path: &str, takes_gzip: bool) -> (u16, String, Vec<u8>) {
        let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        let coding = if takes_gzip {
            "Accept-Encoding: gzip\r\n"
        } else {
            ""
        };
        write!(
            stream,
            "GET {path} HTTP/1.1\r\nHost: localhost\r\n{coding}\r\n"
        )
        .unwrap();
        let mut answer = Vec::new();
        stream.read_to_end(&mut answer).unwrap();
        let end = answer
            .windows(4)
            .position(|window| window == b"\r\n\r\n")
            .expect("an answer has a head");
        let head = String::from_utf8_lossy(&answer[..end]).into_owned();
        let status = head
            .split(' ')
            .nth(1)
            .and_then(|status| status.parse().ok())
            .unwrap();
        (status, head, answer[end + 4..].to_vec())
    }

    fn files_below(folder: &Path, found: &mut Vec<PathBuf>) {
        for entry in std::fs::read_dir(folder).unwrap().flatten() {
            let path = entry.path();
            if path.is_dir() {
                files_below(&path, found);
            } else {
                found.push(path);
            }
        }
    }

    #[test]
    fn the_page_of_the_program_is_served() {
        let folder = tempfile::tempdir().unwrap();
        let mut child = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(["serve", "--port", "0"])
            .current_dir(folder.path())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let mut said = BufReader::new(child.stdout.take().unwrap());
        let _server = Server(child);

        // The address is the first thing said, and how to stop the next.
        let mut first = String::new();
        said.read_line(&mut first).unwrap();
        let address = first
            .trim_end()
            .strip_prefix(&format!(
                "immunediscover {} is open at ",
                env!("CARGO_PKG_VERSION")
            ))
            .unwrap_or_else(|| panic!("no address in: {first}"));
        let port: u16 = address
            .strip_prefix("http://localhost:")
            .and_then(|rest| rest.strip_suffix('/'))
            .and_then(|port| port.parse().ok())
            .unwrap_or_else(|| panic!("no port in: {address}"));
        let mut second = String::new();
        said.read_line(&mut second).unwrap();
        assert_eq!(second.trim_end(), "Press Ctrl+C to stop.");

        // The page, with the headers that let it use all cores.
        let (status, head, body) = get(port, "/", false);
        assert_eq!(status, 200, "{head}");
        assert!(head.contains("Content-Type: text/html"), "{head}");
        assert!(
            head.contains("Cross-Origin-Opener-Policy: same-origin"),
            "{head}"
        );
        assert!(
            head.contains("Cross-Origin-Embedder-Policy: require-corp"),
            "{head}"
        );
        assert_eq!(body, std::fs::read("web/index.html").unwrap());

        // Every file a browser can ask for is the file of the sources.
        let web = Path::new("web");
        let mut files = vec![web.join("sw.js")];
        for part in ["css", "js", "fonts", "example", "db", "bin"] {
            files_below(&web.join(part), &mut files);
        }
        assert!(files.len() > 50, "the files of the page were not found");
        for file in &files {
            let path = file
                .strip_prefix(web)
                .unwrap()
                .to_string_lossy()
                .replace('\\', "/");
            let (status, head, body) = get(port, &format!("/{path}"), false);
            assert_eq!(status, 200, "{path}: {head}");
            assert!(
                body == std::fs::read(file).unwrap(),
                "{path} is not served as it is"
            );
        }

        // The program for the browser, on one thread and on several,
        // compressed on the way where the browser takes that.
        for program in [
            "/bin/immunediscover.wasm",
            "/bin/immunediscover-threads.wasm",
        ] {
            let (status, head, packed) = get(port, program, true);
            assert_eq!(status, 200, "{program}: {head}");
            assert!(head.contains("Content-Type: application/wasm"), "{head}");
            assert!(head.contains("Content-Encoding: gzip"), "{head}");
            let mut plain = Vec::new();
            flate2::read::GzDecoder::new(&packed[..])
                .read_to_end(&mut plain)
                .unwrap();
            assert!(plain.starts_with(b"\0asm"), "{program} is no WebAssembly");
            assert!(
                packed.len() * 2 < plain.len(),
                "{program} is not compressed"
            );
        }
        // Compressed files of the page stay the files they are.
        let (_, head, reads) = get(port, "/example/plate.fastq.gz", true);
        assert!(
            reads.starts_with(&[0x1f, 0x8b]) && !head.contains("Content-Encoding"),
            "{head}"
        );

        // Nothing but the page: not its tests, not the sources.
        for other in [
            "/test/app.test.mjs",
            "/package.json",
            "/../Cargo.toml",
            "/js/",
        ] {
            assert_eq!(get(port, other, false).0, 404, "{other}");
        }
        // Serving computes nothing: no log is kept.
        assert_eq!(std::fs::read_dir(folder.path()).unwrap().count(), 0);
    }
}
