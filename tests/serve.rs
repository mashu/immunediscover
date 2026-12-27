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
        let coding = if takes_gzip {
            "Accept-Encoding: gzip\r\n"
        } else {
            ""
        };
        asked(
            port,
            &format!("GET {path} HTTP/1.1\r\nHost: localhost\r\n{coding}\r\n"),
        )
    }

    /// The status, the headers and the content of the answer to `request`.
    fn asked(port: u16, request: &str) -> (u16, String, Vec<u8>) {
        let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        stream.write_all(request.as_bytes()).unwrap();
        answered(stream)
    }

    /// The status, the headers and the content of the answer that comes
    /// on `stream`.
    fn answered(mut stream: TcpStream) -> (u16, String, Vec<u8>) {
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

    /// A `PUT` of a file of `length` bytes to `path` in the folder for
    /// the analyses, of which nothing but the head was sent; `more` are
    /// further headers.
    fn begun(port: u16, path: &str, length: usize, more: &str) -> TcpStream {
        let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        write!(
            stream,
            "PUT /workdir/{path} HTTP/1.1\r\nHost: localhost\r\nContent-Length: {length}\r\n{more}\r\n"
        )
        .unwrap();
        stream
    }

    /// The status and the headers of the answer to a `PUT` of `content`.
    fn put(port: u16, path: &str, content: &[u8], more: &str) -> (u16, String) {
        let mut stream = begun(port, path, content.len(), more);
        stream.write_all(content).unwrap();
        let (status, head, _) = answered(stream);
        (status, head)
    }

    /// The status and the headers of the answer to a `DELETE`.
    fn delete(port: u16, path: &str) -> (u16, String) {
        let (status, head, _) = asked(
            port,
            &format!("DELETE /workdir/{path} HTTP/1.1\r\nHost: localhost\r\n\r\n"),
        );
        (status, head)
    }

    /// The tag of a file in the head of an answer.
    fn tag_in(head: &str) -> Option<&str> {
        head.lines().find_map(|line| line.strip_prefix("ETag: "))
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

    /// `immunediscover serve` with `more` options on a free port, started
    /// in `folder`: the server, its port, and what it said after the
    /// address.
    fn started(more: &[&str], folder: &Path) -> (Server, u16, Vec<String>) {
        let mut child = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(["serve", "--port", "0"])
            .args(more)
            .current_dir(folder)
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let mut said = BufReader::new(child.stdout.take().unwrap());
        let server = Server(child);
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
        let mut lines = Vec::new();
        loop {
            let mut line = String::new();
            said.read_line(&mut line).unwrap();
            lines.push(line.trim_end().to_string());
            if line.is_empty() || line.starts_with("Press Ctrl+C") {
                return (server, port, lines);
            }
        }
    }

    #[test]
    fn the_page_of_the_program_is_served() {
        let folder = tempfile::tempdir().unwrap();
        // The address is the first thing said, and how to stop the next.
        let (_server, port, said) = started(&[], folder.path());
        assert_eq!(said, ["Press Ctrl+C to stop."]);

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
        // What the page may load and run, as the page itself says, and
        // that no other site shows it in a frame.
        let source = std::fs::read_to_string("web/index.html").unwrap();
        let carried = source
            .split_once("http-equiv=\"Content-Security-Policy\" content=\"")
            .and_then(|(_, rest)| rest.split_once('"'))
            .map(|(policy, _)| policy)
            .expect("the page carries its policy");
        assert!(
            head.contains(&format!(
                "\r\nContent-Security-Policy: {carried}; frame-ancestors 'none'\r\n"
            )),
            "{head}"
        );
        for header in [
            "X-Content-Type-Options: nosniff",
            "Referrer-Policy: no-referrer",
        ] {
            assert!(head.contains(header), "{header} is not in {head}");
        }
        // The page of the sources, with a note of its version: the build
        // of the program, then a fingerprint of the files of the page.
        let page = String::from_utf8(body).unwrap();
        let (before, after) = source.split_once("</head>").unwrap();
        let version = page
            .strip_prefix(before)
            .and_then(|rest| rest.strip_suffix(&format!("</head>{after}")))
            .and_then(|note| note.strip_prefix("<meta name=\"immunediscover-page\" content=\""))
            .and_then(|note| note.strip_suffix("\">\n"))
            .unwrap_or_else(|| panic!("no note of the version in:\n{page}"));
        let shown = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .arg("--version")
            .output()
            .unwrap();
        let build = String::from_utf8_lossy(&shown.stdout)
            .trim()
            .rsplit(' ')
            .next()
            .unwrap()
            .to_string();
        let files = version
            .strip_prefix(&format!("{build}-"))
            .unwrap_or_else(|| panic!("{version} is not of build {build}"));
        assert!(
            files.len() == 16 && files.bytes().all(|digit| digit.is_ascii_hexdigit()),
            "{version}"
        );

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

    #[test]
    fn analyses_are_kept_in_a_folder_of_the_serving_computer() {
        let folder = tempfile::tempdir().unwrap();
        // The folder is made, and named with the address.
        let (_server, port, said) = started(&["--work-dir", "kept/analyses"], folder.path());
        let kept = folder.path().join("kept/analyses").canonicalize().unwrap();
        assert_eq!(
            said,
            [
                format!("Analyses are kept in {}", kept.display()),
                "Press Ctrl+C to stop.".to_string()
            ]
        );
        // The page says where its analyses go; without the option it does not.
        let (status, head, page) = get(port, "/", false);
        let page = String::from_utf8(page).unwrap();
        assert_eq!(status, 200, "{head}");
        let note = format!(
            "<meta name=\"immunediscover-workdir\" content=\"{}\">",
            kept.display()
        );
        assert!(page.contains(&note), "{page}");
        assert!(!std::fs::read_to_string("web/index.html")
            .unwrap()
            .contains("immunediscover-workdir"));

        // What the page keeps is a file of the folder, and is read back from there.
        let host = format!("Host: localhost:{port}\r\nOrigin: http://localhost:{port}");
        let written = asked(
            port,
            &format!("PUT /workdir/plate7/files/alleles.tsv HTTP/1.1\r\n{host}\r\nContent-Length: 13\r\n\r\ndonor\tallele\n"),
        );
        assert_eq!(written.0, 204, "{}", written.1);
        assert_eq!(
            std::fs::read(kept.join("plate7/files/alleles.tsv")).unwrap(),
            b"donor\tallele\n"
        );
        assert_eq!(get(port, "/workdir/", false).2, b"[\"plate7\"]");
        assert_eq!(
            get(port, "/workdir/plate7/files/alleles.tsv", false).2,
            b"donor\tallele\n"
        );
        // A page of another site in the same browser does not reach it.
        let foreign = asked(
            port,
            &format!("DELETE /workdir/plate7 HTTP/1.1\r\nHost: localhost:{port}\r\nOrigin: https://elsewhere.example\r\n\r\n"),
        );
        assert_eq!(foreign.0, 403, "{}", foreign.1);
        assert!(kept.join("plate7/files/alleles.tsv").exists());
        let removed = asked(
            port,
            &format!("DELETE /workdir/plate7 HTTP/1.1\r\n{host}\r\n\r\n"),
        );
        assert_eq!(removed.0, 204, "{}", removed.1);
        assert!(!kept.join("plate7").exists());
    }

    /// What a server that was stopped left of a file it was receiving is
    /// gone when the server starts again; a name that was pointed at the
    /// server from elsewhere is refused, for the page and for the folder.
    #[test]
    fn a_new_start_clears_what_a_stopped_server_left() {
        let folder = tempfile::tempdir().unwrap();
        let below = folder.path().join("kept/plate7/files");
        std::fs::create_dir_all(&below).unwrap();
        let left = below.join(".part-19849-0");
        std::fs::write(&left, vec![b'x'; 300_000]).unwrap();
        let long_ago = std::time::SystemTime::now() - std::time::Duration::from_secs(600);
        std::fs::File::options()
            .write(true)
            .open(&left)
            .unwrap()
            .set_modified(long_ago)
            .unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        assert!(!left.exists());
        assert!(below.exists());
        for request in [
            "GET / HTTP/1.1\r\nHost: evil.example\r\n\r\n".to_string(),
            format!("GET /workdir/ HTTP/1.1\r\nHost: evil.example:{port}\r\n\r\n"),
        ] {
            let (status, head, body) = asked(port, &request);
            assert_eq!(status, 403, "{head}");
            assert!(!String::from_utf8_lossy(&body).contains("plate7"), "{head}");
        }
        assert_eq!(get(port, "/workdir/", false).2, b"[\"plate7\"]");
    }

    /// A folder belongs to one server. A second server started on it is
    /// refused before it touches anything, with the number of the
    /// process of the first: the file the first is writing stays, and
    /// the first goes on serving.
    #[test]
    fn a_second_server_on_one_folder_is_refused() {
        let folder = tempfile::tempdir().unwrap();
        let (first, port, _) = started(&["--work-dir", "kept"], folder.path());
        let writing = folder.path().join("kept/plate7/.part-1-0");
        std::fs::create_dir_all(writing.parent().unwrap()).unwrap();
        std::fs::write(&writing, b"half").unwrap();
        let second = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(["serve", "--port", "0", "--work-dir", "kept"])
            .current_dir(folder.path())
            .output()
            .unwrap();
        let said = String::from_utf8_lossy(&second.stderr);
        assert_eq!(second.status.code(), Some(1), "{said}");
        assert!(
            said.contains(&format!(
                "kept (--work-dir): another immunediscover serve (process {}) keeps its analyses in this folder",
                first.0.id()
            )),
            "{said}"
        );
        assert!(said.contains("Stop that server first"), "{said}");
        assert!(writing.exists());
        assert_eq!(get(port, "/workdir/", false).2, b"[\"plate7\"]");
    }

    /// A writer can say which file it replaces, by the tag it was read
    /// with, or that there is none yet. Of two that saw the same and
    /// write at once one is taken, and the other is told; what is there
    /// is the file of the one that was taken.
    #[test]
    fn of_two_writers_that_saw_the_same_file_one_replaces_it() {
        let folder = tempfile::tempdir().unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        let path = "plate7/analysis.json";
        for round in 0..40 {
            let (status, head, _) = get(port, &format!("/workdir/{path}"), false);
            let seen = match status {
                404 => "If-None-Match: *\r\n".to_string(),
                _ => format!("If-Match: {}\r\n", tag_in(&head).expect("a file has a tag")),
            };
            let contents = ["a", "b"].map(|name| format!("{round} of {name}").repeat(2000));
            let answers = std::thread::scope(|scope| {
                contents
                    .each_ref()
                    .map(|content| scope.spawn(|| put(port, path, content.as_bytes(), &seen)))
                    .map(|writer| writer.join().unwrap())
            });
            let taken = answers.each_ref().map(|(status, _)| *status == 204);
            assert_eq!(
                taken.iter().filter(|taken| **taken).count(),
                1,
                "{answers:?}"
            );
            let (one, other) = if taken[0] { (0, 1) } else { (1, 0) };
            assert_eq!(answers[other].0, 412, "{answers:?}");
            // The answer to the one that was taken gives the tag of its file.
            let (_, head, content) = get(port, &format!("/workdir/{path}"), false);
            assert_eq!(content, contents[one].as_bytes());
            assert_eq!(tag_in(&answers[one].1), tag_in(&head));
            if round == 20 {
                assert_eq!(delete(port, path).0, 204);
            }
        }
        // A file that was deleted since is not the one that was seen.
        let (_, head, _) = get(port, &format!("/workdir/{path}"), false);
        let seen = format!("If-Match: {}\r\n", tag_in(&head).unwrap());
        assert_eq!(delete(port, "plate7").0, 204);
        assert_eq!(put(port, path, b"{}", &seen).0, 412);
        assert!(!folder.path().join("kept/plate7").exists());
    }

    /// With few open files allowed, the server answers as many browsers
    /// at once as leave room for the files they send: twenty that send a
    /// file at the same moment, slowly, are all written. (With 64 places
    /// whatever the limit, files could not be opened, and some of them
    /// were refused.)
    #[cfg(unix)]
    #[test]
    fn few_open_files_make_browsers_wait_and_not_fail() {
        let folder = tempfile::tempdir().unwrap();
        let program = env!("CARGO_BIN_EXE_immunediscover");
        let mut child = Command::new("sh")
            .args([
                "-c",
                "ulimit -n 40 && exec \"$0\" serve --port 0 --work-dir kept",
                program,
            ])
            .current_dir(folder.path())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut said = BufReader::new(child.stdout.take().unwrap());
        let _server = Server(child);
        let mut first = String::new();
        said.read_line(&mut first).unwrap();
        let port: u16 = first
            .trim_end()
            .rsplit(':')
            .next()
            .and_then(|port| port.trim_end_matches('/').parse().ok())
            .unwrap_or_else(|| panic!("no port in: {first}"));
        let content = vec![b'x'; 2000];
        let statuses: Vec<u16> = std::thread::scope(|scope| {
            let writers: Vec<_> = (0..20)
                .map(|number| {
                    let content = &content;
                    scope.spawn(move || {
                        let path = format!("plate{number}/files/a.tsv");
                        let mut stream = begun(port, &path, content.len(), "");
                        for piece in content.chunks(500) {
                            stream.write_all(piece).unwrap();
                            std::thread::sleep(std::time::Duration::from_millis(200));
                        }
                        answered(stream).0
                    })
                })
                .collect();
            writers
                .into_iter()
                .map(|writer| writer.join().unwrap())
                .collect()
        });
        assert_eq!(statuses, [204; 20]);
        for number in 0..20 {
            let written = folder
                .path()
                .join(format!("kept/plate{number}/files/a.tsv"));
            assert_eq!(std::fs::read(written).unwrap(), content);
        }
    }

    /// While two browsers write one file again and again, whoever reads
    /// it gets one of their files, as a whole.
    #[test]
    fn a_file_is_read_whole_while_two_writers_replace_it() {
        let folder = tempfile::tempdir().unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        let path = "plate7/files/alleles.tsv";
        let contents = [vec![b'a'; 700_000], vec![b'b'; 400_000]];
        assert_eq!(put(port, path, &contents[0], "").0, 204);
        std::thread::scope(|scope| {
            let writers = contents.each_ref().map(|content| {
                scope.spawn(move || {
                    for _ in 0..30 {
                        // In two pieces, so that the two arrive side by side.
                        let mut stream = begun(port, path, content.len(), "");
                        let (first, second) = content.split_at(content.len() / 2);
                        stream.write_all(first).unwrap();
                        std::thread::sleep(std::time::Duration::from_millis(2));
                        stream.write_all(second).unwrap();
                        assert_eq!(answered(stream).0, 204);
                    }
                })
            });
            while writers.iter().any(|writer| !writer.is_finished()) {
                let (status, head, read) = get(port, &format!("/workdir/{path}"), false);
                assert_eq!(status, 200, "{head}");
                assert!(contents.contains(&read), "a mixed or cut file was read");
            }
        });
        let below = folder.path().join("kept/plate7/files");
        assert_eq!(std::fs::read_dir(below).unwrap().count(), 1);
    }

    /// An analysis is there with all its files or not at all, also while
    /// files are sent to it as it is deleted.
    #[test]
    fn an_analysis_is_deleted_whole_while_files_are_sent_to_it() {
        let folder = tempfile::tempdir().unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        let files = folder.path().join("kept/plate7/files");
        let deleted = std::sync::atomic::AtomicBool::new(false);
        for _ in 0..15 {
            std::fs::create_dir_all(&files).unwrap();
            for number in 0..400 {
                std::fs::write(files.join(format!("table-{number}.tsv")), b"donor\n").unwrap();
            }
            deleted.store(false, std::sync::atomic::Ordering::SeqCst);
            std::thread::scope(|scope| {
                let done = || deleted.load(std::sync::atomic::Ordering::SeqCst);
                for sender in 0..2 {
                    scope.spawn(move || {
                        while !done() {
                            // Before it is deleted, while it is, or after: written or not, and no fault of the server.
                            let path = format!("plate7/files/table-{sender}.tsv");
                            let (status, head) = put(port, &path, b"donor\n", "");
                            assert!(matches!(status, 204 | 409), "{head}");
                        }
                    });
                }
                scope.spawn(move || {
                    while !done() {
                        let (status, _, names) = get(port, "/workdir/plate7/files/", false);
                        let count = names.iter().filter(|byte| **byte == b',').count() + 1;
                        // All of them, or the few that were sent after it was deleted.
                        assert!(
                            status == 404 || count >= 400 || count <= 2,
                            "{count} of 400 files are there"
                        );
                    }
                });
                std::thread::sleep(std::time::Duration::from_millis(10));
                let (status, head) = delete(port, "plate7");
                deleted.store(true, std::sync::atomic::Ordering::SeqCst);
                assert_eq!(status, 204, "{head}");
            });
            assert_eq!(delete(port, "plate7").0, 204);
        }
        // Nothing is left of them, seen or hidden.
        let left: Vec<_> = std::fs::read_dir(folder.path().join("kept"))
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        assert_eq!(left, [".serve.lock"]);
    }

    /// What was sent of a file that broke off is gone, with the folders
    /// that were made for it; and an analysis that was deleted while a
    /// file was on its way does not come back with that file.
    #[test]
    fn a_file_that_does_not_arrive_leaves_nothing() {
        let folder = tempfile::tempdir().unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        let kept = folder.path().join("kept");
        let mut stream = begun(port, "plate7/files/split/reads.tsv", 10, "");
        stream.write_all(b"half").unwrap();
        stream.shutdown(std::net::Shutdown::Write).unwrap();
        assert_eq!(answered(stream).0, 400);
        assert!(!kept.join("plate7").exists());

        assert_eq!(put(port, "plate7/analysis.json", b"{}", "").0, 204);
        let mut stream = begun(port, "plate7/files/reads.tsv", 10, "");
        stream.write_all(b"half").unwrap();
        while !kept.join("plate7/files").exists() {
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        assert_eq!(delete(port, "plate7").0, 204);
        stream.write_all(b"--half").unwrap();
        let (status, _, said) = answered(stream);
        let said = String::from_utf8_lossy(&said);
        assert_eq!(status, 409, "{said}");
        assert!(
            said.contains("was deleted while the file arrived"),
            "{said}"
        );
        assert!(!kept.join("plate7").exists());
    }

    /// The page keeps analyses in the folder of a real server with its
    /// own code (`web/js/kept.js`, run by `web/test/kept-served.mjs`):
    /// work files of the program are left out, files lie under their
    /// names, what a page did not get stays part of the analysis, and a
    /// page that keeps an analysis another changed since writes nothing.
    /// Without node, there is nothing to run the page's code with, and
    /// the test says so.
    #[test]
    fn the_page_and_the_server_keep_analyses_together() {
        if Command::new("node").arg("--version").output().is_err() {
            eprintln!("node is not installed: the page's code for keeping analyses was not run against the server");
            return;
        }
        let folder = tempfile::tempdir().unwrap();
        let (_server, port, _) = started(&["--work-dir", "kept"], folder.path());
        let kept = folder.path().join("kept");
        let output = Command::new("node")
            .arg("web/test/kept-served.mjs")
            .arg(port.to_string())
            .arg(&kept)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        // What the page left is what the guide says lies in the folder.
        let mut files = Vec::new();
        files_below(&kept, &mut files);
        let mut names: Vec<String> = files
            .iter()
            .map(|file| {
                file.strip_prefix(&kept)
                    .unwrap()
                    .to_string_lossy()
                    .replace('\\', "/")
            })
            .collect();
        names.sort();
        let longest = "名".repeat(85);
        let mut expected = vec![
            "2026-12-15-100000-alleles/analysis.json".to_string(),
            "2026-12-15-100000-alleles/files/alleles.tsv.gz".to_string(),
            "2026-12-15-100000-alleles/files/demux.tsv.gz".to_string(),
            "2026-12-15-100100-names/analysis.json".to_string(),
            "2026-12-15-100100-names/files/plate 1 (run A).fastq.gz".to_string(),
            "2026-12-15-100100-names/files/split/donor-01.fastq.gz".to_string(),
            format!("2026-12-15-100100-names/files/{longest}"),
            "2026-12-15-100200-lost/analysis.json".to_string(),
            "2026-12-15-100200-lost/files/alleles.tsv.gz".to_string(),
            "2026-12-15-100200-lost/files/exact.tsv.gz".to_string(),
            // The lock of the server, while it runs.
            ".serve.lock".to_string(),
        ];
        expected.sort();
        assert_eq!(names, expected);
    }
}
