//! What is found out when the program is built.
//!
//! The build: a fingerprint of the sources the program is built from
//! (`src/`, `build.rs`, `Cargo.toml`, `Cargo.lock`), handed to the program
//! as `IMMUNEDISCOVER_BUILD`. `--version` shows it, and the record of a
//! run names it: two programs built from different sources never take
//! each other's results for their own (`src/io/record.rs`).
//!
//! The web app, for `immunediscover serve`: with the feature `serve`
//! every file of the page (`web/`, as `scripts/web-app.sh copy` hands it
//! to a web server) is compressed and built into the program, with a list
//! of them for `src/serve/page.rs`. Without the feature the program has
//! no page.

use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};

/// What a browser asks for; the tests of the page stay behind.
const FILES: [&str; 2] = ["index.html", "sw.js"];
const FOLDERS: [&str; 6] = ["css", "js", "fonts", "example", "db", "bin"];

/// The program for the browser, built by `scripts/web-app.sh build`.
const PROGRAM: &str = "bin/immunediscover.wasm";

/// Files that are compressed already: packing them again gains nothing.
const PACKED_ALREADY: [&str; 4] = ["gz", "woff2", "png", "zip"];

/// What the program is built from: every file below `src/`, and these.
const SOURCES: [&str; 3] = ["build.rs", "Cargo.toml", "Cargo.lock"];

fn main() {
    let root = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").expect("set by cargo"));
    println!("cargo:rerun-if-changed=src");
    for file in SOURCES {
        println!("cargo:rerun-if-changed={file}");
    }
    println!(
        "cargo:rustc-env=IMMUNEDISCOVER_BUILD={:016x}",
        build_of(&root)
    );
    if std::env::var_os("CARGO_FEATURE_SERVE").is_none() {
        return;
    }
    let web = root.join("web");
    let out = PathBuf::from(std::env::var_os("OUT_DIR").expect("set by cargo")).join("page");
    for part in FILES.iter().chain(&FOLDERS) {
        println!("cargo:rerun-if-changed={}", web.join(part).display());
    }
    if !web.join(PROGRAM).is_file() {
        panic!(
            "\n\nThe feature `serve` builds the web app into the program, and the program for the \
             browser is missing: {}.\nBuild it first with: scripts/web-app.sh build\n\n",
            web.join(PROGRAM).display()
        );
    }

    let mut files: Vec<PathBuf> = FILES.iter().map(|file| web.join(file)).collect();
    for folder in FOLDERS {
        collect(&web.join(folder), &mut files);
    }
    files.sort();

    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).expect("the folder for the page can be made");
    let mut list = String::from("&[\n");
    for (number, file) in files.iter().enumerate() {
        let content =
            std::fs::read(file).unwrap_or_else(|error| panic!("{}: {error}", file.display()));
        let packed = !file
            .extension()
            .and_then(|extension| extension.to_str())
            .is_some_and(|extension| PACKED_ALREADY.contains(&extension));
        let stored = if packed {
            gzipped(&content)
        } else {
            content.clone()
        };
        let kept = out.join(number.to_string());
        std::fs::write(&kept, stored).expect("the folder for the page can be written to");
        let path = file
            .strip_prefix(&web)
            .expect("found under web/")
            .components()
            .map(|part| part.as_os_str().to_string_lossy())
            .collect::<Vec<_>>()
            .join("/");
        writeln!(
            list,
            "    File {{ path: {path:?}, body: include_bytes!({kept:?}), packed: {packed}, tag: \"{:016x}\" }},",
            fingerprint(&content)
        )
        .expect("writing to a string");
    }
    list.push_str("]\n");
    std::fs::write(out.join("files.rs"), list).expect("the folder for the page can be written to");
}

/// Every file below `folder`.
fn collect(folder: &Path, files: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(folder) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            collect(&path, files);
        } else {
            files.push(path);
        }
    }
}

fn gzipped(content: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
    encoder.write_all(content).expect("writing to memory");
    encoder.finish().expect("writing to memory")
}

/// The fingerprint of the sources below `root`: of the name and the
/// content of every file, in the order of the names. The same sources
/// give the same number wherever and whenever they are built: nothing of
/// the machine, the time or a version control system goes into it, and
/// the ends of lines count as written with a line feed only, as a
/// checkout on Windows may write them otherwise.
fn build_of(root: &Path) -> u64 {
    let mut files = Vec::new();
    collect(&root.join("src"), &mut files);
    files.extend(SOURCES.iter().map(|file| root.join(file)));
    let mut named: Vec<(String, PathBuf)> = files
        .into_iter()
        .filter(|file| file.is_file())
        .map(|file| {
            let name = file
                .strip_prefix(root)
                .expect("found under the folder of the sources")
                .components()
                .map(|part| part.as_os_str().to_string_lossy())
                .collect::<Vec<_>>()
                .join("/");
            (name, file)
        })
        .collect();
    named.sort();
    let mut hash = FNV_START;
    for (name, file) in named {
        let content =
            std::fs::read(&file).unwrap_or_else(|error| panic!("{}: {error}", file.display()));
        let content: Vec<u8> = content
            .iter()
            .enumerate()
            .filter(|(at, byte)| !(**byte == b'\r' && content.get(at + 1) == Some(&b'\n')))
            .map(|(_, byte)| *byte)
            .collect();
        // The lengths go in as well: no two lists of files read as the
        // same run of bytes.
        for part in [
            &(name.len() as u64).to_le_bytes()[..],
            name.as_bytes(),
            &(content.len() as u64).to_le_bytes()[..],
            &content,
        ] {
            hash = fnv(hash, part);
        }
    }
    hash
}

const FNV_START: u64 = 0xcbf2_9ce4_8422_2325;

/// FNV-1a, continued from `hash` over `bytes`.
fn fnv(hash: u64, bytes: &[u8]) -> u64 {
    bytes.iter().fold(hash, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// A number that changes when the content does (FNV-1a): the browser
/// asks with it whether its copy of a file is still the one served.
fn fingerprint(content: &[u8]) -> u64 {
    fnv(FNV_START, content)
}
