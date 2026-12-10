//! Puts the web app into the program, for `immunediscover serve`.
//!
//! With the feature `serve` every file of the page (`web/`, as
//! `scripts/web-app.sh copy` hands it to a web server) is compressed and
//! built into the program, with a list of them for `src/serve/page.rs`.
//! Without the feature nothing is done and the program has no page.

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

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var_os("CARGO_FEATURE_SERVE").is_none() {
        return;
    }
    let web =
        PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").expect("set by cargo")).join("web");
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

/// A number that changes when the content does (FNV-1a): the browser
/// asks with it whether its copy of a file is still the one served.
fn fingerprint(content: &[u8]) -> u64 {
    content
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |hash: u64, byte| {
            (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
        })
}
