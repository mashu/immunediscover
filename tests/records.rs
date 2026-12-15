//! A command that is run a second time on the same files with the same
//! settings computes nothing; any change makes it compute anew.

mod common;

use std::path::Path;

use common::{demultiplexed, printed, run};

const EXACT: [&str; 7] = [
    "search",
    "exact",
    "demux.tsv.gz",
    "db.fasta",
    "exact.tsv",
    "-g",
    "V",
];

fn exact(dir: &Path, more: &[&str]) -> String {
    let arguments: Vec<&str> = EXACT.iter().chain(more).copied().collect();
    printed(&run(dir, &arguments))
}

fn bytes(dir: &Path, name: &str) -> Vec<u8> {
    std::fs::read(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The rows of a record: `(what, value, md5, bytes)`.
fn record(dir: &Path, name: &str) -> Vec<(String, String, String, String)> {
    let text = String::from_utf8(bytes(dir, name)).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("what\tvalue\tmd5\tbytes"));
    lines
        .map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            assert_eq!(cells.len(), 4, "{line}");
            (
                cells[0].to_string(),
                cells[1].to_string(),
                cells[2].to_string(),
                cells[3].to_string(),
            )
        })
        .collect()
}

/// The build of the program, as `--version` shows it: 16 digits.
fn build() -> String {
    let dir = tempfile::tempdir().unwrap();
    let shown = printed(&run(dir.path(), &["--version"]));
    let prefix = format!(
        "immunediscover {} (Rust), build ",
        env!("CARGO_PKG_VERSION")
    );
    let build = shown
        .trim()
        .strip_prefix(&prefix)
        .unwrap_or_else(|| panic!("{shown}"));
    assert!(
        build.len() == 16 && build.bytes().all(|b| b.is_ascii_hexdigit()),
        "{shown}"
    );
    build.to_string()
}

#[test]
fn a_result_that_is_already_there_is_not_computed_again() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    let first = exact(at, &["--no-plot"]);
    assert!(first.contains("Exact search data saved"), "{first}");
    assert!(!first.contains("already there"), "{first}");

    // The record: the program, the command without the options that leave
    // the result as it is, and every file with its checksum and size.
    let rows = record(at, "exact.tsv.run.tsv");
    assert!(rows[0].0 == "program" && rows[0].1.starts_with("immunediscover "));
    assert_eq!(rows[1].0, "command");
    assert_eq!(rows[1].1, EXACT.join(" "));
    let files: Vec<(&str, &str)> = rows[2..]
        .iter()
        .map(|row| (row.0.as_str(), row.1.as_str()))
        .collect();
    assert_eq!(
        files,
        [
            ("read", "db.fasta"),
            ("read", "demux.tsv.gz"),
            ("wrote", "exact.tsv.gz")
        ]
    );
    for row in &rows[2..] {
        assert_eq!(row.2.len(), 32, "{row:?}");
        assert_eq!(row.3, bytes(at, &row.1).len().to_string(), "{row:?}");
    }

    // The same command: nothing is computed, nothing is written, and the
    // run ends well. Options that leave the result as it is change nothing.
    let before = bytes(at, "exact.tsv.gz");
    std::fs::write(at.join("exact.tsv.gz.mark"), "").unwrap();
    for more in [&[][..], &["--no-plot", "--color", "never"][..]] {
        let said = exact(at, more);
        assert!(said.contains("exact.tsv.gz is already there"), "{said}");
        assert!(said.contains("add --again"), "{said}");
        assert!(!said.contains("Exact search data saved"), "{said}");
    }
    assert_eq!(bytes(at, "exact.tsv.gz"), before);
    std::fs::remove_file(at.join("exact.tsv.gz.mark")).unwrap();
    // The log says so too.
    let log = String::from_utf8(bytes(at, "immunediscover.log")).unwrap();
    assert!(log.contains("exact.tsv.gz is already there"), "{log}");

    // Asked to compute it anew, it does.
    let said = exact(at, &["--again", "--no-plot"]);
    assert!(said.contains("Exact search data saved"), "{said}");
    assert_eq!(bytes(at, "exact.tsv.gz"), before);
}

#[test]
fn any_change_makes_the_command_compute_anew() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    exact(at, &["--no-plot"]);
    let computed = |said: &str, why: &str| {
        assert!(said.contains("Exact search data saved"), "{said}");
        assert!(said.contains(why), "expected \"{why}\" in:\n{said}");
    };

    // Another setting.
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "the command or its settings are other ones");
    assert!(exact(at, &["-c", "3"]).contains("already there"));

    // A file that is read has changed: one allele more in the database.
    let mut database = String::from_utf8(bytes(at, "db.fasta")).unwrap();
    database.push_str(">IGHV9-9*01\nACGTACGTACGTACGTACGTACGTACGTACGT\n");
    std::fs::write(at.join("db.fasta"), database).unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "db.fasta has changed");
    assert!(exact(at, &["-c", "3"]).contains("already there"));

    // The result was changed, and then removed.
    std::fs::write(at.join("exact.tsv.gz"), "not the result").unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "exact.tsv.gz has changed");
    std::fs::remove_file(at.join("exact.tsv.gz")).unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "exact.tsv.gz is not there any more");

    // A record of another version of the program.
    let record = String::from_utf8(bytes(at, "exact.tsv.run.tsv")).unwrap();
    let older: String = record
        .lines()
        .map(|line| {
            if line.starts_with("program\t") {
                "program\timmunediscover 0.0.1\t\t\n".to_string()
            } else {
                format!("{line}\n")
            }
        })
        .collect();
    std::fs::write(at.join("exact.tsv.run.tsv"), older).unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    computed(&said, "it was written by immunediscover 0.0.1");

    // A file that is no record is taken for none.
    std::fs::write(at.join("exact.tsv.run.tsv"), "something else\n").unwrap();
    let said = exact(at, &["--no-plot", "-c", "3"]);
    assert!(said.contains("Exact search data saved"), "{said}");
    assert!(exact(at, &["-c", "3"]).contains("already there"));
}

#[test]
fn every_file_a_step_writes_is_in_its_record() {
    let (dir, _) = demultiplexed();
    let at = dir.path();
    // The table of reads of the plate, with what was written beside it.
    let rows = record(at, "demux.tsv.run.tsv");
    let wrote: Vec<&str> = rows
        .iter()
        .filter(|row| row.0 == "wrote")
        .map(|row| row.1.as_str())
        .collect();
    assert!(wrote.contains(&"demux.tsv.gz"), "{wrote:?}");
    assert!(wrote.len() > 1, "{wrote:?}");
    assert!(
        wrote.iter().all(|name| name.starts_with("demux.tsv")),
        "{wrote:?}"
    );
    let read: Vec<&str> = rows
        .iter()
        .filter(|row| row.0 == "read")
        .map(|row| row.1.as_str())
        .collect();
    assert_eq!(read, ["indices.tsv", "plate.fastq"]);

    // A second result named by an option is in the record as well, and
    // the command is not done while it is missing.
    exact(at, &["--no-plot"]);
    let haplotypes = [
        "analyze",
        "haplotypes",
        "exact.tsv.gz",
        "haplotypes.tsv",
        "--donors-output",
        "donors.tsv",
        "--pairs-output",
        "pairs.tsv",
    ];
    run(at, &haplotypes);
    let wrote: Vec<String> = record(at, "haplotypes.tsv.run.tsv")
        .into_iter()
        .filter(|row| row.0 == "wrote")
        .map(|row| row.1)
        .collect();
    assert_eq!(wrote, ["donors.tsv", "haplotypes.tsv", "pairs.tsv"]);
    assert!(printed(&run(at, &haplotypes)).contains("are already there"));
    std::fs::remove_file(at.join("donors.tsv")).unwrap();
    let said = printed(&run(at, &haplotypes));
    assert!(said.contains("donors.tsv is not there any more"), "{said}");
    assert!(at.join("donors.tsv").is_file());

    // A command that stops with an error leaves no record.
    let failed = common::failed(
        at,
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "missing.fasta",
            "no.tsv",
            "-g",
            "V",
        ],
    );
    assert!(failed.contains("missing.fasta"), "{failed}");
    assert!(!at.join("no.tsv.run.tsv").exists());
}

/// The build is the fingerprint of the sources and of nothing else: not
/// of the machine, the folder or the time. It is computed here once
/// more, from the files the program was built from: the name and the
/// content of each (FNV-1a, each with its length before it), in the
/// order of the names.
#[test]
fn the_build_is_the_fingerprint_of_the_sources() {
    fn below(folder: &Path, found: &mut Vec<std::path::PathBuf>) {
        for entry in std::fs::read_dir(folder).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                below(&path, found);
            } else {
                found.push(path);
            }
        }
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    below(&root.join("src"), &mut files);
    files.extend(
        ["build.rs", "Cargo.toml", "Cargo.lock"]
            .iter()
            .map(|name| root.join(name))
            .filter(|file| file.is_file()),
    );
    let mut sources: Vec<(String, Vec<u8>)> = files
        .iter()
        .map(|file| {
            let name: Vec<&str> = file
                .strip_prefix(root)
                .unwrap()
                .iter()
                .map(|part| part.to_str().unwrap())
                .collect();
            // A line ends with a line feed, however it was checked out.
            let content = String::from_utf8(std::fs::read(file).unwrap())
                .unwrap()
                .replace("\r\n", "\n");
            (name.join("/"), content.into_bytes())
        })
        .collect();
    sources.sort();
    let mut fingerprint: u64 = 0xcbf2_9ce4_8422_2325;
    let mut add = |bytes: &[u8]| {
        for byte in bytes {
            fingerprint = (fingerprint ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3);
        }
    };
    for (name, content) in &sources {
        add(&(name.len() as u64).to_le_bytes());
        add(name.as_bytes());
        add(&(content.len() as u64).to_le_bytes());
        add(content);
    }
    assert_eq!(build(), format!("{fingerprint:016x}"));
}
