//! The log of what was run, and the colours on the terminal.

use std::path::Path;
use std::process::{Command, Output};

fn folder() -> tempfile::TempDir {
    let dir = tempfile::tempdir().expect("a temporary folder");
    std::fs::write(dir.path().join("t.tsv"), "a\tb\n3\tx\n1\ty\n").expect("a table");
    dir
}

fn run(dir: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .env_remove("NO_COLOR")
        .output()
        .expect("the program starts")
}

fn log(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap_or_default()
}

/// The lines of a log without time and process number.
fn marks(log: &str) -> Vec<String> {
    log.lines()
        .map(|line| {
            let (_, rest) = line.split_once("] ").expect("time and process number");
            rest.to_string()
        })
        .collect()
}

#[test]
fn a_run_is_logged_with_its_command_messages_and_end() {
    let dir = folder();
    let output = run(
        dir.path(),
        &["table", "sort", "t.tsv", "sorted.tsv", "-c", "a"],
    );
    assert!(output.status.success());
    let text = log(dir.path(), "immunediscover.log");
    let lines = marks(&text);
    assert_eq!(
        lines[0],
        "$ immunediscover table sort t.tsv sorted.tsv -c a"
    );
    assert!(lines[1].starts_with(&format!("  version {}, in ", env!("CARGO_PKG_VERSION"))));
    assert!(lines[1].ends_with(
        dir.path()
            .canonicalize()
            .unwrap()
            .file_name()
            .unwrap()
            .to_str()
            .unwrap()
    ));
    assert!(lines.contains(&"  Loading input file: t.tsv".to_string()));
    assert!(lines.last().unwrap().starts_with("= finished in "));
    // Every line starts with the time and the process number.
    for line in text.lines() {
        let (time, rest) = line.split_at(19);
        assert!(
            chrono::NaiveDateTime::parse_from_str(time, "%Y-%m-%d %H:%M:%S").is_ok(),
            "{line}"
        );
        assert!(rest.starts_with(" ["), "{line}");
    }

    // A second run is added below the first.
    run(
        dir.path(),
        &["table", "select", "t.tsv", "one.tsv", "-c", "b"],
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    let commands: Vec<&String> = lines.iter().filter(|line| line.starts_with("$ ")).collect();
    assert_eq!(commands.len(), 2);
    assert_eq!(
        commands[1],
        "$ immunediscover table select t.tsv one.tsv -c b"
    );
}

#[test]
fn the_logged_command_can_be_pasted_into_a_shell() {
    let dir = folder();
    run(
        dir.path(),
        &[
            "table",
            "filter",
            "t.tsv",
            "big.tsv",
            "-c",
            "a",
            "--operator",
            ">=",
            "--threshold",
            "2",
        ],
    );
    run(dir.path(), &["table", "collect", "t*.tsv", "all.tsv"]);
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines.contains(
        &"$ immunediscover table filter t.tsv big.tsv -c a --operator '>=' --threshold 2"
            .to_string()
    ));
    assert!(lines.contains(&"$ immunediscover table collect 't*.tsv' all.tsv".to_string()));
}

#[test]
fn a_failed_run_is_logged_with_its_error() {
    let dir = folder();
    let output = run(
        dir.path(),
        &["table", "select", "t.tsv", "o.tsv", "-c", "zz"],
    );
    assert_eq!(output.status.code(), Some(1));
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines
        .iter()
        .any(|line| line.starts_with("E error: t.tsv: there is no column 'zz'")));
    assert!(lines.last().unwrap().starts_with("= failed after "));

    // A warning is marked.
    std::fs::write(dir.path().join("twice.tsv"), "a\tb\n1\t2\na\tb\n").unwrap();
    run(
        dir.path(),
        &["table", "select", "twice.tsv", "o.tsv", "-c", "a"],
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines
        .iter()
        .any(|line| line.starts_with("! twice.tsv: 1 line repeats the first line")));
}

#[test]
fn the_log_can_be_moved_or_switched_off() {
    let dir = folder();
    let sort = ["table", "sort", "t.tsv", "s.tsv", "-c", "a"];
    let with = |extra: &[&'static str]| -> Vec<&'static str> {
        sort.iter().copied().chain(extra.iter().copied()).collect()
    };

    assert!(run(dir.path(), &with(&["--no-log"])).status.success());
    assert!(!dir.path().join("immunediscover.log").exists());

    assert!(run(dir.path(), &with(&["--log", "mine.log"]))
        .status
        .success());
    assert!(!dir.path().join("immunediscover.log").exists());
    assert!(marks(&log(dir.path(), "mine.log"))[0].starts_with("$ immunediscover table sort"));

    // Before the command, too.
    let before = [
        "--log",
        "first.log",
        "table",
        "sort",
        "t.tsv",
        "s.tsv",
        "-c",
        "a",
    ];
    assert!(run(dir.path(), &before).status.success());
    assert!(dir.path().join("first.log").exists());

    // A named log that cannot be written stops the run before any work.
    let refused = run(dir.path(), &with(&["--log", "nowhere/mine.log"]));
    assert_eq!(refused.status.code(), Some(1));
    let said = String::from_utf8_lossy(&refused.stderr);
    assert!(said.starts_with("error: nowhere/mine.log (log): the log cannot be written"));
    assert!(said.contains("use --no-log"));

    // Asking for help or mistyping a command is no run.
    run(dir.path(), &["table", "sort", "--help"]);
    run(dir.path(), &["table", "sort", "t.tsv"]);
    assert!(!dir.path().join("immunediscover.log").exists());
}

#[test]
fn colour_is_used_only_when_asked_for_or_on_a_terminal() {
    let dir = folder();
    let escape = '\u{1b}';
    let failing = ["table", "select", "t.tsv", "o.tsv", "-c", "zz"];

    // The output of a test is no terminal: no colour.
    let plain = run(dir.path(), &failing);
    let said = String::from_utf8_lossy(&plain.stderr);
    assert!(said.contains("error: t.tsv"));
    assert!(!said.contains(escape));

    let colored: Vec<&str> = failing
        .iter()
        .copied()
        .chain(["--color", "always"])
        .collect();
    let output = run(dir.path(), &colored);
    let said = String::from_utf8_lossy(&output.stderr);
    assert!(said.contains("\u{1b}[1;31merror:\u{1b}[0m t.tsv"), "{said}");

    std::fs::write(dir.path().join("twice.tsv"), "a\tb\n1\t2\na\tb\n").unwrap();
    let output = run(
        dir.path(),
        &[
            "table",
            "select",
            "twice.tsv",
            "o.tsv",
            "-c",
            "a",
            "--color=always",
        ],
    );
    let said = String::from_utf8_lossy(&output.stderr);
    assert!(
        said.contains("\u{1b}[1;33mwarning:\u{1b}[0m twice.tsv"),
        "{said}"
    );

    // The help and the answer to a mistyped command follow the choice.
    let help = run(
        dir.path(),
        &["--color", "always", "table", "sort", "--help"],
    );
    assert!(String::from_utf8_lossy(&help.stdout).contains(escape));
    let help = run(dir.path(), &["table", "sort", "--help"]);
    assert!(!String::from_utf8_lossy(&help.stdout).contains(escape));
    let mistyped = run(
        dir.path(),
        &["table", "sort", "--colour", "--color", "always"],
    );
    assert!(String::from_utf8_lossy(&mistyped.stderr).contains(escape));

    // The log never has colour.
    assert!(!log(dir.path(), "immunediscover.log").contains(escape));
    assert!(log(dir.path(), "immunediscover.log").contains("E error: t.tsv"));
}
