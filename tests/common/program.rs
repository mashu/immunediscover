//! Running the program as a user runs it.

use std::path::Path;
use std::process::{Command, Output};

pub fn run(dir: &Path, arguments: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts");
    assert!(
        output.status.success(),
        "immunediscover {} failed:\n{}{}",
        arguments.join(" "),
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// Run a command that has to fail, and return what it printed.
pub fn failed(dir: &Path, arguments: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts");
    assert!(
        !output.status.success(),
        "immunediscover {} was expected to fail:\n{}",
        arguments.join(" "),
        printed(&output)
    );
    printed(&output)
}

pub fn printed(output: &Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    )
}

pub fn blastn_available() -> bool {
    let found = Command::new("blastn").arg("-version").output().is_ok();
    if !found && std::env::var_os("IMMUNEDISCOVER_REQUIRE_BLAST").is_some() {
        panic!("blastn is required for this run (IMMUNEDISCOVER_REQUIRE_BLAST) but was not found");
    }
    found
}

/// What keeps a run out of the log and its charts out of what it prints.
pub const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// The arguments with [`QUIET`] after them.
fn quietly<'a>(arguments: &[&'a str]) -> Vec<&'a str> {
    arguments.iter().chain(QUIET.iter()).copied().collect()
}

/// Run a command that has to succeed, without a log and without charts,
/// and return what it printed.
pub fn quiet(dir: &Path, arguments: &[&str]) -> String {
    printed(&run(dir, &quietly(arguments)))
}

/// Run a command that has to fail, without a log and without charts, and
/// return what it printed.
pub fn refused(dir: &Path, arguments: &[&str]) -> String {
    failed(dir, &quietly(arguments))
}

/// Run a command without a log and without charts, whatever the outcome.
pub fn launch(dir: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(quietly(arguments))
        .current_dir(dir)
        .output()
        .expect("the program starts")
}

/// Run a command that has to stop with `code` (1 for wrong input, 2 for a
/// wrong command line), without a log and without charts, and return what
/// it printed.
pub fn refused_with(code: i32, dir: &Path, arguments: &[&str]) -> String {
    let output = launch(dir, arguments);
    assert_eq!(
        output.status.code(),
        Some(code),
        "immunediscover {}:\n{}",
        arguments.join(" "),
        printed(&output)
    );
    printed(&output)
}
