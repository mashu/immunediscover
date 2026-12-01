//! The log of what was run.
//!
//! Every run appends to one file in the folder it was started from
//! (`immunediscover.log`, or the file named with `--log`): the command
//! line as it can be pasted into a shell, the version and the folder,
//! every message, and how the run ended with the time it took.
//!
//! Each line starts with the time and the process number, so that runs
//! working in the same folder at the same time can be told apart:
//!
//! ```text
//! 2026-11-30 21:45:02 [4711] $ immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv
//! 2026-11-30 21:45:02 [4711]   version 0.7.0, in /data/plate1
//! 2026-11-30 21:45:09 [4711]   Loaded 96,000 reads
//! 2026-11-30 21:45:31 [4711] ! warning text
//! 2026-11-30 21:46:40 [4711] = finished in 1 min 38 s
//! ```
//!
//! The marks: `$` the command, `!` a warning, `E` an error, `=` the end.
//! A command without an end line was interrupted.

use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use super::spoken_duration;

/// The log file used when none is named.
pub const DEFAULT_LOG_FILE: &str = "immunediscover.log";

/// What a line of the log is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mark {
    Command,
    Info,
    Warning,
    Error,
    End,
}

impl Mark {
    fn sign(self) -> char {
        match self {
            Mark::Command => '$',
            Mark::Info => ' ',
            Mark::Warning => '!',
            Mark::Error => 'E',
            Mark::End => '=',
        }
    }
}

struct RunLog {
    file: File,
    path: PathBuf,
    started: Instant,
}

static LOG: Mutex<Option<RunLog>> = Mutex::new(None);

/// An argument as it can be typed in a shell.
pub fn shell_quoted(argument: &str) -> String {
    let plain = !argument.is_empty()
        && argument
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "_@%+=:,./-".contains(c));
    if plain {
        argument.to_string()
    } else {
        format!("'{}'", argument.replace('\'', r"'\''"))
    }
}

/// One line of the log; a message of several lines gives several.
fn formatted(time: &str, process: u32, mark: Mark, text: &str) -> String {
    let mut lines = String::new();
    for line in text.lines() {
        lines.push_str(&format!("{time} [{process}] {} {line}\n", mark.sign()));
    }
    lines
}

fn now() -> String {
    chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string()
}

/// Start the log of this run: the command line, the version and the
/// folder are written to `path`, and later messages follow them.
pub fn start(path: &Path, version: &str, arguments: &[String]) -> std::io::Result<()> {
    let file = OpenOptions::new().create(true).append(true).open(path)?;
    let command: Vec<String> = std::iter::once("immunediscover".to_string())
        .chain(arguments.iter().map(|argument| shell_quoted(argument)))
        .collect();
    let folder = std::env::current_dir()
        .map(|folder| folder.display().to_string())
        .unwrap_or_else(|_| "an unknown folder".to_string());
    *LOG.lock().unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(RunLog {
        file,
        path: path.to_path_buf(),
        started: Instant::now(),
    });
    write(Mark::Command, &command.join(" "));
    write(Mark::Info, &format!("version {version}, in {folder}"));
    Ok(())
}

/// Append a message to the log, if one was started. A log that cannot be
/// written is given up without a word: the run matters more.
pub fn write(mark: Mark, text: &str) {
    let mut log = LOG.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some(run) = log.as_mut() {
        // One write per message, so that lines of runs working in the
        // same folder do not run into each other.
        let lines = formatted(&now(), crate::platform::process_id(), mark, text);
        if run.file.write_all(lines.as_bytes()).is_err() {
            *log = None;
        }
    }
}

/// The file of the log, if one is being written.
pub fn path() -> Option<PathBuf> {
    LOG.lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .as_ref()
        .map(|run| run.path.clone())
}

/// End the log of this run: `failure` is the error it stopped on, if
/// any. Returns the time the run took, in seconds.
pub fn finish(failure: Option<&str>) -> Option<f64> {
    let seconds = LOG
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .as_ref()
        .map(|run| run.started.elapsed().as_secs_f64())?;
    match failure {
        Some(error) => {
            write(Mark::Error, error);
            write(
                Mark::End,
                &format!("failed after {}", spoken_duration(seconds)),
            );
        }
        None => write(
            Mark::End,
            &format!("finished in {}", spoken_duration(seconds)),
        ),
    }
    *LOG.lock().unwrap_or_else(|poisoned| poisoned.into_inner()) = None;
    Some(seconds)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arguments_are_written_as_they_are_typed() {
        assert_eq!(shell_quoted("demux.tsv.gz"), "demux.tsv.gz");
        assert_eq!(shell_quoted("--min-ratio=0.1"), "--min-ratio=0.1");
        assert_eq!(shell_quoted("plates/*.tsv.gz"), "'plates/*.tsv.gz'");
        assert_eq!(shell_quoted("-task blastn"), "'-task blastn'");
        assert_eq!(shell_quoted(">="), "'>='");
        assert_eq!(shell_quoted("it's"), r"'it'\''s'");
        assert_eq!(shell_quoted(""), "''");
    }

    #[test]
    fn every_line_carries_time_process_and_mark() {
        assert_eq!(
            formatted(
                "2026-11-30 21:45:02",
                4711,
                Mark::Command,
                "immunediscover search exact"
            ),
            "2026-11-30 21:45:02 [4711] $ immunediscover search exact\n"
        );
        assert_eq!(
            formatted("2026-11-30 21:45:02", 4711, Mark::Warning, "first\nsecond"),
            "2026-11-30 21:45:02 [4711] ! first\n2026-11-30 21:45:02 [4711] ! second\n"
        );
        assert_eq!(
            formatted("t", 1, Mark::End, "finished in 1.0 s"),
            "t [1] = finished in 1.0 s\n"
        );
    }
}
