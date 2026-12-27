//! The log of what was run.
//!
//! Every run appends to one file in the folder it was started from
//! (`immunediscover.log`, or the file named with `--log`): the command
//! line as it can be pasted into a shell, under the name the program was
//! started with, the version and the folder, every message, and how the
//! run ended with the time it took.
//!
//! Each line starts with the time and the process number, so that runs
//! working in the same folder at the same time can be told apart:
//!
//! ```text
//! 2026-11-30 21:45:02 [4711] $ immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V
//! 2026-11-30 21:45:02 [4711]   version 0.15.0, in /data/plate1
//! 2026-11-30 21:45:02 [4711]   Counting the alleles of IGHV.fasta that lie unchanged in the reads of demux.tsv.gz
//! 2026-11-30 21:45:02 [4711]   Reading demux.tsv.gz.
//! 2026-11-30 21:45:31 [4711] ! 2 of 94 wells have too few reads to say what one copy of a gene gives there (reads of fewer than 3 genes, or fewer than 5 reads for one copy of every gene). Their rows have no `copies` and no `evidence`.
//! 2026-11-30 21:46:40 [4711] = finished in 1 min 38 s
//! ```
//!
//! The marks: `$` the command, `!` a warning, `E` an error, `=` the end.
//! A command without an end line was interrupted. A command that prints
//! its result and whose reader left (`... | head -1`) ends with
//! `= stopped printing after 0.1 s: the output was read no further`.
//!
//! A log that is there already is added to from the first line on. A
//! file that is not there yet, or is empty, is written only when the run
//! has named the files it reads and writes ([`open`]; the record of the
//! run, `io::record`, says when): until then the lines wait, so that a
//! run that is refused because its log would lie where one of its own
//! files lies leaves no file behind ([`give_up`]). A file named with
//! `--log` that holds something else than a log is refused at once
//! ([`Refused::NotALog`]): nothing is ever added to a table or to reads.
//!
//! The one file that is ever removed here is a log this run created
//! itself, a moment before the run is refused because of where that log
//! lies ([`give_up`]).

use std::fs::{File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use super::{program, spoken_duration};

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
    path: PathBuf,
    /// The file, once the log is begun in it.
    file: Option<File>,
    /// Whether this run created the file: it was not there before, and
    /// holds nothing but lines of this run.
    created: bool,
    /// The lines that wait for the file.
    waiting: String,
    /// Whether the file was named with `--log`: such a log must be
    /// written, the log of the folder is a convenience.
    named: bool,
    started: Instant,
}

static LOG: Mutex<Option<RunLog>> = Mutex::new(None);

fn log() -> std::sync::MutexGuard<'static, Option<RunLog>> {
    LOG.lock().unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// Why a file cannot take the log of a run.
#[derive(Debug)]
pub enum Refused {
    /// The file is there and holds something that is no log.
    NotALog,
    /// The file cannot be written.
    Unwritable(std::io::Error),
}

impl Refused {
    /// The refusal in words, for the log named `path`.
    pub fn said_of(&self, path: &Path) -> String {
        match self {
            Refused::NotALog => format!(
                "{} (log): this file is there already and holds something else than a log of immunediscover: the log of the run would be added to it. Name another file with --log",
                path.display()
            ),
            Refused::Unwritable(error) => format!(
                "{} (log): the log cannot be written: {}. Name another file with --log, or use --no-log",
                path.display(),
                crate::error::describe_io(error)
            ),
        }
    }
}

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

/// The arguments of a command line written with [`shell_quoted`], one
/// after the other with a blank between them; `None` for a line that
/// was not written so.
pub fn shell_words(line: &str) -> Option<Vec<String>> {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    let mut letters = line.chars();
    while let Some(letter) = letters.next() {
        match letter {
            ' ' => words.extend(word.take()),
            '\'' => {
                let quoted = word.get_or_insert_with(String::new);
                loop {
                    match letters.next()? {
                        '\'' => break,
                        letter => quoted.push(letter),
                    }
                }
            }
            '\\' => word
                .get_or_insert_with(String::new)
                .push(letters.next().filter(|next| *next == '\'')?),
            letter => word.get_or_insert_with(String::new).push(letter),
        }
    }
    words.extend(word);
    Some(words)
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

/// Whether `line` is laid out as a line of the log: the time, the
/// process number and a mark.
fn is_log_line(line: &str) -> bool {
    let (Some(time), Some(rest)) = (line.get(..19), line.get(19..)) else {
        return false;
    };
    chrono::NaiveDateTime::parse_from_str(time, "%Y-%m-%d %H:%M:%S").is_ok()
        && rest
            .strip_prefix(" [")
            .and_then(|rest| rest.split_once("] "))
            .is_some_and(|(process, said)| {
                !process.is_empty()
                    && process.bytes().all(|byte| byte.is_ascii_digit())
                    && said.starts_with(['$', ' ', '!', 'E', '='])
            })
}

/// Whether the file begins with a line of the log.
fn begins_as_log(path: &Path) -> bool {
    let mut start = Vec::new();
    File::open(path)
        .and_then(|file| file.take(256).read_to_end(&mut start))
        .is_ok()
        && String::from_utf8_lossy(&start)
            .lines()
            .next()
            .is_some_and(is_log_line)
}

/// Start the log of this run in `path`: the command line, the version
/// and the folder, and later messages after them. `named` says that the
/// file was named with `--log`.
///
/// A log that is there already is added to at once, and so is what is no
/// ordinary file (the screen, a pipe). A file that is not there yet, or
/// is empty, is begun by [`open`], and until then the lines wait. A
/// named file that holds something else than a log is refused; the log
/// of the folder is added to whatever its file holds, as its name is the
/// program's own.
pub fn start(path: &Path, version: &str, arguments: &[String], named: bool) -> Result<(), Refused> {
    let append = || {
        OpenOptions::new()
            .append(true)
            .open(path)
            .map_err(Refused::Unwritable)
    };
    let file = match std::fs::metadata(path) {
        Ok(found) if !found.is_file() => Some(append()?),
        Ok(found) if found.len() == 0 => None,
        Ok(_) if !named || begins_as_log(path) => Some(append()?),
        Ok(_) => return Err(Refused::NotALog),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            let folder = match path.parent() {
                Some(parent) if !parent.as_os_str().is_empty() => parent,
                _ => Path::new("."),
            };
            if !folder.is_dir() {
                return Err(Refused::Unwritable(error));
            }
            None
        }
        Err(error) => return Err(Refused::Unwritable(error)),
    };
    let command: Vec<String> = std::iter::once(program::name())
        .chain(arguments.iter().map(String::as_str))
        .map(shell_quoted)
        .collect();
    let folder = std::env::current_dir()
        .map(|folder| folder.display().to_string())
        .unwrap_or_else(|_| "an unknown folder".to_string());
    *log() = Some(RunLog {
        path: path.to_path_buf(),
        file,
        created: false,
        waiting: String::new(),
        named,
        started: Instant::now(),
    });
    write(Mark::Command, &command.join(" "));
    write(Mark::Info, &format!("version {version}, in {folder}"));
    Ok(())
}

impl RunLog {
    /// Begin the log in its file with the lines that wait for it. A file
    /// that is not there is created, and known to be of this run.
    fn begin(&mut self) -> std::io::Result<()> {
        if self.file.is_some() {
            return Ok(());
        }
        let mut options = OpenOptions::new();
        options.append(true);
        let (mut file, created) = match options.clone().create_new(true).open(&self.path) {
            Ok(file) => (file, true),
            // The file was empty when the run started, or another run
            // has begun the same log since.
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                (options.open(&self.path)?, false)
            }
            Err(error) => return Err(error),
        };
        file.write_all(self.waiting.as_bytes())?;
        self.file = Some(file);
        self.created = created;
        self.waiting = String::new();
        Ok(())
    }

    /// Whether the log is given up: one whose lines still wait is, and
    /// one in a file this run created, which is removed. A log that was
    /// there before the run is kept.
    fn given_up(&mut self) -> bool {
        match (self.file.take(), self.created) {
            (None, _) => true,
            (Some(file), true) => {
                drop(file);
                // Created by this run for its log, and nothing else is
                // in it: the best that can be done is tried.
                let _ = std::fs::remove_file(&self.path);
                true
            }
            (Some(file), false) => {
                self.file = Some(file);
                false
            }
        }
    }
}

/// Begin the log in its file, when its lines are still waiting for it.
/// A log that was named with `--log` and cannot be written is an error,
/// with the name of the file; the log of the folder is given up without
/// a word.
pub fn open() -> Result<(), (PathBuf, Refused)> {
    let mut log = log();
    let Some(run) = log.as_mut() else {
        return Ok(());
    };
    match run.begin() {
        Ok(()) => Ok(()),
        Err(error) => {
            let refused = (run.path.clone(), Refused::Unwritable(error));
            let named = run.named;
            *log = None;
            if named {
                Err(refused)
            } else {
                Ok(())
            }
        }
    }
}

/// Give the log up: a run that is refused because of where its log
/// would lie leaves no log there. Lines that still wait are dropped, and
/// a file this run created for its log is removed. A log that was there
/// before the run stays, and takes the refusal as its last lines.
pub fn give_up() {
    let mut log = log();
    if log.as_mut().is_some_and(RunLog::given_up) {
        *log = None;
    }
}

/// Append a message to the log, if one was started. A log that cannot be
/// written is given up without a word: the run matters more.
pub fn write(mark: Mark, text: &str) {
    let mut log = log();
    if let Some(run) = log.as_mut() {
        // One write per message, so that lines of runs working in the
        // same folder do not run into each other.
        let lines = formatted(&now(), crate::platform::process_id(), mark, text);
        match run.file.as_mut() {
            Some(file) => {
                if file.write_all(lines.as_bytes()).is_err() {
                    *log = None;
                }
            }
            None => run.waiting.push_str(&lines),
        }
    }
}

/// The time the run has taken so far, in seconds, when it is logged.
fn elapsed() -> Option<f64> {
    log()
        .as_ref()
        .map(|run| run.started.elapsed().as_secs_f64())
}

/// Write the last line of the log of this run and close it.
fn end(line: &str) {
    write(Mark::End, line);
    *log() = None;
}

/// End the log of this run: `failure` is the error it stopped on, if
/// any. Returns the time the run took, in seconds.
pub fn finish(failure: Option<&str>) -> Option<f64> {
    // A log whose lines still wait is begun now, with all of them. One
    // that cannot be written is given up: the run has ended.
    let _ = open();
    let seconds = elapsed()?;
    match failure {
        Some(error) => {
            write(Mark::Error, error);
            end(&format!("failed after {}", spoken_duration(seconds)));
        }
        None => end(&format!("finished in {}", spoken_duration(seconds))),
    }
    Some(seconds)
}

/// End the log of a run that printed its result until nobody read it
/// any more: that is no failure, and the run did not finish either.
pub fn unread() {
    // A log whose lines still wait is begun now, as at any other end.
    let _ = open();
    if let Some(seconds) = elapsed() {
        end(&format!(
            "stopped printing after {}: the output was read no further",
            spoken_duration(seconds)
        ));
    }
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

    /// A command line written with `shell_quoted` gives back its words.
    #[test]
    fn a_written_command_line_gives_back_its_arguments() {
        let arguments = [
            "search",
            "exact",
            "plates/*.tsv.gz",
            "it's",
            "",
            "-task blastn",
            "'",
            "a\\b",
            "two\nlines",
            "--min-ratio=0.1",
        ];
        let line = arguments
            .iter()
            .map(|argument| shell_quoted(argument))
            .collect::<Vec<_>>()
            .join(" ");
        assert_eq!(shell_words(&line).unwrap(), arguments);
        assert_eq!(shell_words("").unwrap(), Vec::<String>::new());
        // Not written so: a quote that does not end, a lone backslash.
        assert_eq!(shell_words("a 'b"), None);
        assert_eq!(shell_words(r"a\b"), None);
    }

    /// A log that waits for its file, as [`start`] leaves it for a file
    /// that is not there yet.
    fn waiting(path: &Path, lines: &str) -> RunLog {
        RunLog {
            path: path.to_path_buf(),
            file: None,
            created: false,
            waiting: lines.to_string(),
            named: true,
            started: Instant::now(),
        }
    }

    /// The log of a run that is refused because of where the log lies
    /// leaves no file: the lines that wait are dropped, and a file the
    /// run created for the log is removed. Nothing else is ever removed:
    /// a file that was there before the run stays as a log.
    #[test]
    fn a_log_that_is_given_up_leaves_no_file_of_this_run() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("run.log");
        let line = "2026-11-30 21:45:02 [4711] $ immunediscover\n";

        // Nothing was written yet: nothing is there afterwards.
        let mut log = waiting(&path, line);
        assert!(log.given_up());
        assert!(!path.exists());

        // The run created the file for its log.
        let mut log = waiting(&path, line);
        log.begin().unwrap();
        assert!(log.created && log.waiting.is_empty());
        assert_eq!(std::fs::read_to_string(&path).unwrap(), line);
        assert!(log.given_up());
        assert!(!path.exists());

        // The file was there before the run (empty, or begun by another
        // run in the meantime): it is added to, and it stays.
        std::fs::write(&path, "").unwrap();
        let mut log = waiting(&path, line);
        log.begin().unwrap();
        assert!(!log.created);
        assert!(!log.given_up());
        assert_eq!(std::fs::read_to_string(&path).unwrap(), line);
        let earlier = "2026-11-30 21:40:00 [4700] $ immunediscover table sort\n";
        std::fs::write(&path, earlier).unwrap();
        let mut log = waiting(&path, line);
        log.begin().unwrap();
        assert!(!log.given_up());
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            format!("{earlier}{line}")
        );
        // Beginning twice writes the lines once.
        log.begin().unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            format!("{earlier}{line}")
        );
    }

    #[test]
    fn a_line_of_the_log_is_known_by_its_layout() {
        for mark in [
            Mark::Command,
            Mark::Info,
            Mark::Warning,
            Mark::Error,
            Mark::End,
        ] {
            let line = formatted("2026-11-30 21:45:02", 4711, mark, "text");
            assert!(is_log_line(line.trim_end()), "{line}");
        }
        // What other files begin with.
        for line in [
            "",
            "well\tdonor\tname",
            "@read1",
            ">IGHV1-69*01",
            "2026-11-30 21:45:02",
            "2026-11-30 21:45:02 [4711]",
            "2026-11-30 21:45:02 [] $ immunediscover",
            "2026-11-30 21:45:02 [4711] ? immunediscover",
            "2026-13-40 21:45:02 [4711] $ immunediscover",
            "on 2026-11-30 21:45:02 [4711] $ immunediscover",
            "\u{1f}\u{8b}\u{8}",
        ] {
            assert!(!is_log_line(line), "{line}");
        }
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
