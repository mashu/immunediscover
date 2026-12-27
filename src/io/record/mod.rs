//! The record of a run, kept beside its result: what the run read and
//! what it wrote, as the run itself saw it.
//!
//! Nothing in a record is concluded from a name or from the command
//! line. A file is read by a run when the command names it as an input
//! ([`reads`], through [`crate::io::inputs`]) or when a reader of
//! [`crate::io`] opens it ([`opened`]). A file is written by a run when
//! the run created it as a result ([`crate::io::compress::Output`]) and
//! finished it.
//!
//! # A result is put in place when the whole run has succeeded
//!
//! Every result is written under another name beside its own (the name
//! followed by `.part`) and stays there when it is finished ([`keeps`]).
//! When the command has ended well, [`finish`] puts the results in place
//! in one step:
//!
//! 1. the record of the earlier run of this result is replaced by one
//!    that says that files are being put in place, and lists those of
//!    both runs;
//! 2. every finished file takes its name, over the file of that name;
//! 3. the files the earlier record lists as written, that this run did
//!    not write again, are removed where they are still the bytes that
//!    record has for them and are files of this result: a result of the
//!    run, a file named after one, or a file in a folder named after one
//!    (`Run::owns`). They belonged to a result that is no longer there.
//!    One that has changed since, or that lies under a name of its own,
//!    is left and named;
//! 4. the new record takes the place of the one of step 1.
//!
//! A run that is killed in between leaves the record of step 1. It
//! stands for no result, so the command is computed anew, and it still
//! lists what the earlier run wrote, so that step 3 of the new run
//! removes what the killed one did not come to.
//!
//! A run that stops removes the files it was writing ([`stopped`]) and
//! nothing else: the earlier result and its record stay as they were.
//! A file ending in `.part` is never taken for a result; one that a
//! killed run left behind is written over by the next run.
//!
//! # One run at a time on a result
//!
//! Every result a run names is locked for the run ([`Lock`]): a file
//! beside it, its name followed by [`LOCK_ENDING`], taken when the
//! command names the result, before the record is read and before
//! anything is removed or written, and removed when the run ends. A
//! second run on the same result is refused while the first lasts, with
//! the number of its process. The lock is no file the run reads or
//! writes, and no log.
//!
//! # A result that is already there
//!
//! A command names its results with
//! [`crate::io::inputs::check_output`] before it starts to work. With
//! the first of them the record beside it is read. When it was written
//! by this very build of the program for the same command with the same
//! settings, every file the command has named or opened so far is in it,
//! and every file it lists as read or written is still the same bytes,
//! the result is already there and the command stops without computing
//! anything ([`Error::AlreadyDone`]). An argument that names a file of
//! the run is the same where the record names that file otherwise
//! (`./a.tsv` and `a.tsv`; the name of a result and the file it is
//! written to). `--again` computes it anew. A run
//! that read standard input, or anything else that cannot be read a
//! second time, is never taken for the same run.
//!
//! # The record
//!
//! A small table, `<output>.run.tsv`, with the columns [`COLUMNS`]: how
//! the record is laid out, the program with its version and its build,
//! the folder the command was run in, the command, and every file that
//! was read or written with its MD5 checksum and its size. A run that
//! wrote no result leaves none. Size and time of an input are noted when
//! the run first meets the file; an input that has changed by the end of
//! the run, or is gone, cannot be vouched for, and the run leaves no
//! record.
//!
//! The files are listed by the names the command gave them, which are
//! meant from the folder the command was run in. The record says where
//! that folder lies, seen from its own place (`folder_seen_from`), so
//! that it stays true when a folder of results is moved as a whole.
//!
//! A file under the name of the record that is no record (it does not
//! begin as every record of every version begins) is the user's: the run
//! is refused before any work, and the file is not written over.
//!
//! A record is trusted only when this build wrote it, for a run in this
//! folder. A record of another build or another layout (version 0.12.0
//! and earlier listed files by their names, not by what the run did),
//! and one that is reached from another folder, is the record of another
//! run: it is replaced, and no file is ever removed because it is listed
//! there.
//!
//! # The files of a run are kept apart
//!
//! No file is two of these: read by the run, written by the run, the
//! record of the run, the lock of a result, the log of the run. The
//! name under which a result is kept until it is complete is a file the
//! run writes as well. The first command line that would make one file two of them is refused,
//! before any work where the command has named its files by then.

mod names;
mod noting;
mod placing;
mod table;

use std::collections::BTreeMap;
use std::fs::Metadata;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::SystemTime;

use super::lock::Lock;
use crate::error::{Error, Result};
use crate::logging::run_log::shell_quoted;
use table::{Checked, Recorded};

pub use names::{lock_of, record_of, same_file, ENDING, LOCK_ENDING};
pub use noting::another_result;
pub use table::{md5_of, written_unchanged_by, COLUMNS};

/// The build of this program: the fingerprint of the sources it was
/// built from (`build.rs`).
pub const BUILD: &str = env!("IMMUNEDISCOVER_BUILD");

/// How standard input is named in a record.
const STANDARD_INPUT: &str = "standard input";

/// Options that leave a result as it is: a run with other values of them
/// is the same run. The second member says whether a value follows.
const BESIDE_THE_RESULT: [(&str, bool); 5] = [
    ("--log", true),
    ("--no-log", false),
    ("--no-plot", false),
    ("--color", true),
    ("--again", false),
];

/// Size and time of the last change of an ordinary file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Stamp {
    bytes: u64,
    changed: Option<SystemTime>,
}

impl Stamp {
    /// `None` for what is no ordinary file: a pipe or a device, which
    /// cannot be read a second time.
    fn of(found: &Metadata) -> Option<Stamp> {
        found.is_file().then(|| Stamp {
            bytes: found.len(),
            changed: found.modified().ok(),
        })
    }
}

/// A file the run reads.
#[derive(Debug)]
struct Input {
    /// As the command names it.
    name: PathBuf,
    place: PathBuf,
    /// As the file was when the run first met it.
    stamp: Option<Stamp>,
    /// Whether the command named the file as an input. A file that was
    /// only opened may be what an earlier run left under the name of a
    /// result ([`Run::will_write`]).
    declared: bool,
}

/// A result that is written completely and waits, under the name
/// `part`, to be put in place.
#[derive(Debug)]
struct Finished {
    /// As the command names the result.
    name: PathBuf,
    /// Where it lies when it is in place: `name`, or what a link of that
    /// name leads to.
    path: PathBuf,
    part: PathBuf,
}

/// The files of one run.
#[derive(Debug)]
struct Run {
    /// The program with its version and build, as in the record.
    program: String,
    /// The command with its settings, as in the record.
    command: String,
    /// Its arguments, one by one.
    words: Vec<String>,
    again: bool,
    /// The log of the run.
    log: Option<PathBuf>,
    inputs: Vec<Input>,
    standard_input: bool,
    /// The results the command has named: for each the name it was
    /// given, and the file it is written to.
    results: Vec<(PathBuf, PathBuf)>,
    /// Every file the run said it writes, or began to write.
    written: Vec<PathBuf>,
    /// Where each of them is kept until it is complete.
    unfinished: Vec<PathBuf>,
    /// The results the run began to write.
    created: Vec<PathBuf>,
    finished: Vec<Finished>,
    /// Where the record is kept: beside the first result that was named.
    record: Option<PathBuf>,
    /// The folder of the run, seen from the record.
    folder: String,
    /// The record of the earlier run of this result, when this build
    /// wrote it.
    earlier: Option<Recorded>,
    /// The files another build of the program wrote for this result, by
    /// its record: they are left, and named.
    of_another_build: BTreeMap<String, Checked>,
    /// Whether the run has begun to work on its files.
    working: bool,
    /// The locks of the results of the run, each with the place of its
    /// file: held until the run ends, whichever way.
    locks: Vec<(PathBuf, Lock)>,
    /// The folders the run made, each before the folder above it: a run
    /// that stops removes those that are empty.
    folders: Vec<PathBuf>,
}

static RUN: Mutex<Option<Run>> = Mutex::new(None);

fn run() -> std::sync::MutexGuard<'static, Option<Run>> {
    RUN.lock().unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// The arguments without the options that leave a result as it is.
fn settings(arguments: &[String]) -> Vec<&str> {
    let mut kept = Vec::new();
    let mut skip = false;
    for argument in arguments {
        if skip {
            skip = false;
            continue;
        }
        let name = argument.split('=').next().unwrap_or(argument);
        match BESIDE_THE_RESULT.iter().find(|(option, _)| *option == name) {
            Some((_, takes_value)) => skip = *takes_value && !argument.contains('='),
            None => kept.push(argument.as_str()),
        }
    }
    kept
}

/// The program as a record names it: two builds from different sources
/// are two programs.
fn program_line(version: &str) -> String {
    format!("immunediscover {version}, build {BUILD}")
}

impl Run {
    fn new(version: &str, arguments: &[String], log: Option<&Path>, again: bool) -> Self {
        let words: Vec<String> = settings(arguments).into_iter().map(String::from).collect();
        Run {
            program: program_line(version),
            command: words
                .iter()
                .map(|argument| shell_quoted(argument))
                .collect::<Vec<_>>()
                .join(" "),
            words,
            again,
            log: log.map(Path::to_path_buf),
            inputs: Vec::new(),
            standard_input: false,
            results: Vec::new(),
            written: Vec::new(),
            unfinished: Vec::new(),
            created: Vec::new(),
            finished: Vec::new(),
            record: None,
            folder: String::new(),
            earlier: None,
            of_another_build: BTreeMap::new(),
            working: false,
            locks: Vec::new(),
            folders: Vec::new(),
        }
    }
}

/// Begin the record of this run of `arguments` (without the name of the
/// program). `log` is where the run is logged, `again` whether a result
/// that is already there is computed anew.
pub fn start(version: &str, arguments: &[String], log: Option<&Path>, again: bool) {
    *run() = Some(Run::new(version, arguments, log, again));
}

/// Note a file the command names as one it reads.
pub fn reads(path: &Path) -> Result<()> {
    match run().as_mut() {
        Some(run) => run.reads(path, std::fs::metadata(path).ok().as_ref(), true),
        None => Ok(()),
    }
}

/// Note a file that was opened for reading.
pub fn opened(path: &Path, file: &std::fs::File) -> Result<()> {
    match run().as_mut() {
        Some(run) => run.opened(path, file.metadata().ok().as_ref()),
        None => Ok(()),
    }
}

/// Note that the run reads standard input. This is work: the command
/// has named its files by now.
pub fn reads_standard_input() -> Result<()> {
    match run().as_mut() {
        Some(run) => {
            run.standard_input = true;
            run.begin_work()
        }
        None => Ok(()),
    }
}

/// Whether `path` is the name of a result the command has named.
pub fn is_result(path: &Path) -> bool {
    run().as_ref().is_some_and(|run| run.is_result(path))
}

/// Note the result the command was given as `output`, writes to the
/// file `written` and names `result` (its record is `result` followed by
/// [`ENDING`]), and the files `inputs` it reads. With the first result
/// of a run the record beside it is read: when it stands for this very
/// run, the command stops with [`Error::AlreadyDone`].
pub fn names_result(output: &Path, written: &Path, result: &Path, inputs: &[&Path]) -> Result<()> {
    let mut guard = run();
    let Some(run) = guard.as_mut() else {
        return Ok(());
    };
    for input in inputs {
        run.reads(input, std::fs::metadata(input).ok().as_ref(), true)?;
    }
    run.names_result_as(output, written, result)
}

/// Note the file `written` that takes a result of a command that keeps
/// no record of its run, and take its lock for the run.
pub fn names_result_file(written: &Path) -> Result<()> {
    match run().as_mut() {
        Some(run) => {
            run.will_write(written)?;
            run.lock_result(written)
        }
        None => Ok(()),
    }
}

/// Note a file the run writes beside its results, by the name it will
/// have.
pub fn will_write(written: &Path) -> Result<()> {
    match run().as_mut() {
        Some(run) => run.will_write(written),
        None => Ok(()),
    }
}

/// Make the folder `path`, with the folders above it that are missing,
/// to write files into. The folders made are noted: a run that stops
/// removes those that are empty, so it leaves nothing it made.
pub fn makes_folder(path: &Path) -> Result<()> {
    let missing: Vec<PathBuf> = path
        .ancestors()
        .take_while(|folder| !folder.as_os_str().is_empty() && !folder.exists())
        .map(Path::to_path_buf)
        .collect();
    std::fs::create_dir_all(path).map_err(|e| Error::io(path, e))?;
    if let Some(run) = run().as_mut() {
        run.folders.extend(missing);
    }
    Ok(())
}

/// Note that the result `name` is begun.
pub fn creates(name: &Path) -> Result<()> {
    match run().as_mut() {
        Some(run) => run.creates(name),
        None => Ok(()),
    }
}

/// Note that a file is begun that is no result of the run.
pub fn creates_beside(name: &Path) -> Result<()> {
    match run().as_mut() {
        Some(run) => run.creates_beside(name),
        None => Ok(()),
    }
}

/// Hand a finished result to the run: the file `part` is put in place
/// as `path` when the run ends well, and is listed in the record under
/// `name`. `false` when there is no run: the file takes its name now.
pub fn keeps(name: &Path, path: &Path, part: &Path) -> bool {
    match run().as_mut() {
        Some(run) => {
            run.finished.push(Finished {
                name: name.to_path_buf(),
                path: path.to_path_buf(),
                part: part.to_path_buf(),
            });
            true
        }
        None => false,
    }
}

/// The command has ended well: put the results of the run in place and
/// write its record beside the first of them.
pub fn finish() -> Result<()> {
    let ended = run().take();
    match ended {
        Some(run) => run.put_in_place(),
        None => Ok(()),
    }
}

/// The run has stopped, on an error or because its result was already
/// there: what it had written so far is removed, and nothing else.
pub fn stopped() {
    let ended = run().take();
    if let Some(run) = ended {
        run.give_up();
    }
}

#[cfg(test)]
mod tests;
