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
//! anything ([`Error::AlreadyDone`]). `--again` computes it anew. A run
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
//! that folder lies, seen from its own place ([`folder_seen_from`]), so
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

use std::collections::BTreeMap;
use std::fs::Metadata;
use std::io::Read;
use std::path::{Component, Path, PathBuf};
use std::sync::Mutex;
use std::time::SystemTime;

use md5::{Digest, Md5};

use super::compress::part_path;
use super::lock::{process_named, Lock, Refused};
use super::path::target_of;
use crate::error::{Error, Result};
use crate::logging::run_log::{self, shell_quoted};
use crate::{info, warn};

/// The columns of a record.
pub const COLUMNS: [&str; 4] = ["what", "value", "md5", "bytes"];

/// What is added to the name of a result to name its record.
pub const ENDING: &str = ".run.tsv";

/// What is added to the name of the file of a result to name its lock.
pub const LOCK_ENDING: &str = ".lock";

/// The first line of a record: a file at the name of a record that
/// begins with another line is no record of this program.
const HEADER: &str = "what\tvalue\tmd5\tbytes";

/// The build of this program: the fingerprint of the sources it was
/// built from (`build.rs`).
pub const BUILD: &str = env!("IMMUNEDISCOVER_BUILD");

/// How a record is laid out. A record says so in its first row; one
/// without that row was written by version 0.12.0 or earlier.
const LAYOUT: &str = "2";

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

/// The path without what does not lead anywhere: `./a//b` is `a/b`.
fn plain(path: &Path) -> PathBuf {
    let mut plain = PathBuf::new();
    for part in path.components() {
        match part {
            Component::CurDir => {}
            Component::ParentDir if plain.file_name().is_some() => {
                plain.pop();
            }
            other => plain.push(other),
        }
    }
    plain
}

/// Where a path leads, whether the file is there yet or not: two names
/// of one file give the same place.
fn place_of(path: &Path) -> PathBuf {
    if let Ok(whole) = path.canonicalize() {
        return whole;
    }
    let folder = match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    match (folder.canonicalize(), path.file_name()) {
        (Ok(folder), Some(name)) => folder.join(name),
        // Where the system does not say where a path leads (in a browser).
        _ => plain(path),
    }
}

fn text_of(path: &Path) -> String {
    path.display().to_string()
}

/// The folder a file lies in.
fn folder_of(path: &Path) -> &Path {
    match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    }
}

/// The way from the folder `from` to the folder `to`, both given from
/// the root: `.` when they are one, `..` when `to` is the folder above.
/// Where no way leads from one to the other (two drives), `to` itself.
fn way(from: &Path, to: &Path) -> String {
    let shared = from
        .components()
        .zip(to.components())
        .take_while(|(a, b)| a == b)
        .count();
    if shared == 0 && from.has_root() {
        return text_of(to);
    }
    let mut way = PathBuf::new();
    for _ in from.components().skip(shared) {
        way.push("..");
    }
    for part in to.components().skip(shared) {
        way.push(part);
    }
    if way.as_os_str().is_empty() {
        ".".to_string()
    } else {
        text_of(&way)
    }
}

/// The folder the command is run in, seen from the folder `record` lies
/// in. The names in a record are meant from the folder of its run: a
/// record whose folder is not the one a command is run in now names
/// other files than that command does.
fn folder_seen_from(record: &Path) -> String {
    let beside = folder_of(record);
    let here = std::env::current_dir().unwrap_or_default();
    match (beside.canonicalize(), here.canonicalize()) {
        (Ok(from), Ok(to)) => way(&from, &to),
        // Where the system does not say where a path leads (in a browser).
        _ => way(&plain(&here.join(beside)), &plain(&here)),
    }
}

/// The refusal of a result, as [`crate::io::inputs`] words its own.
fn refused_output(path: &Path, why: &str) -> Error {
    Error::Inputs {
        problems: vec![format!("{} (output): {why}", path.display())],
        misplaced: false,
    }
}

fn also_an_input(path: &Path) -> Error {
    refused_output(
        path,
        "this is also an input file and would be overwritten; choose another name",
    )
}

/// The refusal of a result that would lie where another result of the
/// same command lies.
pub fn another_result(path: &Path) -> Error {
    refused_output(
        path,
        "another result of the command is written under this name as well; give the two different names",
    )
}

/// The MD5 checksum of a file, as `md5sum` prints it, and its size.
pub fn md5_of(path: &Path) -> Result<(String, u64)> {
    let mut file = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
    let mut digest = Md5::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut bytes = 0u64;
    loop {
        let got = file.read(&mut buffer).map_err(|e| Error::io(path, e))?;
        if got == 0 {
            break;
        }
        digest.update(&buffer[..got]);
        bytes += got as u64;
    }
    let text = digest
        .finalize()
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect();
    Ok((text, bytes))
}

/// Whether two names stand for one file, be it there yet or not.
pub fn same_file(a: &Path, b: &Path) -> bool {
    place_of(a) == place_of(b)
}

/// Where the record of a result is kept.
pub fn record_of(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_os_string();
    name.push(ENDING);
    PathBuf::from(name)
}

/// Where the lock of the result written to `written` is kept while a
/// run writes it.
pub fn lock_of(written: &Path) -> PathBuf {
    let mut name = written.as_os_str().to_os_string();
    name.push(LOCK_ENDING);
    PathBuf::from(name)
}

/// Whether something lies at the name of the record `path` that is no
/// record of this program: a file of the user's that begins otherwise
/// than a record, a folder, a link that leads nowhere. Records of every
/// version begin with [`HEADER`]; an empty file is a record that was cut
/// off before its first line.
fn is_no_record(path: &Path) -> bool {
    if std::fs::symlink_metadata(path).is_err() {
        return false;
    }
    let Ok(file) = std::fs::File::open(path) else {
        return true;
    };
    if !file.metadata().is_ok_and(|found| found.is_file()) {
        return true;
    }
    let mut start = Vec::new();
    if file
        .take(HEADER.len() as u64 + 2)
        .read_to_end(&mut start)
        .is_err()
    {
        return true;
    }
    if start.is_empty() {
        return false;
    }
    let Some(rest) = start.strip_prefix(HEADER.as_bytes()) else {
        return true;
    };
    !matches!(rest.first(), None | Some(b'\n' | b'\r'))
}

/// The refusal of a run whose record would be written over a file that
/// is no record.
fn no_record(record: &Path) -> Error {
    Error::invalid(format!(
        "{}: the record of this run is kept under this name (the name of the result followed by `{ENDING}`), and this is no record of immunediscover: it would be written over. Move it away, or choose another name for the result",
        record.display()
    ))
}

/// Whether `output` is, as it stands, a file that a run of `command`
/// wrote: the record beside it names a command line that begins with
/// the words of `command` and lists `output` among the files it wrote,
/// with the bytes `output` holds now. Reading that record makes it no
/// input of this run. A record of any version counts, as it is only
/// asked what was written, never used to remove a file.
pub fn written_unchanged_by(output: &Path, command: &[&str]) -> bool {
    let Some(recorded) = read_record(&record_of(output)) else {
        return false;
    };
    let words: Vec<&str> = recorded.command.split_whitespace().collect();
    // The names are meant from the folder that run was made in, which
    // need not be this one.
    let folder = match recorded.folder.as_str() {
        "" => PathBuf::new(),
        folder => folder_of(&record_of(output)).join(folder),
    };
    words.starts_with(command)
        && recorded.wrote.iter().any(|(name, checked)| {
            let path = folder.join(name);
            same_file(&path, output) && compared(&path, checked) == Now::Same
        })
}

/// The checksum and the size of a file.
type Checked = (String, u64);

/// What a record says: how it is laid out, the program, the folder of
/// the run as seen from the record, the command, and the checksum and
/// size of every file read and written, by its name. What was read and
/// could not be read a second time (standard input) has neither.
#[derive(Debug, Default, PartialEq, Eq)]
struct Recorded {
    layout: String,
    program: String,
    folder: String,
    command: String,
    /// Whether the run was still putting its files in place: what the
    /// record lists as written is then what two runs wrote.
    placing: bool,
    read: BTreeMap<String, Option<Checked>>,
    wrote: BTreeMap<String, Checked>,
}

/// The row of a record whose run was still putting its files in place:
/// no version before 0.14.0 knows it, and those read such a record as
/// none.
const PLACING: &str = "placing";

impl Recorded {
    fn text(&self) -> String {
        let mut lines = vec![
            COLUMNS.join("\t"),
            format!("layout\t{}\t\t", self.layout),
            format!("program\t{}\t\t", self.program),
            format!("folder\t{}\t\t", self.folder),
            format!("command\t{}\t\t", self.command),
        ];
        if self.placing {
            lines.push(format!("{PLACING}\t\t\t"));
        }
        for (name, entry) in &self.read {
            lines.push(match entry {
                Some((md5, bytes)) => format!("read\t{name}\t{md5}\t{bytes}"),
                None => format!("read\t{name}\t\t"),
            });
        }
        for (name, (md5, bytes)) in &self.wrote {
            lines.push(format!("wrote\t{name}\t{md5}\t{bytes}"));
        }
        lines.join("\n") + "\n"
    }

    /// Write the record to `path`, over the one that lies there: in one
    /// step, so that no part of a record is ever taken for a whole one.
    fn write(&self, path: &Path) -> std::io::Result<()> {
        let part = part_path(path);
        let written =
            std::fs::write(&part, self.text()).and_then(|()| std::fs::rename(&part, path));
        if written.is_err() {
            let _ = std::fs::remove_file(&part);
        }
        written
    }
}

/// Read a record. `None` for a file that is not there or is no record:
/// records of version 0.12.0 and earlier are read as well, and are known
/// by the row they lack.
fn read_record(path: &Path) -> Option<Recorded> {
    let text = std::fs::read_to_string(path).ok()?;
    let mut lines = text.lines();
    if lines.next()?.split('\t').collect::<Vec<_>>() != COLUMNS {
        return None;
    }
    let mut recorded = Recorded::default();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let [what, value, md5, bytes] = cells[..] else {
            return None;
        };
        match what {
            "layout" => recorded.layout = value.to_string(),
            "program" => recorded.program = value.to_string(),
            "folder" => recorded.folder = value.to_string(),
            "command" => recorded.command = value.to_string(),
            PLACING => recorded.placing = true,
            "read" if md5.is_empty() && bytes.is_empty() => {
                recorded.read.insert(value.to_string(), None);
            }
            "read" => {
                let entry = (md5.to_string(), bytes.parse().ok()?);
                recorded.read.insert(value.to_string(), Some(entry));
            }
            "wrote" => {
                let entry = (md5.to_string(), bytes.parse().ok()?);
                recorded.wrote.insert(value.to_string(), entry);
            }
            _ => return None,
        }
    }
    Some(recorded)
}

/// What became of a file a record lists.
#[derive(Debug, PartialEq, Eq)]
enum Now {
    /// It is the bytes the record has for it.
    Same,
    Changed,
    Gone,
}

fn compared(name: impl AsRef<Path>, (md5, bytes): &Checked) -> Now {
    let path = name.as_ref();
    let size = match std::fs::metadata(path) {
        Ok(found) if found.is_file() => found.len(),
        _ => return Now::Gone,
    };
    // The size is asked first: it is cheap, and a file of another size is
    // another file.
    if size != *bytes {
        return Now::Changed;
    }
    match md5_of(path) {
        Ok((now, _)) if now == *md5 => Now::Same,
        _ => Now::Changed,
    }
}

/// The names as a list in a sentence.
fn listed(names: &[String]) -> String {
    names.join(", ")
}

impl Run {
    fn new(version: &str, arguments: &[String], log: Option<&Path>, again: bool) -> Self {
        Run {
            program: program_line(version),
            command: settings(arguments)
                .iter()
                .map(|argument| shell_quoted(argument))
                .collect::<Vec<_>>()
                .join(" "),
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

    fn is_lock(&self, place: &Path) -> bool {
        self.locks.iter().any(|(lock, _)| lock == place)
    }

    /// Take the lock of the result that is written to `written`, before
    /// anything of it is read, removed or written: a second run on the
    /// same result is refused while this one lasts. What is no ordinary
    /// file (a pipe, a device) is written to as it is and has no lock.
    fn lock_result(&mut self, written: &Path) -> Result<()> {
        if std::fs::metadata(written).is_ok_and(|found| !found.is_file()) {
            return Ok(());
        }
        // The lock lies beside the file that is written, not beside a link
        // that leads to it: whatever name two runs were given for one
        // file, they ask for one lock.
        let path = lock_of(&target_of(written).map_err(|e| Error::io(written, e))?);
        let place = place_of(&path);
        if self.is_lock(&place) {
            return Ok(());
        }
        if self.is_log(&place) {
            run_log::give_up();
            return Err(Error::invalid(format!(
                "{} (log): while the result {} is written, the run keeps its lock under this name, and the log of the run would be written into it. Name another file with --log",
                path.display(),
                written.display()
            )));
        }
        if let Some(input) = self.inputs.iter().find(|input| input.place == place) {
            return Err(Error::invalid(format!(
                "{}: the command reads this file, and while the result {} is written the run keeps its lock under this name (the name of the result followed by `{LOCK_ENDING}`). Choose another name for the result",
                input.name.display(),
                written.display()
            )));
        }
        if self.written.contains(&place) || self.unfinished.contains(&place) {
            return Err(refused_output(
                &path,
                &format!(
                    "while the result {} is written, the run keeps its lock under this name (the name of the result followed by `{LOCK_ENDING}`), and the command writes a file of this name as well; choose another name",
                    written.display()
                ),
            ));
        }
        match Lock::take(&path) {
            Ok(lock) => {
                self.locks.push((place, lock));
                Ok(())
            }
            Err(Refused::Held(owner)) => Err(Error::invalid(format!(
                "{}: another run of immunediscover{} is writing this result now, and holds its lock {}. Wait until that run has ended, and run the command again; if no such run is going on, remove {}",
                written.display(),
                process_named(owner),
                path.display(),
                path.display()
            ))),
            Err(Refused::NoLock) => Err(Error::invalid(format!(
                "{}: while the result {} is written, the run keeps its lock under this name, and what lies there is no lock of immunediscover. Move it away, or choose another name for the result",
                path.display(),
                written.display()
            ))),
            Err(Refused::Failed(error)) => Err(error),
        }
    }

    fn is_log(&self, place: &Path) -> bool {
        self.log.as_ref().is_some_and(|log| place_of(log) == place)
    }

    /// Whether the record of the run is written to the file at `place`,
    /// or is kept there until it is complete.
    fn is_record(&self, place: &Path) -> bool {
        self.record.as_ref().is_some_and(|record| {
            place_of(record) == place || place_of(&part_path(record)) == place
        })
    }

    /// The refusal of a log that is a file the command is given. The
    /// log is given up: the refusal leaves no file behind.
    fn log_is_given(&self, given: &Path) -> Error {
        run_log::give_up();
        Error::invalid(format!(
            "{} (log): this file is also given to the command, and the log of the run would be written into it. Name another file with --log",
            self.log.as_deref().unwrap_or(given).display()
        ))
    }

    /// The refusal of a file the run writes that is also its log. The
    /// log is given up: the refusal leaves no file behind.
    fn log_is_written(&self, written: &Path) -> Error {
        run_log::give_up();
        Error::invalid(format!(
            "{}: the command writes a file of this name, and the log of this run is written there as well (--log). Give the log another name",
            written.display()
        ))
    }

    /// The run begins to work on its files. The log is begun by now: a
    /// log file that was not there yet has waited until the command had
    /// named what it reads and writes.
    fn begin_work(&mut self) -> Result<()> {
        if self.working {
            return Ok(());
        }
        self.working = true;
        run_log::open().map_err(|(log, refused)| Error::invalid(refused.said_of(&log)))
    }

    /// Note a file the run reads: `found` is what the system says of it,
    /// `declared` whether the command named it as an input.
    fn reads(&mut self, path: &Path, found: Option<&Metadata>, declared: bool) -> Result<()> {
        let place = place_of(path);
        if self.is_log(&place) {
            return Err(self.log_is_given(path));
        }
        if self.is_record(&place) {
            return Err(Error::invalid(format!(
                "{}: the command reads this file, and the record of the run would be written over it: the record has the name of the result followed by `{ENDING}`. Choose another name for the result",
                path.display()
            )));
        }
        if self.written.contains(&place) {
            return Err(also_an_input(path));
        }
        if self.is_lock(&place) {
            return Err(Error::invalid(format!(
                "{}: the command reads this file, and it is the lock the run keeps while it writes its result: the name of the result followed by `{LOCK_ENDING}`. Give the file another name",
                path.display()
            )));
        }
        if self.unfinished.contains(&place) {
            return Err(Error::invalid(format!(
                "{}: the command reads this file, and it would be written over: until a result is complete, the command keeps it under the name of the result followed by `.part`. Give the file another name",
                path.display()
            )));
        }
        if let Some(known) = self.inputs.iter_mut().find(|known| known.place == place) {
            known.declared |= declared;
            return Ok(());
        }
        // What is not there, and a folder, is no file that is read: the
        // check of the inputs says so in its own words.
        if let Some(found) = found.filter(|found| !found.is_dir()) {
            self.inputs.push(Input {
                name: path.to_path_buf(),
                place,
                stamp: Stamp::of(found),
                declared,
            });
        }
        Ok(())
    }

    /// Note a file that a reader has opened. Once the command has said
    /// what it writes, this is work.
    fn opened(&mut self, path: &Path, found: Option<&Metadata>) -> Result<()> {
        self.reads(path, found, false)?;
        if self.written.is_empty() {
            Ok(())
        } else {
            self.begin_work()
        }
    }

    /// Note a file the run writes: none that it reads, not its log, not
    /// its record. The same holds for the name under which the file is
    /// kept until it is complete.
    fn will_write(&mut self, written: &Path) -> Result<()> {
        let place = place_of(written);
        let part = part_path(&place);
        let unfinished = place_of(&part);
        if self.is_log(&place) {
            return Err(self.log_is_written(written));
        }
        if self.is_log(&unfinished) {
            run_log::give_up();
            return Err(Error::invalid(format!(
                "{} (log): until the file {} is complete, the command keeps it under this name, and the log of the run would be written into it. Name another file with --log",
                self.log.as_deref().unwrap_or(&part).display(),
                written.display()
            )));
        }
        if self.is_record(&place) {
            return Err(refused_output(
                written,
                &format!(
                    "the record of this run is written to this file: it has the name of the first result followed by `{ENDING}`. Choose another name"
                ),
            ));
        }
        if self.is_lock(&place) || self.is_lock(&unfinished) {
            return Err(refused_output(
                written,
                &format!(
                    "while a result is written, the run keeps its lock under this name (the name of the result followed by `{LOCK_ENDING}`); choose another name"
                ),
            ));
        }
        if let Some(at) = self.inputs.iter().position(|input| input.place == place) {
            if self.inputs[at].declared {
                return Err(also_an_input(written));
            }
            // The command looked at what an earlier run left under this
            // name before it said that it writes the file: that file is
            // what the run replaces, not what it works on.
            self.inputs.remove(at);
        }
        if let Some(input) = self.inputs.iter().find(|input| input.place == unfinished) {
            return Err(refused_output(
                written,
                &format!(
                    "until this file is complete, the command keeps it under its name followed by `.part`, and {} is an input file that would be overwritten; choose another name",
                    input.name.display()
                ),
            ));
        }
        if self.written.contains(&place) {
            return Ok(());
        }
        if self.unfinished.contains(&place) || self.written.contains(&unfinished) {
            return Err(refused_output(
                written,
                "the command writes another file whose name differs from this one only by `.part` at the end, and until a file is complete the command keeps it under its name followed by `.part`; choose another name",
            ));
        }
        self.written.push(place);
        self.unfinished.push(unfinished);
        Ok(())
    }

    /// Whether `path` is a result of this run: the name the command
    /// gave one, or the file one is written to.
    fn is_result(&self, path: &Path) -> bool {
        let place = place_of(path);
        self.results
            .iter()
            .any(|(named, written)| *named == place || *written == place)
    }

    /// Note the result the command names `output` and writes to the
    /// file `written`. With the first result the record beside it is
    /// read, and when it stands for this very run the command stops with
    /// [`Error::AlreadyDone`].
    fn names_result(&mut self, output: &Path, written: &Path) -> Result<()> {
        let result = (place_of(output), place_of(written));
        // A command may say twice what it writes: once is what counts.
        if self.results.contains(&result) {
            return Ok(());
        }
        if self.is_result(output) || self.is_result(written) {
            return Err(another_result(written));
        }
        // The name the command was given for its result is no name for
        // the log, whatever the file is called that is written, and no
        // file the command reads. What the command merely looked at
        // under that name is no input (see `will_write`).
        let named = &result.0;
        if self.is_log(named) {
            return Err(self.log_is_given(output));
        }
        if self
            .inputs
            .iter()
            .any(|input| input.declared && input.place == *named)
        {
            return Err(also_an_input(output));
        }
        self.inputs.retain(|input| input.place != *named);
        self.will_write(written)?;
        // The record is kept beside the first result.
        let first = self.record.is_none();
        let record = record_of(output);
        if first {
            self.keeps_record_at(&record)?;
        }
        self.lock_result(written)?;
        self.results.push(result);
        if !first {
            return Ok(());
        }
        if is_no_record(&record) {
            return Err(no_record(&record));
        }
        let Some(recorded) = read_record(&record) else {
            return Ok(());
        };
        // The names of another layout or folder say nothing here.
        let readable = recorded.layout == LAYOUT && recorded.folder == self.folder;
        let trusted = readable && recorded.program == self.program;
        if !self.again {
            match self.differs_from(&recorded) {
                None => {
                    let results: Vec<&str> = recorded.wrote.keys().map(String::as_str).collect();
                    return Err(Error::AlreadyDone(format!(
                        "{} {} already there: the same command was run on the same files before, and what it wrote has not changed since ({}). Nothing was computed. To compute it anew, add --again",
                        results.join(", "),
                        if results.len() == 1 { "is" } else { "are" },
                        record.display()
                    )));
                }
                Some(why) => info!(
                    "{} is the record of another run ({why}): computing anew",
                    record.display()
                ),
            }
        }
        if trusted {
            self.earlier = Some(recorded);
        } else if readable {
            self.of_another_build = recorded.wrote;
        }
        Ok(())
    }

    /// Note where the record of the run is written: over no file the run
    /// reads or writes, and not where its log lies.
    fn keeps_record_at(&mut self, record: &Path) -> Result<()> {
        // Its own name, and the one it has until it is complete.
        for name in [record.to_path_buf(), part_path(record)] {
            let place = place_of(&name);
            if self.is_log(&place) {
                run_log::give_up();
                return Err(Error::invalid(format!(
                    "{}: the record of this run is written to this file, and the log of this run is written there as well (--log). Give the log another name",
                    name.display()
                )));
            }
            if let Some(input) = self.inputs.iter().find(|input| input.place == place) {
                return Err(Error::invalid(format!(
                    "{}: the command reads this file, and the record of the run would be written over it: the record has the name of the result followed by `{ENDING}`. Choose another name for the result",
                    input.name.display()
                )));
            }
            if self.written.contains(&place) {
                return Err(refused_output(
                    &name,
                    &format!(
                        "the record of this run is written to this file: it has the name of the first result followed by `{ENDING}`. Choose another name"
                    ),
                ));
            }
        }
        self.record = Some(record.to_path_buf());
        self.folder = folder_seen_from(record);
        Ok(())
    }

    /// Why the record does not stand for this run, or `None` when it does.
    fn differs_from(&self, recorded: &Recorded) -> Option<String> {
        if recorded.program != self.program {
            return Some(format!(
                "it was written by {}, this is {}",
                recorded.program, self.program
            ));
        }
        if recorded.layout != LAYOUT {
            return Some("it is not laid out as this program writes its records".to_string());
        }
        if recorded.folder != self.folder {
            return Some(
                "it was written by a run in another folder, so the files it names are not the files of this run"
                    .to_string(),
            );
        }
        if recorded.placing {
            return Some("it was stopped while it put its files in place".to_string());
        }
        if recorded.command != self.command {
            return Some("the command or its settings are other ones".to_string());
        }
        if recorded.wrote.is_empty() {
            return Some("it lists no file that was written".to_string());
        }
        let known: Vec<PathBuf> = recorded
            .read
            .keys()
            .map(|name| place_of(Path::new(name)))
            .collect();
        if self
            .inputs
            .iter()
            .any(|input| !known.contains(&input.place))
        {
            return Some("other files are read".to_string());
        }
        // What could not be read a second time cannot be compared.
        if let Some(name) = recorded
            .read
            .iter()
            .find_map(|(name, entry)| entry.is_none().then_some(name))
        {
            return Some(if name == STANDARD_INPUT {
                "it read standard input, and nobody can say whether the same is given now"
                    .to_string()
            } else {
                format!(
                    "{name} is no ordinary file, and nobody can say whether the same is given now"
                )
            });
        }
        recorded
            .read
            .iter()
            .filter_map(|(name, entry)| entry.as_ref().map(|entry| (name, entry)))
            .chain(&recorded.wrote)
            .find_map(|(name, entry)| match compared(name, entry) {
                Now::Same => None,
                Now::Changed => Some(format!("{name} has changed")),
                Now::Gone => Some(format!("{name} is not there any more")),
            })
    }

    /// Note that the run begins to write the result `name`: a file it
    /// does not read and has not begun before.
    fn creates(&mut self, name: &Path) -> Result<()> {
        self.will_write(name)?;
        let place = place_of(name);
        if self.created.contains(&place) {
            return Err(Error::invalid(format!(
                "{}: the command writes two of its results to this file, and the second would replace the first. Give every result its own name",
                name.display()
            )));
        }
        self.created.push(place);
        self.begin_work()
    }

    /// Note that the run begins to write a file that is no result (a
    /// file of its work folder, or what is no ordinary file): not its
    /// log, and none of the files it reads.
    fn creates_beside(&mut self, name: &Path) -> Result<()> {
        let place = place_of(name);
        let unfinished = place_of(&part_path(&place));
        if self.is_log(&place) || self.is_log(&unfinished) {
            return Err(self.log_is_written(name));
        }
        let read = |input: &Input| input.place == place || input.place == unfinished;
        if self.inputs.iter().any(read) {
            return Err(also_an_input(name));
        }
        self.begin_work()
    }

    /// Put every finished result in place, in the order in which they
    /// were finished, and give them back by name. When one cannot take
    /// its name, the files that still wait are removed and the run
    /// fails.
    fn place_finished(&mut self) -> Result<Vec<Finished>> {
        let mut placed = Vec::new();
        let mut waiting = std::mem::take(&mut self.finished).into_iter();
        while let Some(finished) = waiting.next() {
            if let Err(error) = std::fs::rename(&finished.part, &finished.path) {
                let _ = std::fs::remove_file(&finished.part);
                for other in waiting {
                    let _ = std::fs::remove_file(&other.part);
                }
                return Err(Error::io(&finished.path, error));
            }
            placed.push(finished);
        }
        Ok(placed)
    }

    /// Remove what the earlier run of this result wrote and this run did
    /// not write again: only files the record of that run lists, a
    /// record this build wrote, and only while they are still the bytes
    /// it has for them. A file this run read stays, and so does its log.
    fn remove_superseded(&self, placed: &[Finished]) {
        self.name_files_of_another_build(placed);
        let Some(earlier) = &self.earlier else {
            return;
        };
        let (mut removed, mut left, mut foreign) = (Vec::new(), Vec::new(), Vec::new());
        for (name, entry) in &earlier.wrote {
            let path = Path::new(name);
            let place = place_of(path);
            if self.uses(&place, placed) {
                continue;
            }
            // Only a file of this result is removed: the result itself,
            // a file named after it, or one in a folder named after it.
            // What the earlier run wrote under a name of its own may be
            // a file of another result by now.
            if !self.owns(&place) {
                if compared(name, entry) == Now::Same {
                    foreign.push(name.clone());
                }
                continue;
            }
            match compared(name, entry) {
                Now::Same => {
                    if std::fs::remove_file(path).is_ok() {
                        removed.push(name.clone());
                    }
                }
                Now::Changed => left.push(name.clone()),
                Now::Gone => {}
            }
        }
        if !removed.is_empty() {
            info!(
                "Removed what the earlier run of this result wrote and this run did not write again: {}",
                listed(&removed)
            );
        }
        if !foreign.is_empty() {
            info!(
                "Left as {}: {}. The earlier run of this result wrote {}, this run did not, and {} not named after the result, so {} may belong to another one",
                if foreign.len() == 1 { "it is" } else { "they are" },
                listed(&foreign),
                if foreign.len() == 1 { "it" } else { "them" },
                if foreign.len() == 1 { "it is" } else { "they are" },
                if foreign.len() == 1 { "it" } else { "they" },
            );
        }
        if !left.is_empty() {
            info!(
                "Left as {}: {}. The earlier run of this result wrote {}, this run did not, and {} changed since",
                if left.len() == 1 { "it is" } else { "they are" },
                listed(&left),
                if left.len() == 1 { "it" } else { "them" },
                if left.len() == 1 { "it has" } else { "they have" },
            );
        }
    }

    /// Whether the file at `place` is one this run read or wrote.
    fn uses(&self, place: &Path, placed: &[Finished]) -> bool {
        placed.iter().any(|placed| place_of(&placed.path) == place)
            || self.inputs.iter().any(|input| input.place == place)
            || self.is_log(place)
            || self.is_record(place)
            || self.is_lock(place)
    }

    /// Name the files that another build of the program wrote for this
    /// result and this run did not write again: they are left, and beside
    /// the new result they look like a part of it.
    fn name_files_of_another_build(&self, placed: &[Finished]) {
        let left: Vec<String> = self
            .of_another_build
            .iter()
            .filter(|(name, entry)| {
                let place = place_of(Path::new(name));
                !self.uses(&place, placed)
                    && self.owns(&place)
                    && compared(name, entry) == Now::Same
            })
            .map(|(name, _)| name.clone())
            .collect();
        if !left.is_empty() {
            warn!(
                "{} {} not of this run: another version of the program wrote {} for the earlier result of this name, and only the version that wrote a file removes it. Remove {} by hand if you do not need {}",
                listed(&left),
                if left.len() == 1 { "is" } else { "are" },
                if left.len() == 1 { "it" } else { "them" },
                if left.len() == 1 { "it" } else { "them" },
                if left.len() == 1 { "it" } else { "them" },
            );
        }
    }

    /// Whether the file at `place` is one of the results of this run, or
    /// is named after one of them: its name begins with the name of the
    /// result without `.gz` and without the ending before it, followed by
    /// a dot. `demux.tsv.wells.tsv` and `demux.tsv.split/D1.fastq` belong
    /// to the result `demux.tsv`, `found.unfiltered.tsv.gz` to
    /// `found.tsv`; `spill.tsv.gz` belongs to neither.
    fn owns(&self, place: &Path) -> bool {
        let place = place.as_os_str().as_encoded_bytes();
        self.results.iter().any(|(named, written)| {
            [named, written].into_iter().any(|result| {
                let plain = match result.extension() {
                    Some(ending) if ending == "gz" => result.with_extension(""),
                    _ => result.clone(),
                };
                let stem = plain.with_extension("");
                place == result.as_os_str().as_encoded_bytes()
                    || place
                        .strip_prefix(stem.as_os_str().as_encoded_bytes())
                        .is_some_and(|rest| rest.starts_with(b"."))
            })
        })
    }

    /// What the run read, as the record lists it: every input with its
    /// checksum. `Err` holds the inputs that cannot be vouched for:
    /// they are not the files any more that the run first met.
    fn read_by_the_run(
        &self,
    ) -> std::result::Result<BTreeMap<String, Option<Checked>>, Vec<String>> {
        let mut read = BTreeMap::new();
        let mut changed = Vec::new();
        for input in &self.inputs {
            let name = text_of(&input.name);
            let Some(stamp) = input.stamp else {
                read.insert(name, None);
                continue;
            };
            // The checksum first, the look at size and time after it:
            // what was summed is then what the run first met.
            let checked = md5_of(&input.name);
            let now = std::fs::metadata(&input.name)
                .ok()
                .as_ref()
                .and_then(Stamp::of);
            match checked {
                Ok(checked) if now == Some(stamp) => {
                    read.insert(name, Some(checked));
                }
                _ => changed.push(name),
            }
        }
        if self.standard_input {
            read.insert(STANDARD_INPUT.to_string(), None);
        }
        if changed.is_empty() {
            Ok(read)
        } else {
            changed.sort();
            Err(changed)
        }
    }

    /// The run has ended well: put its results in place and write its
    /// record (the four steps at the head of this file).
    fn put_in_place(mut self) -> Result<()> {
        // A log named with `--log` that cannot be begun stops the run:
        // its results are given up as those of any run that stops.
        if let Err(error) = self.begin_work() {
            self.give_up();
            return Err(error);
        }
        let Some(record) = self.record.clone() else {
            // No result was named: there is no record to keep.
            return self.place_finished().map(|_| ());
        };
        // A file that is no record, put there while the run worked, is
        // not written over: the results are put in place without one.
        let keeps_record = !is_no_record(&record);
        if !keeps_record {
            warn!("No record of this run is kept: {}", no_record(&record));
        }
        // The checksums take a while for large files, and are made before
        // the first file changes its place.
        let read = self.read_by_the_run();
        let mut recorded = Recorded {
            layout: LAYOUT.to_string(),
            program: self.program.clone(),
            folder: self.folder.clone(),
            command: self.command.clone(),
            placing: true,
            read: BTreeMap::new(),
            wrote: BTreeMap::new(),
        };
        for finished in &self.finished {
            if let Ok(checked) = md5_of(&finished.part) {
                recorded.wrote.insert(text_of(&finished.name), checked);
            }
        }
        // An earlier record stands for files that are about to change.
        // One that is not trusted stays when this run writes nothing:
        // the files it lists are not touched either.
        if keeps_record && (!self.finished.is_empty() || self.earlier.is_some()) {
            self.announce_placing(&record, &recorded);
        }
        let placed = self.place_finished()?;
        self.remove_superseded(&placed);
        if !keeps_record {
            return Ok(());
        }
        // A run that wrote no result leaves no record.
        if recorded.wrote.is_empty() {
            if self.earlier.is_some() {
                let _ = std::fs::remove_file(&record);
            }
            return Ok(());
        }
        recorded.read = match read {
            Ok(read) => read,
            Err(changed) => {
                let _ = std::fs::remove_file(&record);
                warn!(
                    "No record of this run is kept: {} {} changed or removed while the run was working, so it cannot be said from which content the result was computed. Run the command again when nothing writes to {} any more",
                    listed(&changed),
                    if changed.len() == 1 { "was" } else { "were" },
                    if changed.len() == 1 { "the file" } else { "these files" },
                );
                return Ok(());
            }
        };
        recorded.placing = false;
        // A record that cannot be written is no reason to fail: the
        // results are there.
        if let Err(error) = recorded.write(&record) {
            let _ = std::fs::remove_file(&record);
            warn!(
                "The record of this run could not be written to {}: {}",
                record.display(),
                crate::error::describe_io(&error)
            );
        }
        Ok(())
    }

    /// Replace the earlier record by one that says that files are being
    /// put in place. It lists the files of both runs: `recorded` those of
    /// this run, and of the earlier one those this run does not write.
    /// Where it cannot be written the earlier record is removed.
    fn announce_placing(&self, record: &Path, recorded: &Recorded) {
        let mut wrote = self
            .earlier
            .as_ref()
            .map(|earlier| earlier.wrote.clone())
            .unwrap_or_default();
        wrote.extend(recorded.wrote.clone());
        let announced = Recorded {
            layout: recorded.layout.clone(),
            program: recorded.program.clone(),
            folder: recorded.folder.clone(),
            command: recorded.command.clone(),
            placing: true,
            read: BTreeMap::new(),
            wrote,
        };
        if announced.write(record).is_ok() {
            return;
        }
        match std::fs::remove_file(record) {
            Err(error) if error.kind() != std::io::ErrorKind::NotFound => {
                warn!(
                    "The record of the earlier run could not be removed ({}): {}",
                    record.display(),
                    crate::error::describe_io(&error)
                );
            }
            _ => {}
        }
    }

    /// The run has stopped: remove the results it had finished. They are
    /// files this run created under names ending in `.part`; nothing
    /// else is removed.
    fn give_up(self) {
        for finished in &self.finished {
            let _ = std::fs::remove_file(&finished.part);
        }
        // A folder that holds anything is not removed.
        for folder in &self.folders {
            let _ = std::fs::remove_dir(folder);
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

/// Note the result the command names `output` and writes to the file
/// `written`, and the files `inputs` it reads. With the first result of
/// a run the record beside it is read: when it stands for this very
/// run, the command stops with [`Error::AlreadyDone`].
pub fn names_result(output: &Path, written: &Path, inputs: &[&Path]) -> Result<()> {
    let mut guard = run();
    let Some(run) = guard.as_mut() else {
        return Ok(());
    };
    for input in inputs {
        run.reads(input, std::fs::metadata(input).ok().as_ref(), true)?;
    }
    run.names_result(output, written)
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
mod tests {
    use super::*;

    fn arguments(words: &[&str]) -> Vec<String> {
        words.iter().map(|word| word.to_string()).collect()
    }

    /// A run of `command`, as [`start`] begins it.
    fn a_run(command: &[&str]) -> Run {
        Run::new("1.0", &arguments(command), None, false)
    }

    fn write(at: &Path, name: &str, content: &str) -> PathBuf {
        let path = at.join(name);
        std::fs::write(&path, content).unwrap();
        path
    }

    fn text(path: &Path) -> String {
        std::fs::read_to_string(path).unwrap()
    }

    /// The names of the files of a folder.
    fn files(at: &Path) -> Vec<String> {
        let mut names: Vec<String> = std::fs::read_dir(at)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect();
        names.sort();
        names
    }

    /// Write `content` as the result `name` of the run, as an
    /// [`crate::io::compress::Output`] does: under its other name, and
    /// handed to the run when it is complete.
    fn writes(run: &mut Run, at: &Path, name: &str, content: &str) {
        let path = at.join(name);
        run.creates(&path).unwrap();
        let part = write(at, &format!("{name}.part"), content);
        run.finished.push(Finished {
            name: path.clone(),
            path,
            part,
        });
    }

    #[test]
    fn options_beside_the_result_are_no_settings() {
        let arguments = arguments(&[
            "search",
            "exact",
            "reads.tsv.gz",
            "db.fasta",
            "out.tsv",
            "--log",
            "my.log",
            "-g",
            "V",
            "--no-plot",
            "--color=never",
            "--again",
            "--min-count",
            "5",
        ]);
        assert_eq!(
            settings(&arguments),
            [
                "search",
                "exact",
                "reads.tsv.gz",
                "db.fasta",
                "out.tsv",
                "-g",
                "V",
                "--min-count",
                "5"
            ]
        );
    }

    #[test]
    fn the_checksum_is_that_of_md5sum() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("file");
        std::fs::write(&path, "hello\n").unwrap();
        assert_eq!(
            md5_of(&path).unwrap(),
            ("b1946ac92492d2347c6235b4d2611184".to_string(), 6)
        );
        assert_eq!(
            record_of(Path::new("out/reads.tsv")),
            PathBuf::from("out/reads.tsv.run.tsv")
        );
    }

    #[test]
    fn a_record_is_read_back_as_it_was_written() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.tsv.run.tsv");
        let recorded = Recorded {
            layout: LAYOUT.to_string(),
            program: "immunediscover 1.0, build 00000000000000aa".to_string(),
            folder: "..".to_string(),
            command: "search genome a out.tsv -".to_string(),
            placing: false,
            read: BTreeMap::from([
                ("a".to_string(), Some(("abc".to_string(), 3))),
                (STANDARD_INPUT.to_string(), None),
            ]),
            wrote: BTreeMap::from([("out.tsv.gz".to_string(), ("def".to_string(), 9))]),
        };
        assert_eq!(
            recorded.text(),
            "what\tvalue\tmd5\tbytes\n\
             layout\t2\t\t\n\
             program\timmunediscover 1.0, build 00000000000000aa\t\t\n\
             folder\t..\t\t\n\
             command\tsearch genome a out.tsv -\t\t\n\
             read\ta\tabc\t3\n\
             read\tstandard input\t\t\n\
             wrote\tout.tsv.gz\tdef\t9\n"
        );
        recorded.write(&path).unwrap();
        assert_eq!(read_record(&path).as_ref(), Some(&recorded));
        assert_eq!(files(dir.path()), ["out.tsv.run.tsv"]);
        // The record of a run that was still putting its files in place.
        let placing = Recorded {
            placing: true,
            ..recorded
        };
        assert!(placing.text().contains("\nplacing\t\t\t\n"));
        placing.write(&path).unwrap();
        assert_eq!(read_record(&path), Some(placing));
        // A record of version 0.12.0 is read, and has no layout.
        std::fs::write(
            &path,
            "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 0.12.0\t\t\ncommand\tsearch exact a b out.tsv\t\t\nread\ta\tabc\t3\nwrote\tout.tsv.gz\tdef\t9\n",
        )
        .unwrap();
        let earlier = read_record(&path).unwrap();
        assert_eq!(earlier.layout, "");
        assert_eq!(earlier.folder, "");
        assert_eq!(earlier.program, "immunediscover 0.12.0");
        assert_eq!(earlier.wrote["out.tsv.gz"], ("def".to_string(), 9));
        // A file that is no record is none.
        std::fs::write(&path, "case\tcount\nD1\t5\n").unwrap();
        assert_eq!(read_record(&path), None);
        assert_eq!(read_record(&dir.path().join("none.run.tsv")), None);
    }

    #[test]
    fn two_names_of_one_file_are_one_place() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        std::fs::create_dir(at.join("sub")).unwrap();
        let file = write(at, "a.tsv", "a\n");
        assert_eq!(place_of(&file), place_of(&at.join("sub/../a.tsv")));
        assert_eq!(place_of(&file), place_of(&at.join("./a.tsv")));
        // A file that is not there yet has a place as well.
        assert_eq!(
            place_of(&at.join("new.tsv")),
            place_of(&at.join("sub/../new.tsv"))
        );
        assert_ne!(place_of(&at.join("new.tsv")), place_of(&file));
        // Where the system knows no places, the names are compared as
        // they are written.
        assert_eq!(plain(Path::new("./a//b/../c.tsv")), Path::new("a/c.tsv"));
        assert_eq!(plain(Path::new("../c.tsv")), Path::new("../c.tsv"));
        assert_eq!(plain(Path::new("/a/./c.tsv")), Path::new("/a/c.tsv"));
    }

    /// A record says where its run was made, seen from where the record
    /// lies: that stays true when both are moved together, and is not
    /// true for a run in another folder.
    #[test]
    fn a_record_knows_the_folder_of_its_run_from_its_own_place() {
        let way = |from: &str, to: &str| way(Path::new(from), Path::new(to));
        assert_eq!(way("/data/plate1", "/data/plate1"), ".");
        assert_eq!(way("/data/plate1/results", "/data/plate1"), "..");
        assert_eq!(way("/data/plate1/a/b", "/data/plate1"), "../..");
        assert_eq!(way("/data", "/data/plate1"), "plate1");
        assert_eq!(way("/shared/results", "/data/plate1"), "../../data/plate1");
        assert_eq!(way("/", "/data"), "data");
        // Moved together: the same way.
        assert_eq!(way("/moved/plate1/results", "/moved/plate1"), "..");
        // Without a root (where the system knows no places).
        assert_eq!(way("", ""), ".");
        assert_eq!(way("results", ""), "..");

        // The folder of this run, seen from a record in a folder below
        // it and from one beside it.
        let here = std::env::current_dir().unwrap().canonicalize().unwrap();
        let dir = tempfile::tempdir_in(&here).unwrap();
        let below = dir.path().file_name().unwrap().to_str().unwrap();
        assert_eq!(folder_seen_from(&dir.path().join("out.tsv.run.tsv")), "..");
        std::fs::create_dir(dir.path().join("deeper")).unwrap();
        assert_eq!(
            folder_seen_from(&dir.path().join("deeper/../deeper/out.tsv.run.tsv")),
            "../.."
        );
        assert_eq!(folder_seen_from(Path::new("out.tsv.run.tsv")), ".");
        assert_eq!(
            folder_seen_from(&Path::new(below).join("..").join("out.tsv.run.tsv")),
            "."
        );
        // A run in another folder sees another way to the same record.
        let other = tempfile::tempdir().unwrap();
        let elsewhere = folder_seen_from(&other.path().join("out.tsv.run.tsv"));
        assert_ne!(elsewhere, "..");
        assert_eq!(
            plain(&other.path().canonicalize().unwrap().join(&elsewhere)),
            here
        );
    }

    /// What a run reads is what the command names and what is opened,
    /// and nothing else: a file that merely lies beside them, or is the
    /// value of an option, is no input.
    #[test]
    fn the_inputs_of_a_run_are_the_files_it_names_or_opens() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let reads = write(at, "reads.tsv", "well\tcase\n1\tD1\n");
        let genome = write(at, "genome.fa", ">chr1\nACGT\n");
        // Named on the command line as the value of an option, and
        // never read.
        let lying_by = write(at, "V", "not read by anything\n");
        let mut run = a_run(&["search", "exact", "reads.tsv", "out.tsv", "-g", "V"]);
        run.reads(&reads, std::fs::metadata(&reads).ok().as_ref(), true)
            .unwrap();
        run.opened(&genome, std::fs::metadata(&genome).ok().as_ref())
            .unwrap();
        // A second name of the same file is the same input.
        run.opened(
            &at.join("./reads.tsv"),
            std::fs::metadata(&reads).ok().as_ref(),
        )
        .unwrap();
        // What is not there is no input; the check of the inputs says so.
        run.reads(&at.join("missing.tsv"), None, true).unwrap();
        let names: Vec<&Path> = run
            .inputs
            .iter()
            .map(|input| input.name.as_path())
            .collect();
        assert_eq!(names, [reads.as_path(), genome.as_path()]);
        assert!(!run.inputs.iter().any(|input| input.name == lying_by));
        let read = run.read_by_the_run().unwrap();
        assert_eq!(
            read[&text_of(&reads)],
            Some(md5_of(&reads).unwrap()),
            "the checksum of the file as it is"
        );
        assert_eq!(read.len(), 2);
    }

    /// The files of a run are kept apart: what is read is not written,
    /// and the log and the record are neither.
    #[test]
    fn no_file_of_a_run_is_two_things() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let reads = write(at, "reads.tsv.gz", "reads\n");
        let found = std::fs::metadata(&reads).unwrap();
        let said = |result: Result<()>| result.unwrap_err().to_string();

        // The result is the file that is read: by the name that is
        // written, which is not always the name that was given.
        let mut run = a_run(&[]);
        run.reads(&reads, Some(&found), true).unwrap();
        let refused = said(run.names_result(&at.join("reads.tsv"), &reads));
        assert!(
            refused.ends_with("reads.tsv.gz (output): this is also an input file and would be overwritten; choose another name"),
            "{refused}"
        );
        // A file that is opened after it was named as a result.
        let mut run = a_run(&[]);
        run.names_result(&at.join("out.tsv"), &at.join("out.tsv.gz"))
            .unwrap();
        write(at, "out.tsv.gz", "of an earlier run\n");
        let refused = said(run.opened(&at.join("out.tsv.gz"), Some(&found)));
        assert!(refused.contains("out.tsv.gz (output): this is also an input file"));
        // Two results in one file.
        let refused = said(run.names_result(&at.join("other.tsv.gz"), &at.join("./out.tsv.gz")));
        assert!(
            refused.contains("out.tsv.gz (output): another result of the command is written under this name as well"),
            "{refused}"
        );
        // The same name for a file that is written otherwise.
        let refused = said(run.names_result(&at.join("out.tsv"), &at.join("out.tsv")));
        assert!(
            refused.contains("another result of the command"),
            "{refused}"
        );
        // Saying the same twice is saying it once.
        run.names_result(&at.join("./out.tsv"), &at.join("out.tsv.gz"))
            .unwrap();
        assert_eq!(run.results.len(), 1);
        run.creates(&at.join("out.tsv.gz")).unwrap();
        let refused = said(run.creates(&at.join("out.tsv.gz")));
        assert!(refused.contains("writes two of its results to this file"));
        // The record of the run is none of its other files.
        let refused = said(run.will_write(&at.join("out.tsv.run.tsv")));
        assert!(refused.contains("the record of this run is written to this file"));
        let record = write(at, "out.tsv.run.tsv", "");
        let refused = said(run.reads(&record, std::fs::metadata(&record).ok().as_ref(), true));
        assert!(refused.contains("the record of the run would be written over it"));
        // The run ends, and gives up the lock of its result.
        drop(run);
        let mut run = a_run(&[]);
        run.reads(&record, std::fs::metadata(&record).ok().as_ref(), true)
            .unwrap();
        let refused = said(run.names_result(&at.join("out.tsv"), &at.join("out.tsv.gz")));
        assert!(
            refused.contains("out.tsv.run.tsv: the command reads this file, and the record"),
            "{refused}"
        );

        // The log is none of them.
        let log = at.join("run.log");
        let with_log = || Run::new("1.0", &[], Some(&log), false);
        let refused = said(with_log().reads(&at.join("./run.log"), Some(&found), true));
        assert!(
            refused.contains("run.log (log): this file is also given to the command"),
            "{refused}"
        );
        let refused = said(with_log().will_write(&log));
        assert!(refused.contains(
            "run.log: the command writes a file of this name, and the log of this run is written there as well (--log)"
        ));
        // Neither under the name the command was given for a result,
        // nor under the name of the file that is written.
        let refused = said(with_log().names_result(&at.join("run.log"), &at.join("run.log.gz")));
        assert!(
            refused.contains("run.log (log): this file is also given to the command"),
            "{refused}"
        );
        let refused = said(with_log().names_result(&at.join("run"), &log));
        assert!(refused.contains("run.log: the command writes a file of this name"));
        // Until a result is complete it is kept under its name followed
        // by `.part`: that name is a file the run writes, and so neither
        // a file it reads, nor its log, nor another of its results.
        let unfinished = write(at, "new.tsv.part", "an input of this name\n");
        let found = std::fs::metadata(&unfinished).unwrap();
        let mut run = a_run(&[]);
        run.reads(&unfinished, Some(&found), true).unwrap();
        let refused = said(run.names_result(&at.join("new.tsv"), &at.join("new.tsv")));
        assert!(
            refused.contains("new.tsv (output): until this file is complete, the command keeps it under its name followed by `.part`, and")
                && refused.contains("new.tsv.part is an input file that would be overwritten"),
            "{refused}"
        );
        let refused = said(run.creates_beside(&at.join("new.tsv")));
        assert!(refused.contains("this is also an input file"), "{refused}");
        let mut run = a_run(&[]);
        run.will_write(&at.join("new.tsv")).unwrap();
        let refused = said(run.opened(&unfinished, Some(&found)));
        assert!(
            refused.contains(
                "new.tsv.part: the command reads this file, and it would be written over"
            ),
            "{refused}"
        );
        let refused = said(run.will_write(&unfinished));
        assert!(
            refused.contains("differs from this one only by `.part` at the end"),
            "{refused}"
        );
        let mut run = a_run(&[]);
        run.will_write(&unfinished).unwrap();
        let refused = said(run.will_write(&at.join("new.tsv")));
        assert!(
            refused.contains("differs from this one only by `.part` at the end"),
            "{refused}"
        );
        let refused =
            said(Run::new("1.0", &[], Some(&unfinished), false).will_write(&at.join("new.tsv")));
        assert!(
            refused.contains("new.tsv.part (log): until the file")
                && refused.contains("new.tsv is complete, the command keeps it under this name"),
            "{refused}"
        );
        // Saying twice that a file is written is saying it once.
        let mut run = a_run(&[]);
        run.will_write(&at.join("new.tsv")).unwrap();
        run.will_write(&at.join("./new.tsv")).unwrap();
        assert_eq!(run.written.len(), 1);

        // Nor is the log the record of the run.
        let log = at.join("out.tsv.run.tsv");
        let refused = said(
            Run::new("1.0", &[], Some(&log), false)
                .names_result(&at.join("out.tsv"), &at.join("out.tsv.gz")),
        );
        assert!(
            refused.contains(
                "out.tsv.run.tsv: the record of this run is written to this file, and the log"
            ),
            "{refused}"
        );
    }

    /// A command may look at what an earlier run left under the name of
    /// its result before it names the result (`table collect` asks
    /// whether it wrote that table): the file is then what the run
    /// replaces, and no input.
    #[test]
    fn the_earlier_result_may_be_looked_at_before_it_is_named() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let earlier = write(at, "all.tsv.gz", "of an earlier run\n");
        let found = std::fs::metadata(&earlier).unwrap();
        let mut run = a_run(&[]);
        run.opened(&earlier, Some(&found)).unwrap();
        run.names_result(&at.join("all.tsv"), &earlier).unwrap();
        assert!(run.inputs.is_empty());
        // Every run here ends before the next begins: a run holds the
        // lock of its result while it lasts.
        drop(run);
        // The same for what lies under the name the command was given
        // for a result that is written to a file of another name.
        let notes = write(at, "all.tsv", "notes of the user\n");
        let mut run = a_run(&[]);
        run.opened(&notes, std::fs::metadata(&notes).ok().as_ref())
            .unwrap();
        run.names_result(&notes, &earlier).unwrap();
        assert!(run.inputs.is_empty());
        drop(run);
        let mut run = a_run(&[]);
        run.reads(&notes, std::fs::metadata(&notes).ok().as_ref(), true)
            .unwrap();
        let refused = run.names_result(&notes, &earlier).unwrap_err().to_string();
        assert!(
            refused.contains("all.tsv (output): this is also an input file"),
            "{refused}"
        );
        // A file the command named as an input is never written over.
        let mut run = a_run(&[]);
        run.opened(&earlier, Some(&found)).unwrap();
        run.reads(&earlier, Some(&found), true).unwrap();
        assert!(run.names_result(&at.join("all.tsv"), &earlier).is_err());
    }

    /// The four steps of a run that ends well.
    #[test]
    fn a_run_that_ends_well_puts_its_results_in_place_and_writes_its_record() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let input = write(at, "in.tsv", "a\n1\n");
        let out = at.join("out.tsv");
        let mut run = a_run(&["table", "x", "in.tsv", "out.tsv"]);
        run.reads(&input, std::fs::metadata(&input).ok().as_ref(), true)
            .unwrap();
        run.names_result(&out, &out).unwrap();
        writes(&mut run, at, "out.tsv", "result\n");
        writes(&mut run, at, "out.tsv.side", "beside\n");
        // Until the run has ended nothing stands under the names, and the
        // run holds the lock of its result.
        assert_eq!(
            files(at),
            [
                "in.tsv",
                "out.tsv.lock",
                "out.tsv.part",
                "out.tsv.side.part"
            ]
        );
        run.put_in_place().unwrap();
        assert_eq!(
            files(at),
            ["in.tsv", "out.tsv", "out.tsv.run.tsv", "out.tsv.side"]
        );
        assert_eq!(text(&out), "result\n");
        let recorded = read_record(&record_of(&out)).unwrap();
        assert_eq!(recorded.layout, LAYOUT);
        assert_eq!(recorded.program, program_line("1.0"));
        assert_eq!(recorded.command, "table x in.tsv out.tsv");
        // The checksums and sizes are those `md5sum` and `wc -c` give
        // for the three files.
        let checked = |md5: &str, bytes: u64| (md5.to_string(), bytes);
        assert_eq!(
            recorded.read,
            BTreeMap::from([(
                text_of(&input),
                Some(checked("34ff2335cbe2045ddc3b78993d1e971d", 4))
            )])
        );
        assert_eq!(
            recorded.wrote,
            BTreeMap::from([
                (
                    text_of(&out),
                    checked("a5b1e83cd0273aefdf9cca2994b97c77", 7)
                ),
                (
                    text_of(&at.join("out.tsv.side")),
                    checked("2904f5d0ea3aefdeaeed796f0c85c7ec", 7)
                ),
            ])
        );
    }

    /// A run that stops removes what it wrote, and nothing else: not the
    /// earlier result, not its record, not a file that lies beside them.
    #[test]
    fn a_run_that_stops_removes_only_what_it_wrote() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        // An earlier run of the same result.
        let mut first = a_run(&["first"]);
        first.names_result(&out, &out).unwrap();
        writes(&mut first, at, "out.tsv", "first result\n");
        writes(&mut first, at, "out.tsv.side", "first side\n");
        first.put_in_place().unwrap();
        write(at, "out.tsv.notes", "of the user\n");
        write(at, "out.fastq.gz", "raw reads\n");
        let before: Vec<(String, String)> = files(at)
            .into_iter()
            .map(|name| (name.clone(), text(&at.join(name))))
            .collect();

        let mut second = a_run(&["second"]);
        second.names_result(&out, &out).unwrap();
        assert!(second.earlier.is_some());
        writes(&mut second, at, "out.tsv", "second result\n");
        // The earlier result still stands while the new one is written.
        assert_eq!(text(&out), "first result\n");
        second.give_up();
        let after: Vec<(String, String)> = files(at)
            .into_iter()
            .map(|name| (name.clone(), text(&at.join(name))))
            .collect();
        assert_eq!(after, before);
    }

    /// A result that cannot take its name when the run is put in place
    /// (a folder of that name appeared while the run worked) fails the
    /// run. The files that still wait are removed, and nothing else: not
    /// the folder, not a file beside it. The run leaves no record.
    #[test]
    fn a_result_that_cannot_take_its_name_fails_the_run_and_leaves_no_part() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        write(at, "out.tsv.notes", "of the user\n");
        let mut run = a_run(&["command"]);
        run.names_result(&out, &out).unwrap();
        writes(&mut run, at, "out.tsv", "result\n");
        writes(&mut run, at, "out.tsv.side", "beside\n");
        writes(&mut run, at, "out.tsv.last", "last\n");
        std::fs::create_dir(at.join("out.tsv.side")).unwrap();
        write(at, "out.tsv.side/inside", "of the user as well\n");
        let refused = run.put_in_place().unwrap_err().to_string();
        assert!(refused.contains("out.tsv.side"), "{refused}");
        assert_eq!(
            files(at),
            [
                "out.tsv",
                "out.tsv.notes",
                "out.tsv.run.tsv",
                "out.tsv.side"
            ],
            "the result put in place before, a record that says so, and the files of the user"
        );
        let left = read_record(&record_of(&out)).unwrap();
        assert!(left.placing);
        // The command is not taken for done, and what the run left is
        // replaced by a run that ends well.
        let mut again = a_run(&["command"]);
        again.names_result(&out, &out).unwrap();
        writes(&mut again, at, "out.tsv.other", "of the second run\n");
        again.put_in_place().unwrap();
        assert_eq!(
            files(at),
            [
                "out.tsv.notes",
                "out.tsv.other",
                "out.tsv.run.tsv",
                "out.tsv.side"
            ]
        );
        assert_eq!(text(&at.join("out.tsv.notes")), "of the user\n");
        assert_eq!(files(&at.join("out.tsv.side")), ["inside"]);
        assert_eq!(
            text(&at.join("out.tsv.side/inside")),
            "of the user as well\n"
        );
    }

    /// A run that is killed between the first and the last file it puts in
    /// place leaves a record that lists the files of the run before it as
    /// well. The next run removes those it does not write. (The earlier
    /// record was gone by then, and a file of an earlier run stayed beside
    /// the new result for good: the reads of a donor that the new sheet
    /// does not have.)
    #[test]
    fn a_run_killed_while_it_puts_its_files_in_place_is_made_good_by_the_next() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        let mut first = a_run(&["first"]);
        first.names_result(&out, &out).unwrap();
        for name in ["out.tsv", "out.tsv.a", "out.tsv.b"] {
            writes(&mut first, at, name, "of the first run\n");
        }
        first.put_in_place().unwrap();
        // The second run writes two of the three, and comes as far as the
        // first of them.
        let mut second = a_run(&["second"]);
        second.names_result(&out, &out).unwrap();
        writes(&mut second, at, "out.tsv", "of the second run\n");
        writes(&mut second, at, "out.tsv.a", "of the second run\n");
        let recorded = Recorded {
            layout: LAYOUT.to_string(),
            program: second.program.clone(),
            folder: second.folder.clone(),
            command: second.command.clone(),
            wrote: second
                .finished
                .iter()
                .map(|file| (text_of(&file.name), md5_of(&file.part).unwrap()))
                .collect(),
            ..Recorded::default()
        };
        second.announce_placing(&record_of(&out), &recorded);
        std::fs::rename(at.join("out.tsv.part"), &out).unwrap();
        drop(second);
        let left = read_record(&record_of(&out)).unwrap();
        assert!(left.placing);
        assert_eq!(left.wrote.len(), 3);

        let mut third = a_run(&["second"]);
        third.names_result(&out, &out).unwrap();
        writes(&mut third, at, "out.tsv", "of the second run\n");
        writes(&mut third, at, "out.tsv.a", "of the second run\n");
        third.put_in_place().unwrap();
        assert_eq!(files(at), ["out.tsv", "out.tsv.a", "out.tsv.run.tsv"]);
        assert!(!read_record(&record_of(&out)).unwrap().placing);
        // Now it is done, and is not computed again.
        let mut fourth = a_run(&["second"]);
        assert!(matches!(
            fourth.names_result(&out, &out),
            Err(Error::AlreadyDone(_))
        ));
    }

    /// What the earlier run of a result wrote and the new run does not
    /// write again is removed, when it is still what that run wrote. A
    /// file the user changed stays, and so does every file the earlier
    /// run did not write.
    #[test]
    fn what_an_earlier_run_wrote_is_removed_when_it_is_superseded() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        let mut first = a_run(&["first"]);
        first.names_result(&out, &out).unwrap();
        writes(&mut first, at, "out.tsv", "first result\n");
        writes(&mut first, at, "out.tsv.side", "first side\n");
        writes(&mut first, at, "out.tsv.other", "first other\n");
        writes(
            &mut first,
            at,
            "out.tsv.read-again",
            "first, read by the second\n",
        );
        first.put_in_place().unwrap();
        // The user changes one of the files and keeps notes of a
        // similar name.
        write(at, "out.tsv.other", "changed by the user\n");
        write(at, "out.tsv.side.notes", "of the user\n");
        write(at, "out.tsv.side2", "first side\n");

        let mut second = a_run(&["second"]);
        let read_again = at.join("out.tsv.read-again");
        second
            .reads(
                &read_again,
                std::fs::metadata(&read_again).ok().as_ref(),
                true,
            )
            .unwrap();
        second.names_result(&out, &out).unwrap();
        writes(&mut second, at, "out.tsv", "second result\n");
        second.put_in_place().unwrap();
        assert_eq!(
            files(at),
            [
                "out.tsv",
                "out.tsv.other",
                "out.tsv.read-again",
                "out.tsv.run.tsv",
                "out.tsv.side.notes",
                "out.tsv.side2",
            ],
            "out.tsv.side is gone, and nothing else"
        );
        assert_eq!(text(&out), "second result\n");
        assert_eq!(text(&at.join("out.tsv.other")), "changed by the user\n");
        let recorded = read_record(&record_of(&out)).unwrap();
        assert_eq!(recorded.command, "second");
        assert_eq!(recorded.wrote.keys().collect::<Vec<_>>(), [&text_of(&out)]);
    }

    /// A record that this build did not write is the record of another
    /// run: it is replaced, and no file is removed because it lists it.
    /// A record of version 0.12.0 lists files by guess, raw reads among
    /// them.
    #[test]
    fn a_record_of_another_build_removes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("plate");
        let reads = write(at, "plate.fastq.gz", "raw reads\n");
        let side = write(at, "plate.log", "wells\n");
        let entry = |path: &Path| {
            let (md5, bytes) = md5_of(path).unwrap();
            format!("wrote\t{}\t{md5}\t{bytes}\n", path.display())
        };
        let lists_both = format!("{}{}", entry(&reads), entry(&side));
        let this = program_line("1.0");
        let here = folder_seen_from(&record_of(&out));
        let records = [
            // As version 0.12.0 wrote it.
            format!("what\tvalue\tmd5\tbytes\nprogram\timmunediscover 1.0\t\t\ncommand\tfirst\t\t\n{lists_both}"),
            // Another build of this version.
            format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\timmunediscover 1.0, build 0000000000000000\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
            // This build, and another layout.
            format!("what\tvalue\tmd5\tbytes\nlayout\t1\t\t\nprogram\t{this}\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
            // This build, for a run in another folder: the names are
            // not the files of this run.
            format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\nfolder\t{here}/elsewhere\t\t\ncommand\tfirst\t\t\n{lists_both}"),
            format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
        ];
        for record in records {
            std::fs::write(record_of(&out), &record).unwrap();
            let mut run = a_run(&["second"]);
            run.names_result(&out, &out).unwrap();
            assert!(run.earlier.is_none(), "{record}");
            writes(&mut run, at, "plate", "result\n");
            run.put_in_place().unwrap();
            assert_eq!(text(&reads), "raw reads\n", "{record}");
            assert_eq!(text(&side), "wells\n", "{record}");
            let recorded = read_record(&record_of(&out)).unwrap();
            assert_eq!(recorded.command, "second");
            assert_eq!(recorded.program, program_line("1.0"));
        }
        // The same list in a record of this build for a run in this
        // folder is trusted: the files are what the earlier run wrote.
        std::fs::write(
            record_of(&out),
            format!(
                "what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"
            ),
        )
        .unwrap();
        let mut run = a_run(&["second"]);
        run.names_result(&out, &out).unwrap();
        assert!(run.earlier.is_some());
        writes(&mut run, at, "plate", "result\n");
        run.put_in_place().unwrap();
        assert!(!reads.exists() && !side.exists());
    }

    /// The question whether a result is already there, and every way in
    /// which the answer is no.
    #[test]
    fn a_result_is_already_there_only_when_nothing_has_changed() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let input = write(at, "in.tsv", "a\n1\n");
        let out = at.join("out.tsv");
        let found = |path: &Path| std::fs::metadata(path).ok();
        // A run of `command` that names `inputs` as what it reads.
        let reading = |command: &str, inputs: &[&Path]| -> Run {
            let mut run = a_run(&[command]);
            for input in inputs {
                run.reads(input, found(input).as_ref(), true).unwrap();
            }
            run
        };
        let again = |command: &str, inputs: &[&Path]| -> Result<()> {
            reading(command, inputs).names_result(&out, &out)
        };
        let mut first = reading("command", &[&input]);
        first.names_result(&out, &out).unwrap();
        writes(&mut first, at, "out.tsv", "result\n");
        first.put_in_place().unwrap();
        let record = text(&record_of(&out));

        let why = |recorded: &Recorded, command: &str, inputs: &[&Path]| {
            let mut run = reading(command, inputs);
            run.keeps_record_at(&record_of(&out)).unwrap();
            run.differs_from(recorded)
        };
        let recorded = read_record(&record_of(&out)).unwrap();
        // The same run.
        assert_eq!(why(&recorded, "command", &[&input]), None);
        match again("command", &[&input]) {
            Err(Error::AlreadyDone(said)) => assert!(
                said.contains(
                    "out.tsv is already there: the same command was run on the same files before"
                ),
                "{said}"
            ),
            other => panic!("{other:?}"),
        }
        // Other settings, another input.
        assert_eq!(
            why(&recorded, "other", &[&input]).unwrap(),
            "the command or its settings are other ones"
        );
        let second = write(at, "second.tsv", "a\n2\n");
        assert_eq!(
            why(&recorded, "command", &[&input, &second]).unwrap(),
            "other files are read"
        );
        // Another build, another layout.
        let mut other = read_record(&record_of(&out)).unwrap();
        other.program = "immunediscover 1.0, build 0000000000000000".to_string();
        assert_eq!(
            why(&other, "command", &[&input]).unwrap(),
            format!(
                "it was written by immunediscover 1.0, build 0000000000000000, this is immunediscover 1.0, build {BUILD}"
            )
        );
        let mut other = read_record(&record_of(&out)).unwrap();
        other.layout = String::new();
        assert!(why(&other, "command", &[&input])
            .unwrap()
            .contains("not laid out"));
        // A run in another folder.
        let mut other = read_record(&record_of(&out)).unwrap();
        other.folder.push_str("/elsewhere");
        assert_eq!(
            why(&other, "command", &[&input]).unwrap(),
            "it was written by a run in another folder, so the files it names are not the files of this run"
        );
        // A record that lists no result stands for none.
        let mut other = read_record(&record_of(&out)).unwrap();
        other.wrote.clear();
        assert_eq!(
            why(&other, "command", &[&input]).unwrap(),
            "it lists no file that was written"
        );
        // Standard input cannot be compared.
        let mut other = read_record(&record_of(&out)).unwrap();
        other.read.insert(STANDARD_INPUT.to_string(), None);
        assert!(why(&other, "command", &[&input])
            .unwrap()
            .starts_with("it read standard input"));
        // A file that changed, with the same size and with another; a
        // file that is gone.
        std::fs::write(&input, "a\n2\n").unwrap();
        assert!(why(&recorded, "command", &[&input])
            .unwrap()
            .ends_with("in.tsv has changed"));
        std::fs::write(&input, "a\n1\n").unwrap();
        std::fs::write(&out, "result and more\n").unwrap();
        assert!(why(&recorded, "command", &[&input])
            .unwrap()
            .ends_with("out.tsv has changed"));
        std::fs::remove_file(&out).unwrap();
        assert!(why(&recorded, "command", &[&input])
            .unwrap()
            .ends_with("out.tsv is not there any more"));
        assert!(again("command", &[&input]).is_ok());
        assert_eq!(text(&record_of(&out)), record);
    }

    /// An input that is not the file any more that the run first met
    /// cannot be vouched for, and the run leaves no record; its result
    /// is put in place all the same.
    #[test]
    fn a_run_whose_input_changed_leaves_no_record() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        for change in ["longer", "gone", "same size, later"] {
            let input = write(at, "in.tsv", "a\n1\n");
            let _ = std::fs::remove_file(record_of(&out));
            let mut run = a_run(&["command"]);
            run.opened(&input, std::fs::metadata(&input).ok().as_ref())
                .unwrap();
            run.names_result(&out, &out).unwrap();
            match change {
                "longer" => std::fs::write(&input, "a\n1\n2\n").unwrap(),
                "gone" => std::fs::remove_file(&input).unwrap(),
                _ => {
                    // The same bytes in number, written at another time.
                    let met = run.inputs[0].stamp.unwrap();
                    run.inputs[0].stamp = Some(Stamp {
                        changed: met
                            .changed
                            .map(|time| time - std::time::Duration::from_secs(5)),
                        ..met
                    });
                    std::fs::write(&input, "a\n2\n").unwrap();
                }
            }
            assert_eq!(
                run.read_by_the_run().unwrap_err(),
                [text_of(&input)],
                "{change}"
            );
            writes(&mut run, at, "out.tsv", "result\n");
            run.put_in_place().unwrap();
            assert_eq!(text(&out), "result\n", "{change}");
            assert!(!record_of(&out).exists(), "{change}");
        }
    }

    /// A run that ends well without a result leaves no record. What the
    /// earlier run of that result wrote is removed with its record: it
    /// is not what the command gives now.
    #[test]
    fn a_run_without_a_result_leaves_no_record() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        let mut run = a_run(&["first"]);
        run.names_result(&out, &out).unwrap();
        run.put_in_place().unwrap();
        assert!(files(at).is_empty());

        let mut first = a_run(&["first"]);
        first.names_result(&out, &out).unwrap();
        writes(&mut first, at, "out.tsv", "first result\n");
        first.put_in_place().unwrap();
        write(at, "out.tsv.notes", "of the user\n");
        let mut second = a_run(&["second"]);
        second.names_result(&out, &out).unwrap();
        second.put_in_place().unwrap();
        assert_eq!(files(at), ["out.tsv.notes"]);

        // A record this build did not write stays with its files.
        write(at, "out.tsv", "of 0.12.0\n");
        let old =
            "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 0.12.0\t\t\ncommand\tfirst\t\t\n";
        write(at, "out.tsv.run.tsv", old);
        let mut third = a_run(&["third"]);
        third.names_result(&out, &out).unwrap();
        third.put_in_place().unwrap();
        assert_eq!(files(at), ["out.tsv", "out.tsv.notes", "out.tsv.run.tsv"]);
        assert_eq!(text(&record_of(&out)), old);
    }

    /// A run that read standard input says so in its record, without a
    /// checksum.
    #[test]
    fn standard_input_is_in_the_record_without_a_checksum() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let out = at.join("out.tsv");
        let mut run = a_run(&["command", "-"]);
        run.names_result(&out, &out).unwrap();
        run.standard_input = true;
        writes(&mut run, at, "out.tsv", "result\n");
        run.put_in_place().unwrap();
        let recorded = read_record(&record_of(&out)).unwrap();
        assert_eq!(
            recorded.read,
            BTreeMap::from([(STANDARD_INPUT.to_string(), None)])
        );
        let mut again = a_run(&["command", "-"]);
        again.names_result(&out, &out).unwrap();
        assert!(again.earlier.is_some(), "computed anew, and trusted");
    }

    #[test]
    fn a_run_that_stops_removes_the_empty_folders_it_made_and_no_other() {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let kept = at.join("kept");
        std::fs::create_dir(&kept).unwrap();
        let mut run = a_run(&["preprocess", "demultiplex"]);
        let deeper = at.join("made").join("deeper");
        let missing: Vec<PathBuf> = deeper
            .ancestors()
            .take_while(|folder| !folder.exists())
            .map(Path::to_path_buf)
            .collect();
        assert_eq!(missing, [deeper.clone(), at.join("made")]);
        std::fs::create_dir_all(&deeper).unwrap();
        run.folders.extend(missing);
        let full = at.join("full");
        std::fs::create_dir(&full).unwrap();
        write(&full, "note.txt", "kept");
        run.folders.push(full.clone());
        run.folders.push(kept.join("inner"));
        run.give_up();
        assert!(!at.join("made").exists());
        assert!(full.join("note.txt").exists());
        assert!(kept.exists());
    }
}
