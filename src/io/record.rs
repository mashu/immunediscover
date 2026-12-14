//! The record of a run, kept beside its result, and the question it
//! answers: is this result already there?
//!
//! A command that writes a result names it with
//! [`crate::io::inputs::check_output`] before it starts to work. At that
//! moment the record beside the result is read, if there is one. When it
//! was written by the same version of the program, for the same command
//! with the same settings, the files the command reads are the same bytes
//! as then and the files it wrote are still there unchanged, the result
//! is already there and the command stops without computing anything
//! ([`Error::AlreadyDone`]). `--again` computes it anew.
//!
//! The record is a small table, `<output>.run.tsv`, with the columns
//! [`COLUMNS`]: the program and its version, the command, and every file
//! that was read or written with its MD5 checksum and its size. It is
//! written when the command has finished.
//!
//! A run that stops has no record. When it had begun to write over the
//! result of an earlier run, that result is no longer whole: its record
//! and what is left of it are removed ([`stopped`]), so that nothing in
//! the folder says a result is there that is not.
//!
//! The log of a run is none of the files the run reads or writes:
//! [`given_as`] and [`not_the_log`] find the command line that would
//! write the log into one of them, or one of them over the log.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use md5::{Digest, Md5};

use crate::error::{Error, Result};
use crate::logging::run_log::shell_quoted;
use crate::{info, warn};

/// The columns of a record.
pub const COLUMNS: [&str; 4] = ["what", "value", "md5", "bytes"];

/// What is added to the name of a result to name its record.
pub const ENDING: &str = ".run.tsv";

/// Options that leave a result as it is: a run with other values of them
/// is the same run. The second member says whether a value follows.
const BESIDE_THE_RESULT: [(&str, bool); 5] = [
    ("--log", true),
    ("--no-log", false),
    ("--no-plot", false),
    ("--color", true),
    ("--again", false),
];

struct Run {
    version: String,
    /// The command with its settings, as it is written into the record.
    command: String,
    /// Arguments that named a file when the run started.
    named: Vec<PathBuf>,
    /// Files the command said it reads.
    read: Vec<PathBuf>,
    /// Results the command said it writes, as they were named.
    outputs: Vec<PathBuf>,
    /// The log of the run, which changes with every run.
    log: Option<PathBuf>,
    again: bool,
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

/// The arguments that name a file that is there: `reads.tsv`, and the
/// value of `--option=reads.tsv`.
fn files_named(kept: &[&str]) -> Vec<PathBuf> {
    kept.iter()
        .map(|argument| {
            let value = argument
                .split_once('=')
                .filter(|_| argument.starts_with("--"))
                .map_or(*argument, |(_, value)| value);
            PathBuf::from(value)
        })
        .filter(|path| path.is_file())
        .collect()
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
        _ => path.to_path_buf(),
    }
}

/// The argument of the command that names the file `log`, if one does:
/// the log of the run would be written into a file the command works
/// with. Asked before the log is begun.
pub fn given_as(log: &Path, arguments: &[String]) -> Option<PathBuf> {
    let place = place_of(log);
    files_named(&settings(arguments))
        .into_iter()
        .find(|named| place_of(named) == place)
}

/// Stop when `path`, a file the command is about to write, is where the
/// log of this run is written: one of the two would be lost in the
/// other.
pub fn not_the_log(path: &Path) -> Result<()> {
    let guard = run();
    let Some(log) = guard.as_ref().and_then(|run| run.log.as_ref()) else {
        return Ok(());
    };
    if place_of(path) != place_of(log) {
        return Ok(());
    }
    Err(Error::invalid(format!(
        "{}: the command writes a file of this name, and the log of this run is written there as well (--log). Give the log another name",
        path.display()
    )))
}

/// Begin the record of this run of `arguments` (without the name of the
/// program). `log` is where the run is logged, `again` whether a result
/// that is already there is computed anew.
pub fn start(version: &str, arguments: &[String], log: Option<&Path>, again: bool) {
    let kept = settings(arguments);
    let named = files_named(&kept);
    *run() = Some(Run {
        version: version.to_string(),
        command: kept
            .iter()
            .map(|argument| shell_quoted(argument))
            .collect::<Vec<_>>()
            .join(" "),
        named,
        read: Vec::new(),
        outputs: Vec::new(),
        log: log.map(Path::to_path_buf),
        again,
    });
}

/// Note a file the command reads.
pub fn reads(path: &Path) {
    if let Some(run) = run().as_mut() {
        if !run.read.iter().any(|known| known == path) {
            run.read.push(path.to_path_buf());
        }
    }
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

/// Where the record of a result is kept.
pub fn record_of(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_os_string();
    name.push(ENDING);
    PathBuf::from(name)
}

fn text_of(path: &Path) -> String {
    path.display().to_string()
}

/// What a record says: the program, the command, and the checksum and
/// size of every file read and written, by its name.
#[derive(Debug, Default, PartialEq, Eq)]
struct Recorded {
    program: String,
    command: String,
    read: BTreeMap<String, (String, u64)>,
    wrote: BTreeMap<String, (String, u64)>,
}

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
            "program" => recorded.program = value.to_string(),
            "command" => recorded.command = value.to_string(),
            "read" | "wrote" => {
                let entry = (md5.to_string(), bytes.parse().ok()?);
                let files = if what == "read" {
                    &mut recorded.read
                } else {
                    &mut recorded.wrote
                };
                files.insert(value.to_string(), entry);
            }
            _ => return None,
        }
    }
    Some(recorded)
}

/// Whether the file `name` is still the bytes the record has for it; if
/// not, what became of it.
fn unchanged(name: &str, (md5, bytes): &(String, u64)) -> std::result::Result<(), String> {
    let path = Path::new(name);
    let size = match std::fs::metadata(path) {
        Ok(found) if found.is_file() => found.len(),
        _ => return Err(format!("{name} is not there any more")),
    };
    // The size is asked first: it is cheap, and a file of another size is
    // another file.
    if size != *bytes {
        return Err(format!("{name} has changed"));
    }
    match md5_of(path) {
        Ok((now, _)) if now == *md5 => Ok(()),
        _ => Err(format!("{name} has changed")),
    }
}

impl Run {
    fn program(&self) -> String {
        format!("immunediscover {}", self.version)
    }

    /// The files this run reads, by name: those the command named as its
    /// inputs and every argument that names a file, without `written`
    /// (results of an earlier run that lie where they are written again),
    /// the results named so far and the log.
    fn inputs(&self, written: &BTreeMap<String, (String, u64)>) -> Vec<String> {
        let mut names: Vec<String> = self
            .read
            .iter()
            .chain(&self.named)
            .filter(|path| !self.outputs.contains(path) && self.log.as_ref() != Some(path))
            .map(|path| text_of(path))
            .filter(|name| !written.contains_key(name))
            .collect();
        names.sort();
        names.dedup();
        names
    }

    /// Why the record does not stand for this run, or `None` when it does.
    fn differs_from(&self, recorded: &Recorded) -> Option<String> {
        if recorded.program != self.program() {
            return Some(format!(
                "it was written by {}, this is {}",
                recorded.program,
                self.program()
            ));
        }
        if recorded.command != self.command {
            return Some("the command or its settings are other ones".to_string());
        }
        let inputs = self.inputs(&recorded.wrote);
        if inputs.iter().ne(recorded.read.keys()) {
            return Some("other files are read".to_string());
        }
        recorded
            .read
            .iter()
            .chain(&recorded.wrote)
            .find_map(|(name, entry)| unchanged(name, entry).err())
    }
}

/// Note a result the command writes. With the first result of a run the
/// record beside it is read: when it stands for this very run, the
/// command stops with [`Error::AlreadyDone`].
pub fn writes(output: &Path) -> Result<()> {
    let mut guard = run();
    let Some(run) = guard.as_mut() else {
        return Ok(());
    };
    let first = run.outputs.is_empty();
    if !run.outputs.iter().any(|known| known == output) {
        run.outputs.push(output.to_path_buf());
    }
    if !first || run.again {
        return Ok(());
    }
    let record = record_of(output);
    let Some(recorded) = read_record(&record) else {
        return Ok(());
    };
    match run.differs_from(&recorded) {
        None => {
            let results: Vec<&str> = recorded.wrote.keys().map(String::as_str).collect();
            Err(Error::AlreadyDone(format!(
                "{} {} already there: the same command was run on the same files before, and what it wrote has not changed since ({}). Nothing was computed. To compute it anew, add --again",
                results.join(", "),
                if results.len() == 1 { "is" } else { "are" },
                record.display()
            )))
        }
        Some(why) => {
            info!(
                "{} is the record of another run ({why}): computing anew",
                record.display()
            );
            Ok(())
        }
    }
}

/// The files a run wrote for the result named `output`: the files of its
/// folder whose names begin with the name of the result (`reads.tsv.gz`
/// and `reads.tsv.gz.gzi` for `reads.tsv`), without logs and records.
fn written_for(output: &Path) -> Vec<PathBuf> {
    let Some(name) = output.file_name().and_then(|name| name.to_str()) else {
        return Vec::new();
    };
    let folder = match output.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    };
    let in_folder = |file: &str| match output.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.join(file),
        _ => PathBuf::from(file),
    };
    let mut found: Vec<PathBuf> = std::fs::read_dir(&folder)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|entry| entry.path().is_file())
        .filter_map(|entry| entry.file_name().into_string().ok())
        .filter(|file| file.starts_with(name) && !file.ends_with(".log") && !file.ends_with(ENDING))
        .map(|file| in_folder(&file))
        .collect();
    found.sort();
    found
}

/// Write the record of the run that has just finished, beside its first
/// result. A run that named no result leaves none. A record that cannot
/// be written is no reason to fail: the results are there.
pub fn finish() {
    let Some(run) = run().take() else {
        return;
    };
    let Some(first) = run.outputs.first() else {
        return;
    };
    let mut wrote: BTreeMap<String, (String, u64)> = BTreeMap::new();
    for path in run.outputs.iter().flat_map(|output| written_for(output)) {
        if run.log.as_ref() == Some(&path) {
            continue;
        }
        if let Ok(entry) = md5_of(&path) {
            wrote.insert(text_of(&path), entry);
        }
    }
    let mut lines = vec![
        COLUMNS.join("\t"),
        format!("program\t{}\t\t", run.program()),
        format!("command\t{}\t\t", run.command),
    ];
    for name in run.inputs(&wrote) {
        match md5_of(Path::new(&name)) {
            Ok((md5, bytes)) => lines.push(format!("read\t{name}\t{md5}\t{bytes}")),
            // A file that is gone cannot be vouched for: no record.
            Err(_) => return,
        }
    }
    for (name, (md5, bytes)) in &wrote {
        lines.push(format!("wrote\t{name}\t{md5}\t{bytes}"));
    }
    let record = record_of(first);
    if let Err(error) = std::fs::write(&record, lines.join("\n") + "\n") {
        warn!(
            "The record of this run could not be written to {}: {}",
            record.display(),
            crate::error::describe_io(&error)
        );
    }
}

/// Forget the run without a record: its result was already there.
pub fn abandon() {
    run().take();
}

/// Forget the run that stopped on an error. When it had begun to write
/// over the result of an earlier run, the record of that run stands for
/// files that are gone: the record is removed, and with it the files it
/// lists that are still as that run wrote them, which are what is left
/// of a result that is no longer there. A result the run did not touch
/// stays with its record.
pub fn stopped() {
    let Some(run) = run().take() else {
        return;
    };
    let Some(first) = run.outputs.first() else {
        return;
    };
    let record = record_of(first);
    let Some(recorded) = read_record(&record) else {
        return;
    };
    // Only what the record lists under the name the result has in this
    // run: a record written from another folder names its files in
    // another way, and nothing can be said about them from here.
    let name = text_of(first);
    let (whole, broken): (Vec<_>, Vec<_>) = recorded
        .wrote
        .iter()
        .filter(|(file, _)| file.starts_with(&name))
        .partition(|(file, entry)| unchanged(file, entry).is_ok());
    if broken.is_empty() {
        return;
    }
    let mut removed = Vec::new();
    for (file, _) in whole {
        if std::fs::remove_file(file).is_ok() {
            removed.push(file.as_str());
        }
    }
    let _ = std::fs::remove_file(&record);
    if !removed.is_empty() {
        info!(
            "The run stopped after it had begun to write over an earlier result. What was left of that result was removed: {}",
            removed.join(", ")
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_beside_the_result_are_no_settings() {
        let arguments: Vec<String> = [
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
        ]
        .iter()
        .map(|a| a.to_string())
        .collect();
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
        std::fs::write(
            &path,
            "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 1.0\t\t\ncommand\tsearch exact a b out.tsv\t\t\nread\ta\tabc\t3\nwrote\tout.tsv.gz\tdef\t9\n",
        )
        .unwrap();
        let recorded = read_record(&path).unwrap();
        assert_eq!(recorded.program, "immunediscover 1.0");
        assert_eq!(recorded.command, "search exact a b out.tsv");
        assert_eq!(recorded.read["a"], ("abc".to_string(), 3));
        assert_eq!(recorded.wrote["out.tsv.gz"], ("def".to_string(), 9));
        // A file that is no record is none.
        std::fs::write(&path, "case\tcount\nD1\t5\n").unwrap();
        assert_eq!(read_record(&path), None);
    }
}
