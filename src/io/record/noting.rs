//! What the run says of its files while it works: what it reads, what it
//! writes, and which results it names. No file may be two of these, and a
//! result that is there already ends the run ([`super`]).

use std::fs::Metadata;
use std::path::{Path, PathBuf};

use super::names::{folder_seen_from, lock_of, place_of, record_of, ENDING, LOCK_ENDING};
use super::table::{compared, is_no_record, no_record, read_record, Now, Recorded, LAYOUT};
use super::{Input, Run, Stamp, STANDARD_INPUT};
use crate::error::{Error, Result};
use crate::info;
use crate::io::compress::part_path;
use crate::io::lock::{process_named, Lock, Refused};
use crate::io::path::target_of;
use crate::logging::run_log;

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

impl Run {
    pub(super) fn is_lock(&self, place: &Path) -> bool {
        self.locks.iter().any(|(lock, _)| lock == place)
    }

    /// Take the lock of the result that is written to `written`, before
    /// anything of it is read, removed or written: a second run on the
    /// same result is refused while this one lasts. What is no ordinary
    /// file (a pipe, a device) is written to as it is and has no lock.
    pub(super) fn lock_result(&mut self, written: &Path) -> Result<()> {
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

    pub(super) fn is_log(&self, place: &Path) -> bool {
        self.log.as_ref().is_some_and(|log| place_of(log) == place)
    }

    /// Whether the record of the run is written to the file at `place`,
    /// or is kept there until it is complete.
    pub(super) fn is_record(&self, place: &Path) -> bool {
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
    pub(super) fn begin_work(&mut self) -> Result<()> {
        if self.working {
            return Ok(());
        }
        self.working = true;
        run_log::open().map_err(|(log, refused)| Error::invalid(refused.said_of(&log)))
    }

    /// Note a file the run reads: `found` is what the system says of it,
    /// `declared` whether the command named it as an input.
    pub(super) fn reads(
        &mut self,
        path: &Path,
        found: Option<&Metadata>,
        declared: bool,
    ) -> Result<()> {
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
    pub(super) fn opened(&mut self, path: &Path, found: Option<&Metadata>) -> Result<()> {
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
    pub(super) fn will_write(&mut self, written: &Path) -> Result<()> {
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
    pub(super) fn is_result(&self, path: &Path) -> bool {
        let place = place_of(path);
        self.results
            .iter()
            .any(|(named, written)| *named == place || *written == place)
    }

    /// [`Run::names_result_as`] for a result that is named as it was
    /// given.
    #[cfg(test)]
    pub(super) fn names_result(&mut self, output: &Path, written: &Path) -> Result<()> {
        self.names_result_as(output, written, output)
    }

    /// Note the result the command was given as `output`, writes to the
    /// file `written` and names `result`: its record is named after
    /// `result`, and so is everything else beside it. With the first
    /// result the record beside it is read, and when it stands for this
    /// very run the command stops with [`Error::AlreadyDone`].
    pub(super) fn names_result_as(
        &mut self,
        output: &Path,
        written: &Path,
        result: &Path,
    ) -> Result<()> {
        let named = (place_of(result), place_of(written));
        // A command may say twice what it writes: once is what counts.
        if self.results.contains(&named) {
            return Ok(());
        }
        if self.is_result(output) || self.is_result(written) || self.is_result(result) {
            return Err(another_result(written));
        }
        // The name the command was given for its result is no name for
        // the log, whatever the file is called that is written, and no
        // file the command reads. What the command merely looked at
        // under that name is no input (see `will_write`). The name of the
        // result, where it is another, is neither: nothing is written
        // under it.
        let given = place_of(output);
        if self.is_log(&given) {
            return Err(self.log_is_given(output));
        }
        if self
            .inputs
            .iter()
            .any(|input| input.declared && input.place == given)
        {
            return Err(also_an_input(output));
        }
        self.inputs.retain(|input| input.place != given);
        self.will_write(written)?;
        // The record is kept beside the first result.
        let first = self.record.is_none();
        let record = record_of(result);
        if first {
            self.keeps_record_at(&record)?;
        }
        self.lock_result(written)?;
        self.results.push(named);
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
    pub(super) fn keeps_record_at(&mut self, record: &Path) -> Result<()> {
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
    pub(super) fn differs_from(&self, recorded: &Recorded) -> Option<String> {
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
        if !self.is_command_of(recorded) {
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

    /// Whether the record is of this command with these settings. An
    /// argument that names a file of this run is the same where the
    /// record names that file otherwise: `./demux.tsv` and `demux.tsv`,
    /// or, for a result that is written compressed, `demux.tsv` and
    /// `demux.tsv.gz`. The record was written in this folder, so its
    /// names lead where they led then.
    pub(super) fn is_command_of(&self, recorded: &Recorded) -> bool {
        if recorded.command == self.command {
            return true;
        }
        let Some(theirs) = run_log::shell_words(&recorded.command) else {
            return false;
        };
        theirs.len() == self.words.len()
            && self
                .words
                .iter()
                .zip(&theirs)
                .all(|(ours, theirs)| ours == theirs || self.name_one_file(ours, theirs))
    }

    /// Whether the argument `ours` names a file this run reads or a
    /// result it writes, and `theirs` names that file as well. The value
    /// of an option is taken from `--option=value`.
    fn name_one_file<'a>(&self, ours: &'a str, theirs: &'a str) -> bool {
        let split = |word: &'a str| -> (&'a str, &'a str) {
            match word.split_once('=') {
                Some((option, value)) if option.starts_with('-') => (option, value),
                _ => ("", word),
            }
        };
        let ((option, ours), (their_option, theirs)) = (split(ours), split(theirs));
        if option != their_option {
            return false;
        }
        let [ours, theirs] = [ours, theirs].map(|name| place_of(Path::new(name)));
        let read = self
            .inputs
            .iter()
            .any(|input| input.declared && input.place == ours && input.place == theirs);
        read || self.results.iter().any(|(named, written)| {
            [named, written].contains(&&ours) && [named, written].contains(&&theirs)
        })
    }

    /// Note that the run begins to write the result `name`: a file it
    /// does not read and has not begun before.
    pub(super) fn creates(&mut self, name: &Path) -> Result<()> {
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
    pub(super) fn creates_beside(&mut self, name: &Path) -> Result<()> {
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
}
