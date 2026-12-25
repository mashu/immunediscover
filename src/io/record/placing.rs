//! How a run ends: its results take their names as one, what they
//! supersede is removed, and the record is written ([`super`]).

use std::collections::BTreeMap;
use std::path::Path;

use super::names::{place_of, text_of};
use super::table::{compared, is_no_record, md5_of, no_record, Checked, Now, Recorded, LAYOUT};
use super::{Finished, Run, Stamp, STANDARD_INPUT};
use crate::error::{Error, Result};
use crate::{info, warn};

/// The names as a list in a sentence.
fn listed(names: &[String]) -> String {
    names.join(", ")
}

impl Run {
    /// The run has ended well: put its results in place and write its
    /// record (the four steps at the head of [`super`]).
    pub(super) fn put_in_place(mut self) -> Result<()> {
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
    pub(super) fn announce_placing(&self, record: &Path, recorded: &Recorded) {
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

    /// Whether the file at `place` is one this run read or wrote.
    fn uses(&self, place: &Path, placed: &[Finished]) -> bool {
        placed.iter().any(|placed| place_of(&placed.path) == place)
            || self.inputs.iter().any(|input| input.place == place)
            || self.is_log(place)
            || self.is_record(place)
            || self.is_lock(place)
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
    pub(super) fn read_by_the_run(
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

    /// The run has stopped: remove the results it had finished. They are
    /// files this run created under names ending in `.part`; nothing
    /// else is removed.
    pub(super) fn give_up(self) {
        for finished in &self.finished {
            let _ = std::fs::remove_file(&finished.part);
        }
        // A folder that holds anything is not removed.
        for folder in &self.folders {
            let _ = std::fs::remove_dir(folder);
        }
    }
}
