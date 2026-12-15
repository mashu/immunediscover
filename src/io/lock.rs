//! A lock: a file that says one process works on something, for as long
//! as the value lives.
//!
//! The file holds the number of the process. A second process that finds
//! it is refused with a message that names the first; a lock whose
//! process is gone (it was killed) is recognised and replaced. A file of
//! that name that holds no process number is no lock: it is left as it
//! is, and the run is refused. The lock is removed when the value is
//! dropped, on every way a run ends but a killed process.
//!
//! In a browser tab there is one run at a time: a lock that is found was
//! left behind, and is replaced.

use std::io::Write as _;
use std::path::{Path, PathBuf};

use crate::error::Error;

/// Exclusive use of something by this process, while the value lives.
#[derive(Debug)]
pub struct Lock {
    path: PathBuf,
}

/// Why a lock could not be taken.
#[derive(Debug)]
pub enum Refused {
    /// Another process holds it: its number, where the lock says it.
    Held(u32),
    /// The file of that name is no lock: it holds no process number.
    NoLock,
    /// The file could not be made or read.
    Failed(Error),
}

impl Lock {
    /// Take the lock `path`.
    pub fn take(path: &Path) -> std::result::Result<Lock, Refused> {
        for _ in 0..2 {
            let created = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path);
            match created {
                Ok(mut file) => {
                    let lock = Lock {
                        path: path.to_path_buf(),
                    };
                    write!(file, "{}", crate::platform::process_id())
                        .map_err(|e| Refused::Failed(Error::io(path, e)))?;
                    return Ok(lock);
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    if !std::fs::symlink_metadata(path).is_ok_and(|found| found.is_file()) {
                        return Err(Refused::NoLock);
                    }
                    let held = match std::fs::read_to_string(path) {
                        Ok(text) => text,
                        Err(e) => return Err(Refused::Failed(Error::io(path, e))),
                    };
                    // A process that is writing its number has not got
                    // that far: an empty lock is a lock.
                    let owner = match held.trim() {
                        "" => None,
                        number => match number.parse::<u32>() {
                            Ok(owner) => Some(owner),
                            Err(_) => return Err(Refused::NoLock),
                        },
                    };
                    match owner {
                        Some(owner) if !process_is_running(owner) => {
                            // Left behind by a run that did not end normally.
                            let _ = std::fs::remove_file(path);
                        }
                        Some(owner) => return Err(Refused::Held(owner)),
                        None if !crate::platform::other_runs_possible() => {
                            let _ = std::fs::remove_file(path);
                        }
                        None => return Err(Refused::Held(0)),
                    }
                }
                Err(e) => return Err(Refused::Failed(Error::io(path, e))),
            }
        }
        Err(Refused::Failed(Error::invalid(format!(
            "{}: the lock could not be taken",
            path.display()
        ))))
    }

    /// Where the lock lies.
    pub fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for Lock {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// `(process N)`, or nothing for a process whose number is not known.
pub fn process_named(owner: u32) -> String {
    if owner == 0 {
        String::new()
    } else {
        format!(" (process {owner})")
    }
}

/// Whether a process with this number exists. Where that cannot be found
/// out, it is taken to exist.
fn process_is_running(pid: u32) -> bool {
    // In a browser tab there is one run at a time: a lock that is found
    // was left behind.
    if !crate::platform::other_runs_possible() {
        return false;
    }
    if pid == crate::platform::process_id() {
        return true;
    }
    if cfg!(unix) {
        return std::process::Command::new("kill")
            .args(["-0", &pid.to_string()])
            .stderr(std::process::Stdio::null())
            .status()
            .map_or(true, |status| status.success());
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lock_is_held_by_one_process_at_a_time() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.lock");
        let lock = Lock::take(&path).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            crate::platform::process_id().to_string()
        );
        match Lock::take(&path) {
            Err(Refused::Held(owner)) => assert_eq!(owner, crate::platform::process_id()),
            other => panic!("{other:?}"),
        }
        drop(lock);
        assert!(!path.exists());
        // A lock left by a process that no longer exists is replaced.
        std::fs::write(&path, "4294967294").unwrap();
        let lock = Lock::take(&path).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            crate::platform::process_id().to_string()
        );
        drop(lock);
        // A file of the name that holds no process number is no lock: it
        // stays as it is.
        std::fs::write(&path, "my notes\n").unwrap();
        assert!(matches!(Lock::take(&path), Err(Refused::NoLock)));
        assert_eq!(std::fs::read_to_string(&path).unwrap(), "my notes\n");
        std::fs::remove_file(&path).unwrap();
        std::fs::create_dir(&path).unwrap();
        assert!(matches!(Lock::take(&path), Err(Refused::NoLock)));
        assert!(path.is_dir());
    }
}
