//! A lock: a file that says one process works on something, for as long
//! as the value lives.
//!
//! What holds the lock is the lock of the operating system on the open
//! file, not the file by itself. The system gives it to one process at a
//! time and takes it back when that process ends, on whichever way it
//! ends: a file left behind by a run that was killed is locked by nobody
//! and is taken over. Nothing has to be found out about another process,
//! which would fail for the runs of another user, of another container
//! and of another computer on a shared disk.
//!
//! The file holds the number of the process, for the message to a second
//! run that is refused. A file of that name that holds no process number
//! is no lock: it is left as it is, and the run is refused. The file is
//! removed when the value is dropped.
//!
//! On a file system that knows no locks the file itself is the lock: the
//! run that makes it holds it, and one that finds it is refused, also
//! when the run that made it was killed. The message says which file to
//! remove then.
//!
//! In a browser tab there is one run at a time: a lock that is found was
//! left behind, and is taken over.

use std::fs::{File, Metadata, OpenOptions, TryLockError};
use std::io::{self, ErrorKind, Read as _, Seek as _, SeekFrom, Write as _};
use std::path::{Path, PathBuf};

use crate::error::Error;

/// How often a lock is tried whose file is removed while it is taken.
/// Chosen: every try but the last means that another run ended in the
/// instant between opening the file and locking it.
const TRIES: usize = 20;

/// Exclusive use of something by this process, while the value lives.
#[derive(Debug)]
pub struct Lock {
    path: PathBuf,
    /// The open file the system holds locked for this process.
    _held: File,
}

/// Why a lock could not be taken.
#[derive(Debug)]
pub enum Refused {
    /// Another process holds it: its number, where the lock says it.
    Held(Option<u32>),
    /// The file of that name is no lock: it holds no process number.
    NoLock,
    /// The file could not be made or read.
    Failed(Error),
}

/// What a file under the name of a lock holds.
enum Holds {
    /// The number of a process.
    Process(u32),
    /// Nothing: a process that took the lock has not written its number
    /// yet, or was stopped before it did.
    Nothing,
    /// Something that no lock holds.
    Else,
}

fn what_it_holds(file: &mut File) -> io::Result<Holds> {
    /// More than the longest process number and a line end.
    const LOOKED_AT: u64 = 32;
    file.seek(SeekFrom::Start(0))?;
    let mut bytes = Vec::new();
    file.take(LOOKED_AT).read_to_end(&mut bytes)?;
    let text = String::from_utf8_lossy(&bytes);
    Ok(match text.trim() {
        "" if bytes.len() < LOOKED_AT as usize => Holds::Nothing,
        number => number.parse().map_or(Holds::Else, Holds::Process),
    })
}

/// What trying to lock an open file showed.
enum Tried {
    Locked,
    /// Another process holds it.
    Held,
    /// The file system knows no locks.
    Unknown,
}

fn try_lock(file: &File) -> Tried {
    // In a browser tab no other run can hold it, and nothing locks files.
    if !crate::platform::other_runs_possible() {
        return Tried::Locked;
    }
    match file.try_lock() {
        Ok(()) => Tried::Locked,
        Err(TryLockError::WouldBlock) => Tried::Held,
        Err(TryLockError::Error(_)) => Tried::Unknown,
    }
}

/// Whether the open file is still the one that lies under its name. A
/// run that ends removes its lock, and another may have made a new file
/// of the name since this one was opened.
fn lies_there(file: &File, path: &Path) -> bool {
    #[cfg(unix)]
    fn one_file(a: &Metadata, b: &Metadata) -> bool {
        use std::os::unix::fs::MetadataExt as _;
        a.dev() == b.dev() && a.ino() == b.ino()
    }
    // Elsewhere the system does not say which file is which, and a file
    // that is open is not replaced.
    #[cfg(not(unix))]
    fn one_file(_: &Metadata, _: &Metadata) -> bool {
        true
    }
    match (file.metadata(), std::fs::symlink_metadata(path)) {
        (Ok(open), Ok(there)) => one_file(&open, &there),
        _ => false,
    }
}

/// The file of a lock, opened.
struct Opened {
    file: File,
    /// Whether this run made it.
    made: bool,
    /// Whether it can be written to: not the lock of another user.
    writable: bool,
}

/// Open the file at `path`, and make it when there is none. `None` when
/// it was removed between two looks.
fn opened(path: &Path) -> io::Result<Option<Opened>> {
    let mut options = OpenOptions::new();
    options.read(true).write(true);
    match options.clone().create_new(true).open(path) {
        Ok(file) => {
            return Ok(Some(Opened {
                file,
                made: true,
                writable: true,
            }))
        }
        Err(e) if e.kind() == ErrorKind::AlreadyExists => {}
        Err(e) => return Err(e),
    }
    let (found, writable) = match options.open(path) {
        Err(e) if e.kind() == ErrorKind::PermissionDenied => (File::open(path), false),
        found => (found, true),
    };
    match found {
        Ok(file) => Ok(Some(Opened {
            file,
            made: false,
            writable,
        })),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

impl Lock {
    /// Take the lock `path`.
    pub fn take(path: &Path) -> std::result::Result<Lock, Refused> {
        let failed = |e: io::Error| Refused::Failed(Error::io(path, e));
        for _ in 0..TRIES {
            if std::fs::symlink_metadata(path).is_ok_and(|found| !found.is_file()) {
                return Err(Refused::NoLock);
            }
            let Some(mut lock) = opened(path).map_err(failed)? else {
                continue;
            };
            let tried = try_lock(&lock.file);
            let holds = what_it_holds(&mut lock.file).map_err(failed)?;
            let owner = match holds {
                Holds::Process(owner) => Some(owner),
                Holds::Nothing => None,
                Holds::Else => return Err(Refused::NoLock),
            };
            match tried {
                Tried::Held => return Err(Refused::Held(owner)),
                Tried::Unknown if !lock.made => return Err(Refused::Held(owner)),
                Tried::Locked | Tried::Unknown => {}
            }
            // From here on no other run changes what lies under the name,
            // if this is still the file that does.
            if !lies_there(&lock.file, path) {
                continue;
            }
            if !lock.writable {
                // Left behind by a run of another user, and locked by this
                // one now: it makes room for a file of this run.
                std::fs::remove_file(path).map_err(failed)?;
                continue;
            }
            // The value is made first, so that a file whose number cannot
            // be written is removed.
            let mut lock = Lock {
                path: path.to_path_buf(),
                _held: lock.file,
            };
            lock.write_number().map_err(failed)?;
            return Ok(lock);
        }
        Err(Refused::Failed(Error::invalid(format!(
            "{}: the lock could not be taken, because other runs took and left it all the time",
            path.display()
        ))))
    }

    fn write_number(&mut self) -> io::Result<()> {
        let file = &mut self._held;
        file.set_len(0)?;
        file.seek(SeekFrom::Start(0))?;
        write!(file, "{}", crate::platform::process_id())?;
        file.flush()
    }

    /// Where the lock lies.
    pub fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for Lock {
    fn drop(&mut self) {
        // Removed while it is still locked: no other run can have taken
        // it, so what is removed is the lock of this run. The system
        // unlocks the file when it is closed.
        let _ = std::fs::remove_file(&self.path);
    }
}

/// ` (process N)`, or nothing for a process whose number is not known.
pub fn process_named(owner: Option<u32>) -> String {
    owner.map_or_else(String::new, |owner| format!(" (process {owner})"))
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use super::*;

    fn number_in(path: &Path) -> String {
        std::fs::read_to_string(path).unwrap()
    }

    #[test]
    fn a_lock_is_held_by_one_process_at_a_time() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.lock");
        let own = crate::platform::process_id();
        let lock = Lock::take(&path).unwrap();
        assert_eq!(number_in(&path), own.to_string());
        match Lock::take(&path) {
            Err(Refused::Held(owner)) => assert_eq!(owner, Some(own)),
            other => panic!("{other:?}"),
        }
        // The one that was refused left the lock as it was.
        assert_eq!(number_in(&path), own.to_string());
        drop(lock);
        assert!(!path.exists());
        drop(Lock::take(&path).unwrap());
        assert!(!path.exists());
    }

    /// What is left of a run that was killed is locked by nobody, also
    /// when a process has its number again (in a container every run may
    /// be process 1).
    #[test]
    fn a_lock_left_behind_is_taken_over_whatever_number_it_holds() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.lock");
        let own = crate::platform::process_id().to_string();
        for left in ["4294967294", "1", own.as_str(), ""] {
            std::fs::write(&path, left).unwrap();
            let lock = Lock::take(&path).unwrap();
            assert_eq!(number_in(&path), own, "{left}");
            drop(lock);
            assert!(!path.exists());
        }
    }

    #[test]
    fn a_file_that_holds_no_process_number_is_no_lock() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.lock");
        let blanks = " ".repeat(100);
        for content in ["my notes\n", "12 apples", blanks.as_str()] {
            std::fs::write(&path, content).unwrap();
            assert!(matches!(Lock::take(&path), Err(Refused::NoLock)));
            assert_eq!(number_in(&path), content);
        }
        std::fs::remove_file(&path).unwrap();
        std::fs::create_dir(&path).unwrap();
        assert!(matches!(Lock::take(&path), Err(Refused::NoLock)));
        assert!(path.is_dir());
    }

    /// Many runs that find the lock of a killed run at the same moment:
    /// one of them at a time holds it. (Two could each take the other's
    /// lock for the old one, remove it, and hold one of their own.)
    #[test]
    fn many_that_find_a_lock_left_behind_never_hold_it_together() {
        const RUNS: usize = 8;
        const ROUNDS: usize = 60;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.lock");
        let holding = AtomicUsize::new(0);
        let taken = AtomicUsize::new(0);
        for _ in 0..ROUNDS {
            std::fs::write(&path, "4294967294").unwrap();
            let start = std::sync::Barrier::new(RUNS);
            std::thread::scope(|scope| {
                for _ in 0..RUNS {
                    scope.spawn(|| {
                        start.wait();
                        match Lock::take(&path) {
                            Ok(lock) => {
                                assert_eq!(holding.fetch_add(1, Ordering::SeqCst), 0);
                                assert!(lies_there(&lock._held, &path));
                                std::thread::yield_now();
                                taken.fetch_add(1, Ordering::SeqCst);
                                holding.fetch_sub(1, Ordering::SeqCst);
                            }
                            Err(Refused::Held(_)) => {}
                            Err(other) => panic!("{other:?}"),
                        }
                    });
                }
            });
            assert!(!path.exists());
        }
        // In every round the first to come held it.
        assert!(taken.load(Ordering::SeqCst) >= ROUNDS);
    }
}
