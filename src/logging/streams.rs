//! The two standard streams.
//!
//! What a command prints as its result goes to standard output
//! ([`print()`], [`print_line`]); what the program tells the person running
//! it goes to standard error ([`say`]). Every write to either stream is
//! made here, so that one rule holds for a stream that nobody reads any
//! more, as after `immunediscover fasta diff a.fasta b.fasta | head -1`:
//!
//! - A message that cannot be delivered is dropped. The run goes on and
//!   writes its result files, and the log of the run has every message.
//! - A result that cannot be printed because its reader has gone ends
//!   the command quietly: [`print()`] returns [`Error::ReaderGone`], which
//!   is no failure of the run. Any other failure to print (a full disk
//!   behind `> file`) is an error like that of any other file.

use std::io::{ErrorKind, IsTerminal, Write};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::error::{Error, Result};

/// One of the two standard streams.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stream {
    /// Standard output: what a command prints as its result.
    Results,
    /// Standard error: what the program tells the person running it.
    Messages,
}

impl Stream {
    /// Whether a person is looking at the stream: it is a terminal, not
    /// a file or a pipe.
    pub fn is_terminal(self) -> bool {
        match self {
            Stream::Results => std::io::stdout().is_terminal(),
            Stream::Messages => std::io::stderr().is_terminal(),
        }
    }
}

/// Set when the reader of the messages has gone: nothing more is
/// written for it.
static MESSAGES_UNREAD: AtomicBool = AtomicBool::new(false);

/// Tell the person `text`, on a line of its own.
pub fn say(text: &str) {
    // One write for the whole line, so that lines of several threads do
    // not run into each other.
    say_part(&format!("{text}\n"));
}

/// Write `text` to standard error as it is, without ending the line: for
/// a line that is drawn again and again.
pub fn say_part(text: &str) {
    if MESSAGES_UNREAD.load(Ordering::Relaxed) {
        return;
    }
    let mut stream = std::io::stderr().lock();
    let written = stream
        .write_all(text.as_bytes())
        .and_then(|()| stream.flush());
    if written.is_err_and(|error| reader_gone(&error)) {
        MESSAGES_UNREAD.store(true, Ordering::Relaxed);
    }
}

/// Print `text` on standard output as it is.
pub fn print(text: &str) -> Result<()> {
    let mut stream = std::io::stdout().lock();
    stream
        .write_all(text.as_bytes())
        .and_then(|()| stream.flush())
        .map_err(unprinted)
}

/// Print `text` on standard output, on a line of its own.
pub fn print_line(text: &str) -> Result<()> {
    print(&format!("{text}\n"))
}

/// Whether a write failed because nobody reads the stream any more.
fn reader_gone(error: &std::io::Error) -> bool {
    error.kind() == ErrorKind::BrokenPipe
}

/// What a failed write to standard output means for the command.
fn unprinted(error: std::io::Error) -> Error {
    if reader_gone(&error) {
        Error::ReaderGone
    } else {
        Error::io("standard output", error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_reader_that_has_gone_is_no_failure_and_a_full_disk_is_one() {
        assert!(matches!(
            unprinted(std::io::Error::from(ErrorKind::BrokenPipe)),
            Error::ReaderGone
        ));
        let full = unprinted(std::io::Error::from(ErrorKind::StorageFull));
        assert_eq!(full.to_string(), "standard output: the disk is full");
        let other = unprinted(std::io::Error::other("the device is gone"));
        assert_eq!(other.to_string(), "standard output: the device is gone");
    }
}
