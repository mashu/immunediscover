//! What a step of the run has to say about what it made.
//!
//! A step that takes long stores what it made, and a later run on the
//! same reads and alleles takes it from there. What the step had to say
//! belongs to what it made: it is stored with it and said again by every
//! run that uses it. What a run says does then not depend on whether a
//! step was done or taken from an earlier run.

use std::path::Path;

use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::tsv::{read_work_table, write_work_table, ReadOptions, WriteOptions};
use crate::{info, warn};

/// One message of a step.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Note {
    /// A warning: the person should know. Otherwise a line of the account
    /// of the run.
    pub warning: bool,
    pub text: String,
}

impl Note {
    pub fn info(text: impl Into<String>) -> Self {
        Note {
            warning: false,
            text: text.into(),
        }
    }

    pub fn warning(text: impl Into<String>) -> Self {
        Note {
            warning: true,
            text: text.into(),
        }
    }
}

/// Say the notes, in their order.
pub fn say(notes: &[Note]) {
    for note in notes {
        if note.warning {
            warn!("{}", note.text);
        } else {
            info!("{}", note.text);
        }
    }
}

/// The words that stand for the two kinds of note in the stored table.
const WARNING: &str = "warning";
const INFO: &str = "info";

/// Store the notes: a table with one row per note.
pub fn write_notes(path: &Path, notes: &[Note]) -> Result<()> {
    let kind = |note: &Note| if note.warning { WARNING } else { INFO };
    let table = Frame::from_columns([
        ("kind", Column::from_strings(notes.iter().map(kind))),
        // The text is stored between two marks, so that a note that was
        // cut off is known, with what a cell cannot hold written out
        // ([`escaped`]).
        (
            "text",
            Column::from_strings(
                notes
                    .iter()
                    .map(|note| format!("[{}]", escaped(&note.text))),
            ),
        ),
    ])?;
    write_work_table(path, &table, WriteOptions::tsv())
}

/// The text of a note as a cell of a table can hold it: a cell holds no
/// tab and no line end, so these are written as `\t`, `\n` and `\r`,
/// and the backslash itself as two.
fn escaped(text: &str) -> String {
    let mut cell = String::with_capacity(text.len());
    for letter in text.chars() {
        match letter {
            '\\' => cell.push_str("\\\\"),
            '\t' => cell.push_str("\\t"),
            '\n' => cell.push_str("\\n"),
            '\r' => cell.push_str("\\r"),
            other => cell.push(other),
        }
    }
    cell
}

/// The text of a note from its cell ([`escaped`]); `None` when the cell
/// holds a backslash that stands for nothing.
fn unescaped(cell: &str) -> Option<String> {
    let mut text = String::with_capacity(cell.len());
    let mut letters = cell.chars();
    while let Some(letter) = letters.next() {
        if letter != '\\' {
            text.push(letter);
            continue;
        }
        text.push(match letters.next()? {
            '\\' => '\\',
            't' => '\t',
            'n' => '\n',
            'r' => '\r',
            _ => return None,
        });
    }
    Some(text)
}

/// Read the notes a run stored.
pub fn read_notes(path: &Path) -> Result<Vec<Note>> {
    let options = ReadOptions::tsv().text_column("kind").text_column("text");
    let table = read_work_table(path, &options)?;
    let unreadable = |what: String| {
        Error::parse(
            path,
            format!("{what}. Run again with --ignore-cache to write the file anew"),
        )
    };
    let mut notes = Vec::with_capacity(table.nrows());
    for row in 0..table.nrows() {
        let kind = table.value(row, "kind")?.text();
        let warning = match kind.as_str() {
            WARNING => true,
            INFO => false,
            other => {
                return Err(unreadable(format!(
                    "the stored messages of the flanks name a kind that is not known: '{other}'"
                )))
            }
        };
        let cell = table.value(row, "text")?.text();
        let text = cell
            .strip_prefix('[')
            .and_then(|rest| rest.strip_suffix(']'))
            .and_then(unescaped)
            .ok_or_else(|| {
                unreadable(format!(
                    "message {} of the stored messages of the flanks is not complete",
                    row + 1
                ))
            })?;
        notes.push(Note { warning, text });
    }
    Ok(notes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn notes_are_read_as_they_were_written() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("db.flanks.said.tsv");
        let notes = vec![
            Note::info("Flanks: 2 of 4 alleles are in the reads unchanged"),
            Note::info("  1 further version of the flanks is searched as well (other bases)"),
            Note::warning(
                "Reads hold 1 allele unchanged: A*01 (30 reads). \"Quoted\", with a tab\tinside,\na line end, a backslash \\ and \\t as text",
            ),
            Note::info(""),
        ];
        write_notes(&path, &notes).unwrap();
        assert_eq!(read_notes(&path).unwrap(), notes);
        // A step that had nothing to say.
        write_notes(&path, &[]).unwrap();
        assert_eq!(read_notes(&path).unwrap(), []);
    }

    #[test]
    fn a_stored_note_that_was_cut_off_is_not_said() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("db.flanks.said.tsv");
        std::fs::write(&path, "kind\ttext\ninfo\t[Flanks: 2 of 4\n").unwrap();
        let message = read_notes(&path).unwrap_err().to_string();
        assert!(
            message.contains("message 1 of the stored messages of the flanks is not complete. Run again with --ignore-cache to write the file anew"),
            "{message}"
        );
        std::fs::write(&path, "kind\ttext\nloud\t[Flanks]\n").unwrap();
        let message = read_notes(&path).unwrap_err().to_string();
        assert!(
            message.contains("a kind that is not known: 'loud'"),
            "{message}"
        );
    }
}
