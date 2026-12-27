//! The record as a table: how it is laid out, written and read, and
//! whether a file is still the one a record lists.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};

use super::names::{folder_of, record_of, same_file, ENDING};
use crate::error::{Error, Result};
use crate::io::compress::part_path;

/// The columns of a record.
pub const COLUMNS: [&str; 4] = ["what", "value", "md5", "bytes"];

/// The first line of a record: a file at the name of a record that
/// begins with another line is no record of this program.
const HEADER: &str = "what\tvalue\tmd5\tbytes";

/// How a record is laid out. A record says so in its first row; one
/// without that row was written by version 0.12.0 or earlier.
pub(super) const LAYOUT: &str = "2";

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

/// Whether something lies at the name of the record `path` that is no
/// record of this program: a file of the user's that begins otherwise
/// than a record, a folder, a link that leads nowhere. Records of every
/// version begin with [`HEADER`]; an empty file is a record that was cut
/// off before its first line.
pub(super) fn is_no_record(path: &Path) -> bool {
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
pub(super) fn no_record(record: &Path) -> Error {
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
pub(super) type Checked = (String, u64);

/// What a record says: how it is laid out, the program, the folder of
/// the run as seen from the record, the command, and the checksum and
/// size of every file read and written, by its name. What was read and
/// could not be read a second time (standard input) has neither.
#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct Recorded {
    pub(super) layout: String,
    pub(super) program: String,
    pub(super) folder: String,
    pub(super) command: String,
    /// Whether the run was still putting its files in place: what the
    /// record lists as written is then what two runs wrote.
    pub(super) placing: bool,
    pub(super) read: BTreeMap<String, Option<Checked>>,
    pub(super) wrote: BTreeMap<String, Checked>,
}

/// The row of a record whose run was still putting its files in place:
/// no version before 0.14.0 knows it, and those read such a record as
/// none.
const PLACING: &str = "placing";

/// `text` as one cell of a record: a tab, an end of a line and a
/// backslash are written as a backslash and a letter (or a second
/// backslash), so that a pattern or a file name that holds one stays one
/// cell. [`from_cell`] undoes it.
fn as_cell(text: &str) -> String {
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

/// The text that a cell of a record stands for ([`as_cell`]). A
/// backslash before another letter stands for itself: versions before
/// 0.15.0 wrote it as it is.
fn from_cell(cell: &str) -> String {
    let mut text = String::with_capacity(cell.len());
    let mut letters = cell.chars();
    while let Some(letter) = letters.next() {
        if letter != '\\' {
            text.push(letter);
            continue;
        }
        match letters.next() {
            Some('t') => text.push('\t'),
            Some('n') => text.push('\n'),
            Some('r') => text.push('\r'),
            Some('\\') | None => text.push('\\'),
            Some(other) => {
                text.push('\\');
                text.push(other);
            }
        }
    }
    text
}

impl Recorded {
    fn text(&self) -> String {
        let mut lines = vec![
            COLUMNS.join("\t"),
            format!("layout\t{}\t\t", self.layout),
            format!("program\t{}\t\t", self.program),
            format!("folder\t{}\t\t", as_cell(&self.folder)),
            format!("command\t{}\t\t", as_cell(&self.command)),
        ];
        if self.placing {
            lines.push(format!("{PLACING}\t\t\t"));
        }
        for (name, entry) in &self.read {
            let name = as_cell(name);
            lines.push(match entry {
                Some((md5, bytes)) => format!("read\t{name}\t{md5}\t{bytes}"),
                None => format!("read\t{name}\t\t"),
            });
        }
        for (name, (md5, bytes)) in &self.wrote {
            let name = as_cell(name);
            lines.push(format!("wrote\t{name}\t{md5}\t{bytes}"));
        }
        lines.join("\n") + "\n"
    }

    /// Write the record to `path`, over the one that lies there: in one
    /// step, so that no part of a record is ever taken for a whole one.
    pub(super) fn write(&self, path: &Path) -> std::io::Result<()> {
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
pub(super) fn read_record(path: &Path) -> Option<Recorded> {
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
        let value = from_cell(value);
        match what {
            "layout" => recorded.layout = value,
            "program" => recorded.program = value,
            "folder" => recorded.folder = value,
            "command" => recorded.command = value,
            PLACING => recorded.placing = true,
            "read" if md5.is_empty() && bytes.is_empty() => {
                recorded.read.insert(value, None);
            }
            "read" => {
                let entry = (md5.to_string(), bytes.parse().ok()?);
                recorded.read.insert(value, Some(entry));
            }
            "wrote" => {
                let entry = (md5.to_string(), bytes.parse().ok()?);
                recorded.wrote.insert(value, entry);
            }
            _ => return None,
        }
    }
    Some(recorded)
}

/// What became of a file a record lists.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Now {
    /// It is the bytes the record has for it.
    Same,
    Changed,
    Gone,
}

pub(super) fn compared(name: impl AsRef<Path>, (md5, bytes): &Checked) -> Now {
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

#[cfg(test)]
mod tests {
    use super::super::tests::files;
    use super::super::STANDARD_INPUT;
    use super::*;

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

    /// A tab in a pattern of the command line broke the record into a
    /// cell too many: it was taken for no record, and the files of the
    /// run for files of the user.
    #[test]
    fn a_tab_in_a_pattern_or_a_file_name_is_read_back() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.fasta.run.tsv");
        let recorded = Recorded {
            layout: LAYOUT.to_string(),
            command: "fasta merge '\tNovel' 'a\\tb' 'C:\\dir\\' 'two\r\nlines'".to_string(),
            folder: "a\tb".to_string(),
            read: BTreeMap::from([("a\tb.fasta".to_string(), Some(("abc".to_string(), 3)))]),
            wrote: BTreeMap::from([("o\\n.fasta".to_string(), ("def".to_string(), 9))]),
            ..Recorded::default()
        };
        recorded.write(&path).unwrap();
        assert_eq!(read_record(&path), Some(recorded));
        for text in ["", "\\", "\\\\t", "\t\\", "a\\\tb"] {
            assert_eq!(from_cell(&as_cell(text)), text);
        }
        // As versions before 0.15.0 wrote it.
        assert_eq!(from_cell(r"IGHV\d+\*0"), r"IGHV\d+\*0");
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
        std::fs::write(&path, "donor\tcount\nD1\t5\n").unwrap();
        assert_eq!(read_record(&path), None);
        assert_eq!(read_record(&dir.path().join("none.run.tsv")), None);
    }
}
