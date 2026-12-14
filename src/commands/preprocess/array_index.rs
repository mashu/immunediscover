//! The array index: a further index that the reads of some libraries
//! carry before the forward index of their well.
//!
//! Such a read starts with 2 bases, then the array index, then 24 bases,
//! then the forward index of the sheet. The array index is given with
//! `--forward-array-index`, or found out from a sample of the reads.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use super::pattern::Index;
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::info;
use crate::io::fastq::{FastqReader, FastqRecord};
use crate::io::index_sheet::{SheetRow, INDEX_LETTERS};
use crate::io::inputs;
use crate::io::reads::for_each_read;
use crate::io::tsv::write_tsv;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;

/// Dual-index layout: 2 bp + ARRAY + 24 bp + well forward_index.
const ARRAY_PREFIX_LEN: usize = 2;
const ARRAY_SPACER_LEN: usize = 24;
/// How many reads to look at when inferring the array index.
const ARRAY_SAMPLE_LIMIT: usize = 100_000;
/// Shortest ARRAY sequence kept when counting candidates.
const MIN_ARRAY_LEN: usize = 4;
/// How many of the most common array indices to show.
const ARRAY_TOP_K: usize = 5;

/// Where the forward index of a well must stand in `read`: at its start
/// without an array index; with one, behind 2 bases, the array index and
/// 24 bases. `None` when the read does not carry the array index.
pub fn forward_index_start(read: &[u8], array_index: Option<&Index>) -> Option<usize> {
    match array_index {
        None => Some(0),
        Some(array) => array
            .stands_at(read, ARRAY_PREFIX_LEN)
            .then_some(ARRAY_PREFIX_LEN + array.len() + ARRAY_SPACER_LEN),
    }
}

/// The array index of a read that ends with `reverse` and follows the
/// dual-index layout before `forward`: the shortest text that can stand
/// between the first 2 bases and the 24 bases before the forward index.
/// `None` when the read does not follow the layout, when what stands
/// there is shorter than an array index, or holds something that is no
/// base.
fn array_index_of<'a>(read: &'a [u8], forward: &Index, reverse: &Index) -> Option<&'a [u8]> {
    if !reverse.ends(read) {
        return None;
    }
    let length = (1..read.len())
        .find(|length| forward.stands_at(read, ARRAY_PREFIX_LEN + length + ARRAY_SPACER_LEN))?;
    let found = &read[ARRAY_PREFIX_LEN..ARRAY_PREFIX_LEN + length];
    let bases = found
        .iter()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'));
    (length >= MIN_ARRAY_LEN && bases).then_some(found)
}

/// What a sample of the reads shows about an array index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Detected {
    /// The array index to use; empty when the reads have none.
    pub index: String,
    /// Reads of the sample that start with the forward index of a well
    /// and end with its reverse index: the layout without an array index.
    pub without: usize,
    /// The array indices found in the layout with one, most reads first.
    pub found: Vec<(String, usize)>,
    pub sampled: usize,
}

/// Find out from the reads whether the plate has an array index, and
/// which. A sample of the reads is held against the index sheet in both
/// layouts: with the forward index of a well at the very start, and with
/// 2 bases, an array index and 24 bases before it. The layout most reads
/// have decides; in the layout with an array index the most common one
/// is used. What was found is shown.
pub fn detect(fastq: &Path, wells: &[(Index, Index)], indices: &Path) -> Result<Detected> {
    if wells.is_empty() {
        return Err(Error::invalid(format!(
            "Could not auto-detect a forward array index: {} has no well with both indices filled",
            indices.display()
        )));
    }

    let mut counts: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut without = 0usize;
    let mut sampled = 0usize;
    let mut note = |sequence: &[u8]| {
        if wells
            .iter()
            .any(|(forward, reverse)| forward.starts(sequence) && reverse.ends(sequence))
        {
            without += 1;
            return;
        }
        for (forward, reverse) in wells {
            if let Some(candidate) = array_index_of(sequence, forward, reverse) {
                match counts.get_mut(candidate) {
                    Some(count) => *count += 1,
                    None => {
                        counts.insert(candidate.to_vec(), 1);
                    }
                }
            }
        }
    };

    if inputs::is_fasta(fastq) {
        for_each_read(fastq, |record| {
            if sampled >= ARRAY_SAMPLE_LIMIT {
                return Ok(());
            }
            sampled += 1;
            note(record.sequence.as_bytes());
            Ok(())
        })?;
    } else {
        let mut reader = FastqReader::open(fastq)?;
        let mut record = FastqRecord::default();
        while sampled < ARRAY_SAMPLE_LIMIT && reader.read_into(&mut record)? {
            sampled += 1;
            // As the reads are read when they are given to their wells.
            record.sequence.make_ascii_uppercase();
            note(record.sequence.as_bytes());
        }
    }

    if counts.is_empty() && without == 0 {
        return Err(Error::invalid(format!(
            "Could not find out whether the reads of {} have an array index: none of the first {} reads fits the index sheet, with or without one. With an array index a read starts with {ARRAY_PREFIX_LEN} bases, the array index, {ARRAY_SPACER_LEN} bases and the forward index of a well, and ends with the reverse index of that well; without one it starts with the forward index. Check the index sheet, or give --forward-array-index with the sequence of the array index",
            fastq.display(),
            with_thousands(sampled)
        )));
    }

    let mut ranked: Vec<(String, usize)> = counts
        .into_iter()
        .map(|(index, reads)| (String::from_utf8_lossy(&index).into_owned(), reads))
        .collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let matched: usize = ranked.iter().map(|(_, n)| n).sum();
    let nshow = ranked.len().min(ARRAY_TOP_K);
    info!(
        "Sampled {} reads (limit {}): {} start with the forward index of a well (no array index), {} have an array index before it ({} different ones)",
        with_thousands(sampled),
        with_thousands(ARRAY_SAMPLE_LIMIT),
        with_thousands(without),
        with_thousands(matched),
        ranked.len()
    );
    if nshow > 0 {
        let bars: Vec<Bar> = ranked[..nshow]
            .iter()
            .enumerate()
            .map(|(i, (seq, n))| {
                let pct = if matched == 0 {
                    0.0
                } else {
                    100.0 * *n as f64 / matched as f64
                };
                info!(
                    "  {}. {seq}  {} reads ({pct:.1} %)",
                    i + 1,
                    with_thousands(*n)
                );
                Bar::new(format!("{}. {seq}", i + 1), *n)
            })
            .collect();
        Bars::new(
            format!("Array index counts (top {nshow} of {})", ranked.len()),
            bars,
        )
        .show();
    }
    // The layout most reads have decides.
    let index = match ranked.first() {
        Some((best, _)) if matched > without => {
            info!("Using most common forward array index: {best}");
            best.clone()
        }
        _ => {
            info!("The reads have no array index: the forward index of the well stands at their start");
            String::new()
        }
    };
    Ok(Detected {
        index,
        without,
        found: ranked,
        sampled,
    })
}

/// `<output>.array-indices.tsv`: what the detection found.
pub fn array_indices_path(output: &Path) -> PathBuf {
    let mut path = output.as_os_str().to_os_string();
    path.push(".array-indices.tsv");
    PathBuf::from(path)
}

/// The table of what was detected: every array index found in the sample
/// with its reads and its share of the reads that fit the sheet, the
/// reads without an array index as `none`, and which of them is used.
fn detected_table(detected: &Detected) -> Result<Frame> {
    let mut rows: Vec<(String, usize)> = detected.found.clone();
    rows.push(("none".to_string(), detected.without));
    rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let all: usize = rows.iter().map(|(_, reads)| reads).sum();
    let used = if detected.index.is_empty() {
        "none"
    } else {
        detected.index.as_str()
    };
    Frame::from_columns([
        (
            "array_index",
            Column::from_strings(rows.iter().map(|(index, _)| index.as_str())),
        ),
        (
            "reads",
            Column::from_ints(rows.iter().map(|(_, reads)| *reads as i64)),
        ),
        (
            "share",
            Column::from_floats(
                rows.iter()
                    .map(|(_, reads)| round_digits(*reads as f64 / all.max(1) as f64, 4)),
            ),
        ),
        (
            "used",
            Column::from_strings(
                rows.iter()
                    .map(|(index, _)| if index == used { "yes" } else { "no" }),
            ),
        ),
    ])
}

/// The name of a file of reads as it is written in messages and tables:
/// without its folder.
pub fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// What `--forward-array-index` asks for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Requested {
    /// No array index: the forward index of the well stands at the start
    /// of the read.
    None,
    /// Find out from the reads of each file.
    Auto,
    /// This array index in every file.
    Given(Index),
}

impl Requested {
    /// The value of the option as it was typed: empty for no array
    /// index, `auto`, or the sequence of the array index, which is bases
    /// like the indices of the sheet.
    pub fn of(value: &str) -> Result<Self> {
        if value.is_empty() {
            return Ok(Requested::None);
        }
        if value.eq_ignore_ascii_case("auto") {
            return Ok(Requested::Auto);
        }
        Index::new(value).map(Requested::Given).map_err(|other| {
            Error::invalid(format!(
                "--forward-array-index: '{value}' is no array index, because '{other}' is no base. Give the sequence of the array index, `auto` to find it out from the reads, or leave the option out. {INDEX_LETTERS}"
            ))
        })
    }
}

/// The array index of every file of reads; `None` for a file whose reads
/// have none. With [`Requested::Auto`] it is found out from the reads of
/// each file (two libraries of one plate can carry different ones), and
/// what was found is written beside the output, with a column `file` in
/// front when there are several files. A table of an earlier run is
/// removed in any case: it would not describe this run.
pub fn resolve(
    requested: &Requested,
    files: &[&Path],
    sheet: &[SheetRow],
    indices: &Path,
    output: &Path,
) -> Result<Vec<Option<Index>>> {
    let found = array_indices_path(output);
    if found.is_file() {
        std::fs::remove_file(&found).map_err(|e| Error::io(&found, e))?;
    }
    match requested {
        Requested::None => return Ok(vec![None; files.len()]),
        Requested::Given(index) => return Ok(vec![Some(index.clone()); files.len()]),
        Requested::Auto => {}
    }
    let wells = wells_of(sheet);
    let mut indices_of_files = Vec::new();
    let mut tables = Vec::new();
    for file in files {
        if files.len() > 1 {
            info!("Array index of {}:", file_name(file));
        }
        let detected = detect(file, &wells, indices)?;
        let mut rows = detected_table(&detected)?;
        if files.len() > 1 {
            let names = Column::from_strings(vec![file_name(file); rows.nrows()]);
            let mut with_file = Frame::from_columns([("file", names)])?;
            for (name, column) in rows.into_columns() {
                with_file.push_column(name, column)?;
            }
            rows = with_file;
        }
        tables.push(rows);
        // What was found is plain bases, read from the reads.
        indices_of_files.push(
            (!detected.index.is_empty())
                .then(|| Index::new(&detected.index).ok())
                .flatten(),
        );
    }
    write_tsv(&found, &Frame::vcat(tables)?)?;
    Ok(indices_of_files)
}

/// The two indices of every well of the sheet that is used.
pub fn wells_of(sheet: &[SheetRow]) -> Vec<(Index, Index)> {
    sheet
        .iter()
        .filter(|row| row.is_used())
        .filter_map(|row| {
            Some((
                Index::new(&row.forward_index).ok()?,
                Index::new(&row.reverse_index).ok()?,
            ))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(text: &str) -> Index {
        Index::new(text).unwrap()
    }

    #[test]
    fn the_forward_index_stands_at_the_start_or_behind_the_array_index() {
        assert_eq!(forward_index_start(b"ACGT", None), Some(0));
        let array = index("GGATCC");
        let spacer = "T".repeat(ARRAY_SPACER_LEN);
        let read = format!("AAGGATCC{spacer}ACGT");
        assert_eq!(forward_index_start(read.as_bytes(), Some(&array)), Some(32));
        // Another array index, or the same one at another place: not this layout.
        let other = format!("AAGGATCA{spacer}ACGT");
        assert_eq!(forward_index_start(other.as_bytes(), Some(&array)), None);
        let shifted = format!("AGGATCC{spacer}ACGT");
        assert_eq!(forward_index_start(shifted.as_bytes(), Some(&array)), None);
    }

    #[test]
    fn the_array_index_is_read_from_a_read_of_the_layout() {
        let (forward, reverse) = (index("ACGTAC"), index("TTGGCC"));
        let spacer = "C".repeat(ARRAY_SPACER_LEN);
        let read = format!("AAGGATCC{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(
            array_index_of(read.as_bytes(), &forward, &reverse),
            Some(&b"GGATCC"[..])
        );
        // Without the reverse index at its end the read tells nothing.
        let open = format!("AAGGATCC{spacer}ACGTACGATTACA");
        assert_eq!(array_index_of(open.as_bytes(), &forward, &reverse), None);
        // Three bases are no array index, and neither is an unread base.
        let short = format!("AAGGA{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(array_index_of(short.as_bytes(), &forward, &reverse), None);
        let unread = format!("AAGGNTCC{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(array_index_of(unread.as_bytes(), &forward, &reverse), None);
    }

    #[test]
    fn what_is_asked_for_is_auto_none_or_bases() {
        assert_eq!(Requested::of("").unwrap(), Requested::None);
        assert_eq!(Requested::of("Auto").unwrap(), Requested::Auto);
        assert_eq!(
            Requested::of("ggatcc").unwrap(),
            Requested::Given(index("GGATCC"))
        );
        let said = Requested::of("GGATCC|AAAAAA").unwrap_err().to_string();
        assert!(
            said.contains(
                "--forward-array-index: 'GGATCC|AAAAAA' is no array index, because '|' is no base"
            ),
            "{said}"
        );
    }
}
