//! The array index: a further index that the reads of some libraries
//! carry before the forward index of their well.
//!
//! Such a read starts with 2 bases, then the array index, then 24 bases,
//! then the forward index of the sheet ([`super::wells`]). The array
//! index is given with `--forward-array-index`, or found out from a
//! sample of the reads.

use std::collections::HashMap;
use std::path::Path;

use super::pattern::Index;
use super::wells::{well_of, Well, ARRAY_PREFIX_LEN, ARRAY_SPACER_LEN};
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};
use crate::info;
use crate::io::index_sheet::{index_in_bases, INDEX_LETTERS};
use crate::io::reads::for_each_read_while;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;

/// How many reads to look at when inferring the array index.
const ARRAY_SAMPLE_LIMIT: usize = 100_000;
/// Shortest ARRAY sequence kept when counting candidates.
const MIN_ARRAY_LEN: usize = 4;
/// How many of the most common array indices to show.
const ARRAY_TOP_K: usize = 5;

/// The array index of a read of `well` in the layout with one: the
/// shortest text that can stand between the first 2 bases and the 24
/// bases before the forward index. `None` when the read does not follow
/// the layout, when what stands there is shorter than an array index,
/// or holds something that is no base.
fn array_index_of<'a>(read: &'a [u8], well: &Well) -> Option<&'a [u8]> {
    if !well.reverse.ends(read) {
        return None;
    }
    let length = (1..read.len())
        .find(|length| well.takes(read, ARRAY_PREFIX_LEN + length + ARRAY_SPACER_LEN))?;
    let found = read.get(ARRAY_PREFIX_LEN..ARRAY_PREFIX_LEN + length)?;
    let bases = found
        .iter()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'));
    (length >= MIN_ARRAY_LEN && bases).then_some(found)
}

/// What a sample of the reads shows about an array index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Detected {
    /// The array index to use; `None` when the reads have none.
    pub index: Option<Index>,
    /// Reads of the sample that start with the forward index of a well
    /// and end with its reverse index: the layout without an array index.
    pub without: usize,
    /// The array indices found in the layout with one, most reads first.
    pub found: Vec<(String, usize)>,
    pub sampled: usize,
}

/// Find out from the reads whether the plate has an array index, and
/// which. A sample of the reads is held against the wells in both
/// layouts: with the forward index of a well at the very start, and with
/// 2 bases, an array index and 24 bases before it. The layout most reads
/// have decides; in the layout with an array index the most common one
/// is used. What was found is shown.
pub fn detect(reads: &Path, wells: &[Well], indices: &Path) -> Result<Detected> {
    if wells.is_empty() {
        return Err(Error::invalid(format!(
            "--forward-array-index auto: {} has no well with a pair of indices, so the reads cannot be held against it. Fill in the indices of the wells that are used",
            indices.display()
        )));
    }

    let mut counts: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut without = 0usize;
    let mut sampled = 0usize;
    // The first reads of the file, in either layout of the file.
    for_each_read_while(reads, |record| {
        sampled += 1;
        let read = record.sequence.as_bytes();
        if well_of(wells, read, None).is_some() {
            without += 1;
        } else {
            for candidate in wells.iter().filter_map(|well| array_index_of(read, well)) {
                *counts.entry(candidate.to_vec()).or_default() += 1;
            }
        }
        Ok(sampled < ARRAY_SAMPLE_LIMIT)
    })?;

    if counts.is_empty() && without == 0 {
        return Err(Error::invalid(format!(
            "Could not find out whether the reads of {} have an array index: none of the first {} reads fits the index sheet, with or without one. With an array index a read starts with {ARRAY_PREFIX_LEN} bases, the array index, {ARRAY_SPACER_LEN} bases and the forward index of a well, and ends with the reverse index of that well; without one it starts with the forward index. Check the index sheet, or give --forward-array-index with the sequence of the array index",
            reads.display(),
            with_thousands(sampled)
        )));
    }

    let mut ranked: Vec<(String, usize)> = counts
        .into_iter()
        .map(|(index, reads)| (String::from_utf8_lossy(&index).into_owned(), reads))
        .collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let matched: usize = ranked.iter().map(|(_, n)| n).sum();
    let shown = ranked.len().min(ARRAY_TOP_K);
    info!(
        "Sampled {} reads (limit {}): {} start with the forward index of a well (no array index), {} have an array index before it ({} different ones)",
        with_thousands(sampled),
        with_thousands(ARRAY_SAMPLE_LIMIT),
        with_thousands(without),
        with_thousands(matched),
        ranked.len()
    );
    if shown > 0 {
        let bars: Vec<Bar> = ranked
            .iter()
            .take(shown)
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
            format!("Array index counts (top {shown} of {})", ranked.len()),
            bars,
        )
        .show();
    }
    // The layout most reads have decides.
    let index = match ranked.first() {
        Some((best, _)) if matched > without => {
            info!("The forward array index of most reads is {best}, and it is used");
            Some(Index::new(best))
        }
        _ => {
            info!("The reads have no array index: the forward index of the well stands at their start");
            None
        }
    };
    Ok(Detected {
        index,
        without,
        found: ranked,
        sampled,
    })
}

/// The table of what was detected: every array index found in the sample
/// with its reads and its share of the reads that fit the sheet, the
/// reads without an array index as `none`, and which of them is used.
fn detected_table(detected: &Detected) -> Result<Frame> {
    let mut rows: Vec<(String, usize)> = detected.found.clone();
    rows.push(("none".to_string(), detected.without));
    rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let all: usize = rows.iter().map(|(_, reads)| reads).sum();
    let used = detected
        .index
        .as_ref()
        .map_or_else(|| "none".to_string(), Index::text);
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
                    .map(|(index, _)| if *index == used { "yes" } else { "no" }),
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
    /// like the indices of the sheet. `Err` with what is wrong with any
    /// other value, and what to give.
    pub fn of(value: &str) -> std::result::Result<Self, String> {
        if value.is_empty() {
            return Ok(Requested::None);
        }
        if value.eq_ignore_ascii_case("auto") {
            return Ok(Requested::Auto);
        }
        match index_in_bases(value) {
            Ok(bases) => Ok(Requested::Given(Index::new(&bases))),
            Err(other) => Err(format!(
                "this is no array index, because '{other}' is no base. Give the sequence of the array index, `auto` to find it out from the reads, or leave the option out. {INDEX_LETTERS}"
            )),
        }
    }
}

/// The array index of every file of reads; `None` for a file whose reads
/// have none. With [`Requested::Auto`] it is found out from the reads of
/// each file (two libraries of one plate can carry different ones), and
/// what was found is given as a table as well, with a column `file` in
/// front when there are several files.
pub fn resolve(
    requested: &Requested,
    files: &[&Path],
    wells: &[Well],
    indices: &Path,
) -> Result<(Vec<Option<Index>>, Option<Frame>)> {
    match requested {
        Requested::None => return Ok((vec![None; files.len()], None)),
        Requested::Given(index) => return Ok((vec![Some(index.clone()); files.len()], None)),
        Requested::Auto => {}
    }
    let mut indices_of_files = Vec::new();
    let mut tables = Vec::new();
    for file in files {
        if files.len() > 1 {
            info!("The array indices of {}:", file_name(file));
        }
        let detected = detect(file, wells, indices)?;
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
        indices_of_files.push(detected.index);
    }
    Ok((indices_of_files, Some(Frame::vcat(tables)?)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn well(forward: &str, reverse: &str) -> Well {
        Well {
            number: 1,
            forward: Index::new(forward),
            reverse: Index::new(reverse),
            donor: "D1".to_string(),
            kept: true,
        }
    }

    #[test]
    fn the_array_index_is_read_from_a_read_of_the_layout() {
        let well = well("ACGTAC", "TTGGCC");
        let spacer = "C".repeat(ARRAY_SPACER_LEN);
        let read = format!("AAGGATCC{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(array_index_of(read.as_bytes(), &well), Some(&b"GGATCC"[..]));
        // Without the reverse index at its end the read tells nothing.
        let open = format!("AAGGATCC{spacer}ACGTACGATTACA");
        assert_eq!(array_index_of(open.as_bytes(), &well), None);
        // Three bases are no array index, and neither is an unread base.
        let short = format!("AAGGA{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(array_index_of(short.as_bytes(), &well), None);
        let unread = format!("AAGGNTCC{spacer}ACGTACGATTACATTGGCC");
        assert_eq!(array_index_of(unread.as_bytes(), &well), None);
        // The two indices of the well are two stretches of the read:
        // ACGTACC ends with TACC, which shares the bases TAC with ACGTAC.
        let shared = well_sharing();
        let read = format!("AAGGATCC{spacer}ACGTACC");
        assert_eq!(array_index_of(read.as_bytes(), &shared), None);
        let read = format!("AAGGATCC{spacer}ACGTACTACC");
        assert_eq!(
            array_index_of(read.as_bytes(), &shared),
            Some(&b"GGATCC"[..])
        );
    }

    fn well_sharing() -> Well {
        well("ACGTAC", "TACC")
    }

    #[test]
    fn what_is_asked_for_is_auto_none_or_bases() {
        assert_eq!(Requested::of(""), Ok(Requested::None));
        assert_eq!(Requested::of("Auto"), Ok(Requested::Auto));
        assert_eq!(
            Requested::of("ggatcc"),
            Ok(Requested::Given(Index::new("GGATCC")))
        );
        let said = Requested::of("GGATCC|AAAAAA").unwrap_err();
        assert!(
            said.starts_with("this is no array index, because '|' is no base. Give the sequence"),
            "{said}"
        );
    }

    /// The sample is the first reads of the file in either layout of
    /// the file, and what it shows is the same for both.
    #[test]
    fn the_layout_most_reads_of_the_sample_have_decides() {
        let wells = [well("ACGTAC", "TTGGCC")];
        let spacer = "C".repeat(ARRAY_SPACER_LEN);
        let with_array = format!("AAGGATCC{spacer}ACGTACGATTACATTGGCC");
        let other_array = format!("AATTTTGG{spacer}ACGTACGATTACATTGGCC");
        let without = "ACGTACGATTACATTGGCC".to_string();
        let neither = "GGGGGGGGGGGGGGGGGGGGGG".to_string();
        let dir = tempfile::tempdir().unwrap();
        let detected = |name: &str, reads: &[&String]| {
            let fastq: String = reads
                .iter()
                .enumerate()
                .map(|(at, read)| format!("@r{at}\n{read}\n+\n{}\n", "I".repeat(read.len())))
                .collect();
            let fasta: String = reads
                .iter()
                .enumerate()
                .map(|(at, read)| format!(">r{at}\n{}\n", read.to_lowercase()))
                .collect();
            let (as_fastq, as_fasta) = (
                dir.path().join(format!("{name}.fastq")),
                dir.path().join(format!("{name}.fasta")),
            );
            std::fs::write(&as_fastq, fastq).unwrap();
            std::fs::write(&as_fasta, fasta).unwrap();
            let sheet = Path::new("indices.tsv");
            let found = detect(&as_fastq, &wells, sheet);
            let same = detect(&as_fasta, &wells, sheet);
            match (found, same) {
                (Ok(found), Ok(same)) => {
                    assert_eq!(found, same, "{name}");
                    Ok(found)
                }
                (Err(found), Err(_)) => Err(found.to_string()),
                (found, same) => panic!("{name}: {found:?} and {same:?}"),
            }
        };
        // Two reads with one array index, one with another, one without.
        let found = detected(
            "with",
            &[&with_array, &other_array, &with_array, &without, &neither],
        )
        .unwrap();
        assert_eq!(found.index, Some(Index::new("GGATCC")));
        assert_eq!(found.without, 1);
        assert_eq!(found.sampled, 5);
        assert_eq!(
            found.found,
            [("GGATCC".to_string(), 2), ("TTTTGG".to_string(), 1)]
        );
        // As many reads without an array index as with one: none is used.
        let found = detected("even", &[&with_array, &without]).unwrap();
        assert_eq!(found.index, None);
        assert_eq!((found.without, found.sampled), (1, 2));
        // No read fits the sheet in either layout.
        let said = detected("neither", &[&neither, &neither]).unwrap_err();
        assert!(
            said.contains("none of the first 2 reads fits the index sheet"),
            "{said}"
        );
    }
}
