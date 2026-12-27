//! The demultiplexed read table shared by all search and discovery commands.

use std::collections::hash_map::{DefaultHasher, Entry};
use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::frame::{infer_column, Column, Frame};
use crate::io::inputs::Input;
use crate::io::tsv::{for_each_piece, ReadOptions};
use crate::logging::with_thousands;
use crate::{info, warn};

/// Columns every demultiplexed table must provide.
pub const REQUIRED_COLUMNS: [&str; 4] = ["well", "donor", "name", "genomic_sequence"];

/// The demultiplexed reads as an input to check before work starts.
pub fn reads_input(path: &Path) -> Input<'_> {
    Input::table(path, "reads of the plate")
        .columns(&REQUIRED_COLUMNS)
        .written_by("preprocess demultiplex")
}

/// The reads of a plate for the commands that go through them once: who
/// every read belongs to is held, its bases are not. They are read from
/// the file a portion at a time ([`Reads::for_each_portion`]), so that a
/// plate need not fit into memory.
///
/// A read counts once. A row that repeats an earlier row (its name, its
/// well, its donor and its bases) is the same read written again (two
/// tables put together, most likely) and would double every count: it
/// is left out, and how many rows were is said once, as a warning. A row
/// that shares only its name with an earlier row is another read, and
/// such a table is refused ([`MetReads`]). `preprocess demultiplex`
/// writes neither ([`MetNames`]).
#[derive(Debug, Clone)]
pub struct Reads {
    path: PathBuf,
    limit: Option<usize>,
    /// Well of every read, as text (`string(well)`).
    pub well: Vec<Arc<str>>,
    /// Donor of every read; always text, never a number.
    pub donor: Vec<Arc<str>>,
    /// The expected errors of every read (column `expected_errors`), if
    /// the table has them.
    pub expected_errors: Option<Vec<Option<f64>>>,
    /// Per row of the table: whether it is left out because a row before
    /// it holds the same read. `None` when no row is.
    repeated: Option<Vec<bool>>,
}

/// What is said of row `row` of a reads table (from 0) that lacks what
/// every read needs: its well, its donor, its name or its bases.
pub fn incomplete(path: &Path, row: usize, column: &str) -> Error {
    let what = match column {
        "name" => {
            "no name in the column name. The reads are told apart by their names: give every \
             read a name of its own"
        }
        "genomic_sequence" => "no sequence in the column genomic_sequence. Remove the line",
        "donor" => {
            "no donor in the column donor. Every read belongs to a donor: fill in the cell or \
             remove the line"
        }
        _ => {
            "no well in the column well. Every read belongs to a well: fill in the cell or \
             remove the line"
        }
    };
    Error::invalid(format!(
        "{}: line {} has {what}, or write the table again with `preprocess demultiplex`",
        path.display(),
        row + 2
    ))
}

/// The first row of the cells of the needed columns (in the order well,
/// donor, name, bases) that lacks one of them, as an error; `first` is
/// the row of the table the cells start at.
pub fn check_complete(path: &Path, first: usize, cells: [&[Option<String>]; 4]) -> Result<()> {
    let columns = ["well", "donor", "name", "genomic_sequence"];
    let lacking = cells
        .iter()
        .zip(columns)
        .filter_map(|(cells, column)| {
            cells
                .iter()
                .position(|cell| cell.as_deref().is_none_or(|text| text.trim().is_empty()))
                .map(|row| (row, column))
        })
        .min();
    match lacking {
        Some((row, column)) => Err(incomplete(path, first + row, column)),
        None => Ok(()),
    }
}

/// A read name as 128 bits. The names of a plate do not fit into memory
/// beside what is made of the reads, their sums do; two different names
/// with the same sum are not met in practice (one chance in 10^22 for a
/// hundred million reads).
pub fn name_sum(name: &str) -> u128 {
    let mut first = DefaultHasher::new();
    name.hash(&mut first);
    let mut second = DefaultHasher::new();
    // The same name under another start: a second, independent sum.
    0x5Au8.hash(&mut second);
    name.hash(&mut second);
    (u128::from(first.finish()) << 64) | u128::from(second.finish())
}

/// The names of the reads met so far, for the command that writes a
/// reads table: it must give no name to two reads, because every
/// command that reads the table tells its reads apart by their names
/// ([`MetReads`]).
///
/// Of every name a sum of 64 bits is held, 8 bytes a read. The same
/// name always has the same sum; two different names have the same sum
/// once in a long while (about three chances in a million that any two
/// of ten million names do). So a name whose sum was met before was
/// probably met before, and the caller, who has the reads, looks the
/// earlier read up to be sure.
#[derive(Debug, Default)]
pub struct MetNames {
    sums: HashSet<u64>,
}

impl MetNames {
    /// Whether a read of this name may have been met before: `false`
    /// says that none was. The name is met from now on.
    pub fn may_have_met(&mut self, name: &str) -> bool {
        let mut sum = DefaultHasher::new();
        name.hash(&mut sum);
        !self.sums.insert(sum.finish())
    }
}

/// What a row of a reads table is to the rows before it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Met {
    /// A read that no row before it holds.
    New,
    /// The read of an earlier row written again: the same name, well,
    /// donor and bases.
    Again,
    /// The name of an earlier row with another well, donor or bases: two
    /// reads under one name.
    OtherRead,
}

/// The reads met so far in a table.
///
/// Reads are told apart by their names. A row that repeats an earlier
/// one in everything is the same read and counts once. Two rows that
/// share a name and differ in well, donor or bases are two reads that
/// cannot be told apart: counting the first only loses a read of a donor
/// (a whole donor, when two donors were named alike), counting both
/// counts a pair of reads of one molecule twice. Neither is right, so
/// the commands refuse such a table and say what to do
/// ([`two_reads_one_name`]).
///
/// Per read 24 bytes are held: the sum of the name ([`name_sum`]) and a
/// sum of the rest.
#[derive(Debug, Default)]
pub struct MetReads {
    by_name: HashMap<u128, u64>,
}

impl MetReads {
    /// What the row with this name, well, donor and bases is to the rows
    /// met before; it is met from now on. Bases are compared as the
    /// commands compare them, in upper case.
    pub fn meet(&mut self, well: &str, donor: &str, name: &str, bases: &str) -> Met {
        let mut rest = DefaultHasher::new();
        well.hash(&mut rest);
        donor.hash(&mut rest);
        for byte in bases.bytes() {
            byte.to_ascii_uppercase().hash(&mut rest);
        }
        let rest = rest.finish();
        match self.by_name.entry(name_sum(name)) {
            Entry::Vacant(first) => {
                first.insert(rest);
                Met::New
            }
            Entry::Occupied(first) if *first.get() == rest => Met::Again,
            Entry::Occupied(_) => Met::OtherRead,
        }
    }

    /// Meet the rows of a piece of a table, column by column: which of
    /// them are left out as reads written again. `first` is the row of
    /// the table the cells start at (from 0); a row that gives the name
    /// of an earlier read to another read is the error.
    pub fn meet_rows(
        &mut self,
        path: &Path,
        first: usize,
        [wells, donors, names, bases]: [&[Option<String>]; 4],
    ) -> Result<Vec<bool>> {
        fn text(cells: &[Option<String>], row: usize) -> &str {
            cells
                .get(row)
                .and_then(|cell| cell.as_deref())
                .unwrap_or("")
        }
        (0..names.len())
            .map(|row| {
                let name = text(names, row);
                match self.meet(text(wells, row), text(donors, row), name, text(bases, row)) {
                    Met::New => Ok(false),
                    Met::Again => Ok(true),
                    Met::OtherRead => Err(two_reads_one_name(path, first + row, name)),
                }
            })
            .collect()
    }
}

/// What is said of row `row` of a reads table (from 0) that gives the
/// name of an earlier read to another read.
pub fn two_reads_one_name(path: &Path, row: usize, name: &str) -> Error {
    Error::invalid(format!(
        "{}: line {} gives the name {name} to a second read: a line before it has this name with \
         another well, donor or sequence. Reads are told apart by their names, so two reads \
         under one name cannot both be counted, and leaving one of them out would lose reads of \
         a donor. If the two lines are the two reads of a pair, merge the pairs first \
         (`preprocess merge-pairs`) and make the table from the merged reads. If they are reads \
         of different runs or donors that were named alike, give every read a name of its own, \
         for example with the run or the donor before the name",
        path.display(),
        row + 2
    ))
}

impl Reads {
    /// Read who the reads of the table at `path` belong to; with `limit`,
    /// of the first reads only.
    pub fn open(path: &Path, limit: Option<usize>) -> Result<Self> {
        let options = ReadOptions::tsv().limit(limit);
        let origin = path.display().to_string();
        // Where the columns stand: well, donor, name and sequence, and
        // the expected errors if the table has them.
        let mut columns: Option<([usize; 4], Option<usize>)> = None;
        let mut wells: Vec<Option<String>> = Vec::new();
        let mut errors: Vec<Option<String>> = Vec::new();
        let mut donor: Vec<Arc<str>> = Vec::new();
        let mut known: HashMap<String, Arc<str>> = HashMap::new();
        let mut rows = 0usize;
        // The reads met so far, and the rows that bring one again.
        let mut met = MetReads::default();
        let mut repeated: Vec<bool> = Vec::new();
        let check = |names: &[String]| -> Result<([usize; 4], Option<usize>)> {
            // A missing column is reported with the file the table came from.
            let mut header =
                Frame::from_columns(names.iter().map(|n| (n.as_str(), Column::Str(Vec::new()))))?;
            header.set_origin(&origin);
            for column in REQUIRED_COLUMNS {
                header.index_of(column)?;
            }
            Ok((
                [
                    header.index_of("well")?,
                    header.index_of("donor")?,
                    header.index_of("name")?,
                    header.index_of("genomic_sequence")?,
                ],
                names.iter().position(|n| n == "expected_errors"),
            ))
        };
        for_each_piece(path, &options, |names, mut cells| {
            let ([well_at, donor_at, name_at, sequence_at], errors_at) = match columns {
                Some(at) => at,
                None => *columns.insert(check(names)?),
            };
            check_complete(
                path,
                rows,
                [
                    &cells[well_at],
                    &cells[donor_at],
                    &cells[name_at],
                    &cells[sequence_at],
                ],
            )?;
            let again = met.meet_rows(
                path,
                rows,
                [
                    &cells[well_at],
                    &cells[donor_at],
                    &cells[name_at],
                    &cells[sequence_at],
                ],
            )?;
            rows += cells[sequence_at].len();
            let first_of_name = |cells: &mut Vec<Option<String>>| {
                let mut row = 0;
                cells.retain(|_| {
                    row += 1;
                    !again[row - 1]
                });
            };
            first_of_name(&mut cells[well_at]);
            wells.append(&mut cells[well_at]);
            if let Some(at) = errors_at {
                first_of_name(&mut cells[at]);
                errors.append(&mut cells[at]);
            }
            first_of_name(&mut cells[donor_at]);
            for value in Column::Str(std::mem::take(&mut cells[donor_at])).iter() {
                let text = value.text();
                let shared = match known.get(&text) {
                    Some(shared) => shared.clone(),
                    None => {
                        let shared: Arc<str> = Arc::from(text.as_str());
                        known.insert(text, shared.clone());
                        shared
                    }
                };
                donor.push(shared);
            }
            repeated.extend(again);
            Ok(())
        })?;
        drop(met);
        let errors_at = match columns {
            Some((_, errors_at)) => errors_at,
            // No rows: the header alone says whether the columns are there.
            None => check(&crate::io::tsv::column_names(path)?)?.1,
        };
        let left_out = repeated.iter().filter(|&&again| again).count();
        // The types of the two columns are those the whole table gives.
        let mut known: HashMap<String, Arc<str>> = HashMap::new();
        let well = infer_column(wells, false)
            .iter()
            .map(|value| {
                let text = value.text();
                match known.get(&text) {
                    Some(shared) => shared.clone(),
                    None => {
                        let shared: Arc<str> = Arc::from(text.as_str());
                        known.insert(text, shared.clone());
                        shared
                    }
                }
            })
            .collect();
        let expected_errors = errors_at.map(|_| {
            infer_column(errors, false)
                .iter()
                .map(|value| value.as_f64())
                .collect()
        });
        info!("Reading {}.", path.display());
        if left_out > 0 {
            warn!("{}", repeated_message(path, left_out, rows));
        }
        Ok(Reads {
            path: path.to_path_buf(),
            limit,
            well,
            donor,
            expected_errors,
            repeated: (left_out > 0).then_some(repeated),
        })
    }

    /// Number of reads: the rows of the table without those that repeat
    /// an earlier row.
    pub fn len(&self) -> usize {
        self.donor.len()
    }

    pub fn is_empty(&self) -> bool {
        self.donor.is_empty()
    }

    /// Go through the bases of the reads in the order of the table, a
    /// portion at a time: `each` is given the number of the first read of
    /// the portion (from 0) and the sequences.
    pub fn for_each_portion(
        &self,
        mut each: impl FnMut(usize, &[String]) -> Result<()>,
    ) -> Result<()> {
        let options = ReadOptions::tsv().limit(self.limit);
        let mut at: Option<usize> = None;
        let mut first = 0usize;
        // Rows of the table gone through, those left out included.
        let mut row = 0usize;
        for_each_piece(&self.path, &options, |names, mut cells| {
            let at = match at {
                Some(at) => at,
                None => *at.insert(
                    names
                        .iter()
                        .position(|n| n == "genomic_sequence")
                        .ok_or_else(|| gone(&self.path))?,
                ),
            };
            let mut cells_of_rows = cells.get_mut(at).map(std::mem::take).unwrap_or_default();
            drop(cells);
            if let Some(repeated) = &self.repeated {
                let mut next = row;
                cells_of_rows.retain(|_| {
                    next += 1;
                    !repeated.get(next - 1).copied().unwrap_or(false)
                });
                row = next;
            }
            let mut sequences: Vec<String> = cells_of_rows.into_iter().flatten().collect();
            // Bases are compared in upper case. A table written by
            // `preprocess demultiplex` holds them so; one made by hand
            // or by another program may not.
            sequences
                .iter_mut()
                .for_each(|bases| bases.make_ascii_uppercase());
            each(first, &sequences)?;
            first += sequences.len();
            Ok(())
        })
    }
}

/// What is said when the table has lost its sequences since it was
/// opened.
fn gone(path: &Path) -> Error {
    Error::parse(
        path,
        "the column genomic_sequence, which the table had when it was opened, is no longer there: the file was changed while it was read. Run the command again when the file is no longer written to",
    )
}

/// What is said of the rows left out because an earlier row holds the
/// same read.
pub fn repeated_message(path: &Path, left_out: usize, rows: usize) -> String {
    format!(
        "{}: {} of {} lines repeat an earlier line of the table (the same read: its name, well, \
         donor and sequence) and were left out, so that every read counts once. Most likely the \
         table was put together from tables that hold the same reads (two tables written one \
         after the other); `preprocess demultiplex` writes every read once",
        path.display(),
        with_thousands(left_out),
        with_thousands(rows)
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::io::Write;

    fn table(lines: &[&str]) -> tempfile::NamedTempFile {
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        for line in lines {
            writeln!(file, "{line}").unwrap();
        }
        file
    }

    fn portions(reads: &Reads) -> Vec<(usize, Vec<String>)> {
        let mut seen = Vec::new();
        reads
            .for_each_portion(|first, sequences| {
                seen.push((first, sequences.to_vec()));
                Ok(())
            })
            .unwrap();
        seen
    }

    /// A name is met once: the second time it may have been met, and so
    /// is every name after that. Names that differ in a letter or in
    /// case are other names.
    #[test]
    fn a_name_met_before_is_known_and_another_is_not() {
        let mut met = MetNames::default();
        for name in ["read1", "read2", "Read1", "read10", ""] {
            assert!(!met.may_have_met(name), "{name:?}");
        }
        for name in ["read1", "read2", "Read1", "read10", "", "read1"] {
            assert!(met.may_have_met(name), "{name:?}");
        }
        // Of ten thousand other names, none was met.
        assert!((0..10_000).all(|n| !met.may_have_met(&format!("other{n}"))));
    }

    #[test]
    fn a_read_that_is_written_again_is_a_read_once() {
        let file = table(&[
            "well\tdonor\tname\tgenomic_sequence\texpected_errors",
            "1\tD1\tr1\tacgt\t0.5",
            "1\tD1\tr2\tGGCC\t1",
            // The first read again, its bases in the other case.
            "1\tD1\tr1\tACGT\t0.5",
            "2\tD2\tr3\tTTAA\t3",
            "1\tD1\tr2\tGGCC\t1",
        ]);
        let reads = Reads::open(file.path(), None).unwrap();
        assert_eq!(reads.len(), 3);
        let text = |values: &[Arc<str>]| values.iter().map(|v| v.to_string()).collect::<Vec<_>>();
        assert_eq!(text(&reads.well), ["1", "1", "2"]);
        assert_eq!(text(&reads.donor), ["D1", "D1", "D2"]);
        assert_eq!(
            reads.expected_errors.as_deref(),
            Some(&[Some(0.5), Some(1.0), Some(3.0)][..])
        );
        // The bases are those of the rows kept, in upper case.
        let all: Vec<String> = portions(&reads).into_iter().flat_map(|p| p.1).collect();
        assert_eq!(all, ["ACGT", "GGCC", "TTAA"]);
        // With a limit, the first rows of the table are looked at.
        let reads = Reads::open(file.path(), Some(3)).unwrap();
        assert_eq!(reads.len(), 2);
        let all: Vec<String> = portions(&reads).into_iter().flat_map(|p| p.1).collect();
        assert_eq!(all, ["ACGT", "GGCC"]);
    }

    /// Two reads under one name: the reads of two donors that were named
    /// alike, or the two reads of a pair. (The second was left out with
    /// a warning, and a donor lost its reads.)
    #[test]
    fn two_reads_under_one_name_are_refused() {
        let header = "well\tdonor\tname\tgenomic_sequence";
        for second in [
            "2\tD2\tr1\tACGT",
            "1\tD2\tr1\tACGT",
            "2\tD1\tr1\tACGT",
            "1\tD1\tr1\tACGA",
        ] {
            let file = table(&[header, "1\tD1\tr1\tACGT", "1\tD1\tr2\tGGCC", second]);
            let said = Reads::open(file.path(), None).unwrap_err().to_string();
            assert!(
                said.contains("line 4 gives the name r1 to a second read"),
                "{second}: {said}"
            );
            assert!(said.contains("give every read a name of its own"), "{said}");
            // Rows that are not read are not judged.
            assert_eq!(Reads::open(file.path(), Some(2)).unwrap().len(), 2);
        }
    }

    #[test]
    fn rows_are_met_by_name_and_told_apart_by_the_rest() {
        let mut met = MetReads::default();
        assert_eq!(met.meet("1", "D1", "r1", "ACGT"), Met::New);
        assert_eq!(met.meet("1", "D1", "r1", "acgt"), Met::Again);
        assert_eq!(met.meet("1", "D1", "r2", "ACGT"), Met::New);
        assert_eq!(met.meet("2", "D1", "r1", "ACGT"), Met::OtherRead);
        assert_eq!(met.meet("1", "D2", "r1", "ACGT"), Met::OtherRead);
        assert_eq!(met.meet("1", "D1", "r1", "ACGG"), Met::OtherRead);
        // What was met first stays what the name stands for.
        assert_eq!(met.meet("1", "D1", "r1", "ACGT"), Met::Again);
    }

    #[test]
    fn a_table_without_repeated_names_is_read_as_it_is() {
        let file = table(&[
            "well\tdonor\tname\tgenomic_sequence",
            "1\t7\tr1\tACGT",
            "1\t7\tr2\tACGT",
            "2\t8\tr3\tACGT",
            "2\t8\tr4\tACGA",
        ]);
        let reads = Reads::open(file.path(), None).unwrap();
        // Equal bases are two reads; the donor is text.
        assert_eq!(reads.len(), 4);
        assert!(reads.repeated.is_none());
        assert_eq!(&*reads.donor[0], "7");
        assert_eq!(portions(&reads)[0].0, 0);
    }

    #[test]
    fn a_row_that_lacks_its_well_donor_name_or_bases_is_refused() {
        let header = "well\tdonor\tname\tgenomic_sequence";
        for (row, said) in [
            ("\t7\tr2\tACGT", "line 3 has no well in the column well"),
            ("1\t\tr2\tACGT", "line 3 has no donor in the column donor"),
            ("1\t7\t\tACGT", "line 3 has no name in the column name"),
            (
                "1\t7\tr2\t",
                "line 3 has no sequence in the column genomic_sequence",
            ),
            // Blanks are no donor either.
            ("1\t  \tr2\tACGT", "line 3 has no donor in the column donor"),
        ] {
            let file = table(&[header, "1\t7\tr1\tACGT", row, "1\t7\tr3\tACGT"]);
            let refused = Reads::open(file.path(), None).unwrap_err().to_string();
            assert!(refused.contains(said), "{row:?}: {refused}");
            assert!(refused.contains("preprocess demultiplex"), "{refused}");
        }
    }

    #[test]
    fn the_rows_left_out_are_counted_in_one_message() {
        let message = repeated_message(Path::new("demux.tsv.gz"), 1_200_000, 2_400_000);
        assert!(
            message.starts_with(
                "demux.tsv.gz: 1,200,000 of 2,400,000 lines repeat an earlier line of the table"
            ),
            "{message}"
        );
        assert!(message.contains("every read counts once"), "{message}");
    }

    #[test]
    fn names_that_differ_have_different_sums() {
        let sums: HashSet<u128> = (0..10_000).map(|n| name_sum(&format!("read{n}"))).collect();
        assert_eq!(sums.len(), 10_000);
        assert_eq!(name_sum("M1:1:AB"), name_sum("M1:1:AB"));
    }
}
