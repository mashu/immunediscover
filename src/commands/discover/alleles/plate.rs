//! The reads of a plate as `discover alleles` goes through them.
//!
//! A plate of reads is far larger than what is made of it: of every read
//! only the group it falls into is kept. So the table is not held in
//! memory. It is gone through from the file, a portion at a time, and
//! what stays of a read is its well, its donor and how well it was read
//! ([`ReadIndex`]). The few tables that cannot be handled this way are
//! read whole, as are all tables for BLAST and for `--write-unfiltered`,
//! which need every read at once.
//!
//! A read counts once, whichever way the table is read. A row that
//! repeats an earlier row is the same read written again, and would
//! double every count: it is left out. Two reads under one name cannot be
//! told apart, and a row without a name or without bases is no read:
//! such tables are refused ([`MetReads`]).
//!
//! A read is written with the four bases and N, for a base that was not
//! read. A read that holds any other letter cannot be compared with the
//! alleles, on either strand: it is left out, whichever way the table is
//! read, and how many such reads there were is said once, with the first
//! of them ([`OtherLetters`]).

use std::collections::HashMap;
use std::ops::Range;
use std::path::{Path, PathBuf};

use super::assign::Aligner;
use super::params::AllelesParams;
use crate::error::{Error, Result};
use crate::frame::{infer_column, Column, Frame, Value};
use crate::io::tsv::{for_each_piece, read_table, ReadOptions};
use crate::logging::with_thousands;
use crate::seq::demux::{check_complete, incomplete, repeated_message, MetReads};
use crate::seq::dna::other_letter;
use crate::{info, warn};

/// The columns `discover alleles` needs of every read.
const NEEDED: [&str; 4] = ["well", "donor", "name", "genomic_sequence"];

/// The bases of reads in upper case, as every command compares them. A
/// table written by `preprocess demultiplex` holds them so; one made by
/// hand or by another program may not.
fn upper_donor(bases: &mut [Option<String>]) {
    bases
        .iter_mut()
        .flatten()
        .for_each(|bases| bases.make_ascii_uppercase());
}

/// The reads of a table that hold a letter that is no base: how many,
/// and the first of them.
#[derive(Debug, Default, PartialEq, Eq)]
struct OtherLetters {
    reads: usize,
    /// Row of the table (from 0), name of the read and the letter.
    first: Option<(usize, String, char)>,
}

impl OtherLetters {
    /// Whether the read in `row` holds a letter that is no base; if so,
    /// it is counted. The bases are in upper case.
    fn holds_one(&mut self, row: usize, name: &str, bases: &str) -> bool {
        let Some((_, letter)) = other_letter(bases) else {
            return false;
        };
        self.reads += 1;
        if self.first.is_none() {
            self.first = Some((row, name.to_string(), letter));
        }
        true
    }

    /// What is said of them, if there are any; `of` is the number of
    /// reads of the table.
    fn message(&self, path: &Path, of: usize) -> Option<String> {
        let (row, name, letter) = self.first.as_ref()?;
        let one = self.reads == 1;
        Some(format!(
            "{}: {} of {} {} a letter that is no base and {} left out. A read is compared with the alleles base by base, on either strand, so it can hold A, C, G and T, and N for a base that was not read, and nothing else. {} read '{name}' on line {}, which holds '{letter}'",
            path.display(),
            with_thousands(self.reads),
            if of == 1 {
                "1 read".to_string()
            } else {
                format!("{} reads", with_thousands(of))
            },
            if one { "holds" } else { "hold" },
            if one { "was" } else { "were" },
            if one { "It is" } else { "The first is" },
            row + 2,
        ))
    }
}

/// The number of a donor of a plate, in the order in which the donors
/// come in the table.
pub type Donor = u32;

/// The bases of a read, and whose read it is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadBases<'a> {
    pub donor: Donor,
    pub bases: &'a str,
}

/// What a pass over the reads calls with every portion of them.
pub type EachRead<'a> = dyn FnMut(&[ReadBases]) -> Result<()> + 'a;

/// Numbers the donors of a table. A donor is a name of the column `donor` in a
/// well, as it is written: the same donor in two wells is counted twice, as in the
/// result of the run.
#[derive(Debug, Default)]
struct Donors {
    of_well: HashMap<String, HashMap<String, Donor>>,
    met: Donor,
}

impl Donors {
    fn number(&mut self, well: &str, donor: &str) -> Donor {
        if let Some(&number) = self.of_well.get(well).and_then(|donors| donors.get(donor)) {
            return number;
        }
        let number = self.met;
        self.met += 1;
        self.of_well
            .entry(well.to_string())
            .or_default()
            .insert(donor.to_string(), number);
        number
    }

    /// The reads of a portion with their donors, those for which `kept`
    /// holds.
    fn reads<'a>(
        &mut self,
        wells: &[Option<String>],
        donors: &[Option<String>],
        bases: &'a [Option<String>],
        kept: impl Fn(usize, &str) -> bool,
    ) -> Vec<ReadBases<'a>> {
        let text = |cell: &'a Option<String>| cell.as_deref().unwrap_or("");
        let mut reads = Vec::with_capacity(bases.len());
        for (row, cell) in bases.iter().enumerate() {
            let bases = text(cell);
            if kept(row, bases) {
                let (well, donor) = (wells[row].as_deref(), donors[row].as_deref());
                let donor = self.number(well.unwrap_or(""), donor.unwrap_or(""));
                reads.push(ReadBases { donor, bases });
            }
        }
        reads
    }
}

/// What is said when the table of the reads is not the same the second
/// time it is gone through.
pub(super) fn changed_while_running() -> Error {
    Error::invalid(
        "The reads were not the same when they were gone through a second time: their file changed while the command ran. Run the command again",
    )
}

/// The reads of a plate.
#[derive(Debug)]
pub enum Plate {
    /// The whole table, in memory.
    Whole(Frame),
    /// Who every read belongs to; names and bases stay in the file.
    Portions(Box<ReadIndex>),
}

/// How the reads of a run are held while it goes through them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadsHeld {
    /// In their file, read portion by portion.
    InPortions,
    /// All at once, in memory.
    Whole,
}

impl ReadsHeld {
    /// How a run with these options holds the reads: BLAST and the
    /// tables of --write-unfiltered need every read at once; otherwise
    /// the reads stay in their file.
    pub fn of(params: &AllelesParams) -> ReadsHeld {
        match params.aligner {
            Aligner::Builtin { .. } if !params.write_unfiltered => ReadsHeld::InPortions,
            _ => ReadsHeld::Whole,
        }
    }

    /// The reads of the table at `path`, held this way.
    pub fn open(self, path: &Path) -> Result<Plate> {
        match self {
            ReadsHeld::InPortions => Plate::open(path, &mut |_| Ok(())),
            ReadsHeld::Whole => Plate::whole(path),
        }
    }
}

impl Plate {
    /// The table at `path`, in memory. The name and the bases of a read
    /// are text, whatever they look like, and the bases are in upper
    /// donor. Of the rows that hold the same read only the first is kept,
    /// and of the reads only those written with bases; how many were left
    /// out is said once of each, as a warning.
    pub fn whole(path: &Path) -> Result<Plate> {
        let options = ReadOptions::tsv()
            .text_column("name")
            .text_column("genomic_sequence");
        let mut reads = read_table(path, &options)?;
        // Every read has its well, its donor, its name and its bases.
        let mut lacking: Option<(usize, &str)> = None;
        for column in NEEDED {
            if !reads.has_column(column) {
                continue;
            }
            let row = reads.column(column)?.iter().position(|cell| match cell {
                Value::Missing => true,
                Value::Str(text) => text.trim().is_empty(),
                _ => false,
            });
            if let Some(row) = row {
                if lacking.is_none_or(|(first, _)| row < first) {
                    lacking = Some((row, column));
                }
            }
        }
        if let Some((row, column)) = lacking {
            return Err(incomplete(path, row, column));
        }
        if reads.has_column("genomic_sequence") {
            let mut bases = reads.strs("genomic_sequence")?.to_vec();
            upper_donor(&mut bases);
            reads.set_column("genomic_sequence", Column::Str(bases))?;
        }
        if NEEDED.iter().all(|column| reads.has_column(column)) {
            let rows = reads.nrows();
            let (names, bases) = (reads.strs("name")?, reads.strs("genomic_sequence")?);
            let mut kept: Vec<usize> = {
                // The well and the donor as text, whatever they were read as.
                let text = |column: &str| -> Result<Vec<Option<String>>> {
                    Ok(reads
                        .column(column)?
                        .iter()
                        .map(|cell| Some(cell.text()))
                        .collect())
                };
                let again = MetReads::default().meet_rows(
                    path,
                    0,
                    [&text("well")?, &text("donor")?, names, bases],
                )?;
                (0..again.len()).filter(|&row| !again[row]).collect()
            };
            if kept.len() < rows {
                warn!("{}", repeated_message(path, rows - kept.len(), rows));
            }
            let distinct = kept.len();
            let mut other = OtherLetters::default();
            kept.retain(|&row| {
                let text = |cells: &[Option<String>]| cells[row].clone().unwrap_or_default();
                !other.holds_one(row, &text(names), &text(bases))
            });
            if let Some(message) = other.message(path, distinct) {
                warn!("{message}");
            }
            if kept.len() < rows {
                reads = reads.take(&kept);
            }
        }
        Ok(Plate::Whole(reads))
    }

    /// The table at `path`, to be gone through in portions if it can be.
    /// `each` is given the bases of all reads on the way, a portion at a
    /// time and in the order of the table.
    pub fn open(path: &Path, each: &mut EachRead) -> Result<Plate> {
        match ReadIndex::open(path, each)? {
            Some(index) => Ok(Plate::Portions(Box::new(index))),
            None => Plate::whole(path),
        }
    }

    /// Go through the bases of all reads, as [`Plate::open`] gave them:
    /// in the order of the table, a portion at a time (a table that is
    /// held whole is one portion).
    pub fn each_bases(&self, each: &mut EachRead) -> Result<()> {
        match self {
            Plate::Whole(reads) => {
                let bases = reads.strs("genomic_sequence")?;
                // The well and the donor as text, whatever they were read as.
                let text = |column: &str| -> Result<Vec<Option<String>>> {
                    Ok(reads.written(column)?.into_iter().map(Some).collect())
                };
                let (wells, donors) = (text("well")?, text("donor")?);
                each(&Donors::default().reads(&wells, &donors, bases, |_, _| true))
            }
            Plate::Portions(index) => index.for_each_bases(each),
        }
    }
}

/// A column with few distinct values, such as the well: every value is
/// held once.
#[derive(Debug, Default)]
struct Labels {
    number_of: HashMap<Option<String>, u32>,
    written: Vec<Option<String>>,
    of_read: Vec<u32>,
    /// The distinct values, typed as the whole column would be.
    values: Option<Column>,
}

impl Labels {
    fn add(&mut self, cells: Vec<Option<String>>) {
        for cell in cells {
            let number = match self.number_of.get(&cell) {
                Some(&number) => number,
                None => {
                    let number = self.written.len() as u32;
                    self.written.push(cell.clone());
                    self.number_of.insert(cell, number);
                    number
                }
            };
            self.of_read.push(number);
        }
    }

    /// The type of a column is found from its values in their order; a
    /// value that comes again changes nothing, so the distinct values in
    /// the order they first came give the type of the whole column. With
    /// `text` the values are names and stay as they are written.
    fn finish(&mut self, text: bool) {
        self.number_of = HashMap::new();
        self.values = Some(infer_column(std::mem::take(&mut self.written), text));
    }

    fn of(&self, reads: Range<usize>) -> Column {
        let numbers: Vec<usize> = self.of_read[reads].iter().map(|&n| n as usize).collect();
        self.values
            .as_ref()
            .expect("the column was finished when the table was opened")
            .take(&numbers)
    }
}

/// Who every read of a plate belongs to and how well it was read; its
/// name and its bases stay in the file.
#[derive(Debug)]
pub struct ReadIndex {
    path: PathBuf,
    well: Labels,
    donor: Labels,
    /// The expected errors of every read, if the table has them.
    expected_errors: Option<Vec<Option<f64>>>,
}

/// A portion of the reads: the table of its reads with the columns
/// `well`, `donor`, `name` and `genomic_sequence`, typed as in the whole
/// table, and their expected errors.
pub struct Portion<'a> {
    pub reads: Frame,
    pub expected_errors: Option<&'a [Option<f64>]>,
}

impl ReadIndex {
    /// Go through the table once and note who every read belongs to.
    /// `each` is given the bases of all reads on the way: of the rows
    /// that hold the same read, those of the first only, and no read
    /// that holds a letter that is no base.
    ///
    /// `None` for a table that is to be read whole instead, because what
    /// would be made of it depends on more than this index holds: rows
    /// that repeat a read, reads with a letter that is no base, expected
    /// errors that are not numbers, or no reads at all.
    fn open(path: &Path, each: &mut EachRead) -> Result<Option<Self>> {
        info!("Reading {}.", path.display());
        let origin = path.display().to_string();
        let mut at: Option<([usize; 4], Option<usize>)> = None;
        let mut well = Labels::default();
        let mut donor = Labels::default();
        let mut errors: Vec<Option<f64>> = Vec::new();
        // The reads met so far ([`MetReads`]).
        let mut met = MetReads::default();
        let mut donors = Donors::default();
        let mut rows = 0usize;
        let mut plain = true;
        for_each_piece(path, &ReadOptions::tsv(), |header, mut cells| {
            let ([well_at, donor_at, name_at, bases_at], errors_at) = match at {
                Some(at) => at,
                None => {
                    // A missing column is reported with the file it is missing from.
                    let mut columns = Frame::from_columns(
                        header.iter().map(|n| (n.as_str(), Column::Str(Vec::new()))),
                    )?;
                    columns.set_origin(&origin);
                    let mut places = [0; 4];
                    for (place, column) in places.iter_mut().zip(NEEDED) {
                        *place = columns.index_of(column)?;
                    }
                    *at.insert((places, header.iter().position(|n| n == "expected_errors")))
                }
            };
            check_complete(
                path,
                rows,
                [
                    &cells[well_at],
                    &cells[donor_at],
                    &cells[name_at],
                    &cells[bases_at],
                ],
            )?;
            let mut bases = std::mem::take(&mut cells[bases_at]);
            // A row that repeats an earlier row is the same read written
            // again: it is not passed on, and the table is read whole
            // afterwards, without such rows. Two reads under one name
            // are refused.
            let again = met.meet_rows(
                path,
                rows,
                [&cells[well_at], &cells[donor_at], &cells[name_at], &bases],
            )?;
            rows += bases.len();
            upper_donor(&mut bases);
            // Neither is passed on, and the table is read whole
            // afterwards, where what was left out is counted and said.
            let kept = |row: usize, bases: &str| !again[row] && other_letter(bases).is_none();
            let reads = donors.reads(&cells[well_at], &cells[donor_at], &bases, kept);
            plain &= reads.len() == bases.len();
            each(&reads)?;
            if !plain {
                return Ok(());
            }
            if let Some(errors_at) = errors_at {
                match infer_column(std::mem::take(&mut cells[errors_at]), false) {
                    Column::Int(values) => {
                        errors.extend(values.into_iter().map(|v| v.map(|v| v as f64)))
                    }
                    Column::Float(values) => errors.extend(values),
                    Column::Str(values) if values.iter().all(Option::is_none) => {
                        errors.extend(values.iter().map(|_| None))
                    }
                    _ => plain = false,
                }
            }
            well.add(std::mem::take(&mut cells[well_at]));
            donor.add(std::mem::take(&mut cells[donor_at]));
            Ok(())
        })?;
        if !plain || rows == 0 {
            return Ok(None);
        }
        well.finish(false);
        donor.finish(true);
        Ok(Some(ReadIndex {
            path: path.to_path_buf(),
            well,
            donor,
            expected_errors: at.and_then(|(_, errors_at)| errors_at).map(|_| errors),
        }))
    }

    /// Number of reads.
    pub fn len(&self) -> usize {
        self.well.of_read.len()
    }

    pub fn is_empty(&self) -> bool {
        self.well.of_read.is_empty()
    }

    /// Go through the bases of the reads in the order of the table, a
    /// portion at a time.
    fn for_each_bases(&self, each: &mut EachRead) -> Result<()> {
        let mut at: Option<[usize; 3]> = None;
        let mut donors = Donors::default();
        for_each_piece(&self.path, &ReadOptions::tsv(), |header, mut cells| {
            let [well_at, donor_at, bases_at] = match at {
                Some(at) => at,
                None => *at.insert([
                    place_of(header, "well")?,
                    place_of(header, "donor")?,
                    place_of(header, "genomic_sequence")?,
                ]),
            };
            let mut bases = std::mem::take(&mut cells[bases_at]);
            upper_donor(&mut bases);
            each(&donors.reads(&cells[well_at], &cells[donor_at], &bases, |_, _| true))
        })
    }

    /// Go through the reads in the order of the table, a portion at a
    /// time.
    pub fn for_each_portion(&self, mut each: impl FnMut(Portion) -> Result<()>) -> Result<()> {
        let mut at: Option<[usize; 2]> = None;
        let mut first = 0usize;
        for_each_piece(&self.path, &ReadOptions::tsv(), |header, mut cells| {
            let [name_at, bases_at] = match at {
                Some(at) => at,
                None => *at.insert([
                    place_of(header, "name")?,
                    place_of(header, "genomic_sequence")?,
                ]),
            };
            let names = std::mem::take(&mut cells[name_at]);
            let mut bases = std::mem::take(&mut cells[bases_at]);
            drop(cells);
            upper_donor(&mut bases);
            let reads = first..first + names.len();
            if reads.end > self.len() {
                return Err(changed_while_running());
            }
            first = reads.end;
            each(Portion {
                reads: Frame::from_columns([
                    ("well", self.well.of(reads.clone())),
                    ("donor", self.donor.of(reads.clone())),
                    ("name", Column::Str(names)),
                    ("genomic_sequence", Column::Str(bases)),
                ])?,
                expected_errors: self.expected_errors.as_ref().map(|all| &all[reads]),
            })
        })
    }
}

/// Where a column that was there when the table was opened is now.
fn place_of(header: &[String], column: &str) -> Result<usize> {
    header
        .iter()
        .position(|name| name == column)
        .ok_or_else(changed_while_running)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn table(lines: &[&str]) -> tempfile::NamedTempFile {
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        for line in lines {
            writeln!(file, "{line}").unwrap();
        }
        file
    }

    fn open(file: &tempfile::NamedTempFile) -> (Plate, Vec<String>) {
        let mut seen = Vec::new();
        let plate = Plate::open(file.path(), &mut |bases| {
            seen.extend(bases.iter().map(|read| read.bases.to_string()));
            Ok(())
        })
        .unwrap();
        (plate, seen)
    }

    #[test]
    fn a_portion_is_the_part_of_the_whole_table() {
        let lines = [
            "well\tdonor\tname\tgenomic_sequence\texpected_errors",
            "2\tD1\tr1\tACGT\t0.5",
            "10\tD2\tr2\tGGCC\t1",
            "2\tD1\tr3\tTTAA\t",
        ];
        let file = table(&lines);
        let (plate, seen) = open(&file);
        assert_eq!(seen, ["ACGT", "GGCC", "TTAA"]);
        // A second time, the same.
        let mut again: Vec<String> = Vec::new();
        plate
            .each_bases(&mut |bases| {
                again.extend(bases.iter().map(|read| read.bases.to_string()));
                Ok(())
            })
            .unwrap();
        assert_eq!(again, seen);
        let Plate::Portions(index) = plate else {
            panic!("an ordinary table is gone through in portions");
        };
        assert_eq!(index.len(), 3);
        let Plate::Whole(whole) = Plate::whole(file.path()).unwrap() else {
            panic!("read whole");
        };
        index
            .for_each_portion(|portion| {
                for column in NEEDED {
                    assert_eq!(
                        portion.reads.column(column).unwrap(),
                        whole.column(column).unwrap()
                    );
                }
                assert_eq!(
                    portion.expected_errors.unwrap(),
                    [Some(0.5), Some(1.0), None]
                );
                Ok(())
            })
            .unwrap();
    }

    #[test]
    fn a_row_that_repeats_an_earlier_row_is_the_same_read() {
        let (plate, seen) = open(&table(&[
            "well\tdonor\tname\tgenomic_sequence",
            "1\tD1\tr1\tACGT",
            "1\tD1\tr2\tTTTT",
            "1\tD1\tr1\tacgt",
            "2\tD2\tr3\tAAAA",
            "1\tD1\tr2\tTTTT",
        ]));
        // The same reads the first time through the table and whenever
        // they are asked for again: every read once.
        assert_eq!(seen, ["ACGT", "TTTT", "AAAA"]);
        let mut again: Vec<String> = Vec::new();
        plate
            .each_bases(&mut |bases| {
                again.extend(bases.iter().map(|read| read.bases.to_string()));
                Ok(())
            })
            .unwrap();
        assert_eq!(again, seen);
        let Plate::Whole(reads) = plate else {
            panic!("a table with repeated rows is read whole");
        };
        let names: Vec<&str> = reads
            .strs("name")
            .unwrap()
            .iter()
            .flatten()
            .map(String::as_str)
            .collect();
        assert_eq!(names, ["r1", "r2", "r3"]);
    }

    /// Reads of two donors that were named alike. (Only the first row of
    /// a name was a read, so the second donor lost its reads.)
    #[test]
    fn two_reads_under_one_name_are_refused_either_way_the_table_is_read() {
        let header = "well\tdonor\tname\tgenomic_sequence";
        for (rows, line) in [
            // Another donor in another well.
            (["1\tD1\tr1\tACGT", "1\tD1\tr2\tTTTT", "2\tD2\tr1\tACGT"], 4),
            // Another sequence: the second read of a pair.
            (["1\tD1\tr1\tACGT", "1\tD1\tr1\tGGCC", "1\tD1\tr2\tTTTT"], 3),
            // Another well of the same donor.
            (["1\tD1\tr1\tACGT", "2\tD1\tr1\tACGT", "1\tD1\tr2\tTTTT"], 3),
        ] {
            let file = table(&[header, rows[0], rows[1], rows[2]]);
            for opened in [
                Plate::open(file.path(), &mut |_| Ok(())),
                Plate::whole(file.path()),
            ] {
                let message = opened.unwrap_err().to_string();
                assert!(
                    message.contains(&format!("line {line} gives the name r1 to a second read")),
                    "{message}"
                );
                assert!(message.contains("preprocess merge-pairs"), "{message}");
            }
        }
    }

    #[test]
    fn a_row_without_a_name_or_without_bases_is_refused() {
        let header = "well\tdonor\tname\tgenomic_sequence";
        for (lines, fault) in [
            (
                [header, "1\tD1\tr1\tACGT", "1\tD1\t\tGGCC"],
                "line 3 has no name in the column name",
            ),
            (
                [header, "1\tD1\tr1\t", "1\tD1\tr2\tGGCC"],
                "line 2 has no sequence in the column genomic_sequence",
            ),
            (
                [header, "1\tD1\tr1\tACGT", "1\t\tr2\tGGCC"],
                "line 3 has no donor in the column donor",
            ),
            (
                [header, "\tD1\tr1\tACGT", "1\tD1\tr2\tGGCC"],
                "line 2 has no well in the column well",
            ),
        ] {
            let file = table(&lines);
            for opened in [
                Plate::open(file.path(), &mut |_| Ok(())),
                Plate::whole(file.path()),
            ] {
                let message = opened.unwrap_err().to_string();
                assert!(message.contains(fault), "{message}");
                assert!(message.contains("preprocess demultiplex"), "{message}");
            }
        }
    }

    #[test]
    fn names_and_donors_that_look_like_numbers_are_names() {
        // 7 and 007 are two reads, 12.1 and 12.10 two donors, and bases
        // in lower case are bases: the same either way the table is read.
        let file = table(&[
            "well\tdonor\tname\tgenomic_sequence",
            "1\t12.1\t7\tacgt",
            "1\t12.10\t007\tGGCC",
            "2\t3\t8\tTTaa",
        ]);
        let (plate, seen) = open(&file);
        assert_eq!(seen, ["ACGT", "GGCC", "TTAA"]);
        let Plate::Portions(index) = plate else {
            panic!("such a table is gone through in portions");
        };
        let Plate::Whole(whole) = Plate::whole(file.path()).unwrap() else {
            panic!("read whole");
        };
        let text = |column: &str| -> Vec<String> {
            whole
                .strs(column)
                .unwrap()
                .iter()
                .flatten()
                .cloned()
                .collect()
        };
        assert_eq!(text("donor"), ["12.1", "12.10", "3"]);
        assert_eq!(text("name"), ["7", "007", "8"]);
        assert_eq!(text("genomic_sequence"), ["ACGT", "GGCC", "TTAA"]);
        index
            .for_each_portion(|portion| {
                for column in NEEDED {
                    assert_eq!(
                        portion.reads.column(column).unwrap(),
                        whole.column(column).unwrap()
                    );
                }
                Ok(())
            })
            .unwrap();
    }

    #[test]
    fn every_read_comes_with_its_donor() {
        // The same donor in two wells is two donors. The table with a row
        // that repeats a read is held whole, the other one is not.
        let mut lines = vec![
            "well\tdonor\tname\tgenomic_sequence",
            "1\tD1\tr1\tACGT",
            "2\tD1\tr2\tACGT",
            "1\tD2\tr3\tACGT",
            "1\tD1\tr4\tACGT",
        ];
        for whole in [false, true] {
            if whole {
                lines.push(lines[2]);
            }
            let file = table(&lines);
            let mut first: Vec<Donor> = Vec::new();
            let plate = Plate::open(file.path(), &mut |reads| {
                first.extend(reads.iter().map(|read| read.donor));
                Ok(())
            })
            .unwrap();
            assert_eq!(matches!(plate, Plate::Whole(_)), whole);
            let mut again: Vec<Donor> = Vec::new();
            plate
                .each_bases(&mut |reads| {
                    again.extend(reads.iter().map(|read| read.donor));
                    Ok(())
                })
                .unwrap();
            assert_eq!((first, again), (vec![0, 1, 2, 0], vec![0, 1, 2, 0]));
        }
    }

    #[test]
    fn a_table_without_reads_is_read_whole() {
        let (plate, seen) = open(&table(&["well\tdonor\tname\tgenomic_sequence"]));
        assert!(seen.is_empty());
        assert!(matches!(plate, Plate::Whole(reads) if reads.nrows() == 0));
    }
}
