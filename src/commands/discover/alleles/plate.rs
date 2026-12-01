//! The reads of a plate as `discover alleles` goes through them.
//!
//! A plate of reads is far larger than what is made of it: of every read
//! only the group it falls into is kept. So the table is not held in
//! memory. It is gone through from the file, a portion at a time, and
//! what stays of a read is its well, its donor and how well it was read
//! ([`ReadIndex`]). The few tables that cannot be handled this way are
//! read whole, as are all tables for BLAST and for `--write-unfiltered`,
//! which need every read at once.

use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::ops::Range;
use std::path::{Path, PathBuf};

use crate::error::Result;
use crate::frame::{infer_column, reads_as_text, Column, Frame};
use crate::info;
use crate::io::tsv::{for_each_piece, read_tsv, ReadOptions};

/// The columns `discover alleles` needs of every read.
const NEEDED: [&str; 4] = ["well", "case", "name", "genomic_sequence"];

/// The reads of a plate.
#[derive(Debug)]
pub enum Plate {
    /// The whole table, in memory.
    Whole(Frame),
    /// Who every read belongs to; names and bases stay in the file.
    Portions(Box<ReadIndex>),
}

impl Plate {
    /// The table at `path`, in memory.
    pub fn whole(path: &Path) -> Result<Plate> {
        Ok(Plate::Whole(read_tsv(path)?))
    }

    /// The table at `path`, to be gone through in portions if it can be.
    /// `each` is given the bases of all reads on the way, a portion at a
    /// time and in the order of the table.
    pub fn open(path: &Path, each: &mut dyn FnMut(&[&str]) -> Result<()>) -> Result<Plate> {
        match ReadIndex::open(path, each)? {
            Some(index) => Ok(Plate::Portions(Box::new(index))),
            None => Plate::whole(path),
        }
    }

    /// The bases of every read, where they are held.
    pub fn sequences(&self) -> Option<Vec<&str>> {
        match self {
            Plate::Whole(reads) => {
                let cells = reads.strs("genomic_sequence").ok()?;
                Some(cells.iter().map(|c| c.as_deref().unwrap_or("")).collect())
            }
            Plate::Portions(_) => None,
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
    /// the order they first came give the type of the whole column.
    fn finish(&mut self) {
        self.number_of = HashMap::new();
        self.values = Some(infer_column(std::mem::take(&mut self.written), false));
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
    case: Labels,
    /// The expected errors of every read, if the table has them.
    expected_errors: Option<Vec<Option<f64>>>,
}

/// A portion of the reads: the table of its reads with the columns
/// `well`, `case`, `name` and `genomic_sequence`, typed as in the whole
/// table, and their expected errors.
pub struct Portion<'a> {
    pub reads: Frame,
    pub expected_errors: Option<&'a [Option<f64>]>,
}

impl ReadIndex {
    /// Go through the table once and note who every read belongs to.
    /// `each` is given the bases of all reads on the way.
    ///
    /// `None` for a table that is to be read whole instead, because what
    /// would be made of it depends on more than this index holds: reads
    /// that share a name (only the first of them counts), names or bases
    /// that are missing or are numbers, expected errors that are not
    /// numbers, or no reads at all.
    fn open(path: &Path, each: &mut dyn FnMut(&[&str]) -> Result<()>) -> Result<Option<Self>> {
        info!("Reading {}.", path.display());
        let origin = path.display().to_string();
        let mut at: Option<([usize; 4], Option<usize>)> = None;
        let mut well = Labels::default();
        let mut case = Labels::default();
        let mut errors: Vec<Option<f64>> = Vec::new();
        let mut names: HashSet<u64> = HashSet::new();
        let mut plain = true;
        let (mut names_are_text, mut bases_are_text) = (false, false);
        for_each_piece(path, &ReadOptions::tsv(), |header, mut cells| {
            let ([well_at, case_at, name_at, bases_at], errors_at) = match at {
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
            let bases = std::mem::take(&mut cells[bases_at]);
            let texts: Vec<&str> = bases.iter().map(|c| c.as_deref().unwrap_or("")).collect();
            each(&texts)?;
            if !plain {
                return Ok(());
            }
            plain = bases.iter().all(Option::is_some);
            bases_are_text = bases_are_text || texts.iter().any(|text| reads_as_text(text));
            for name in &cells[name_at] {
                let Some(name) = name else {
                    plain = false;
                    break;
                };
                names_are_text = names_are_text || reads_as_text(name);
                let mut hasher = std::collections::hash_map::DefaultHasher::new();
                name.hash(&mut hasher);
                // Two names with the same sum are taken for the same name:
                // the table is then read whole, which is always right.
                plain &= names.insert(hasher.finish());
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
            case.add(std::mem::take(&mut cells[case_at]));
            Ok(())
        })?;
        if !(plain && names_are_text && bases_are_text) {
            return Ok(None);
        }
        well.finish();
        case.finish();
        Ok(Some(ReadIndex {
            path: path.to_path_buf(),
            well,
            case,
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

    /// Go through the reads in the order of the table, a portion at a
    /// time.
    pub fn for_each_portion(&self, mut each: impl FnMut(Portion) -> Result<()>) -> Result<()> {
        let mut at: Option<[usize; 2]> = None;
        let mut first = 0usize;
        for_each_piece(&self.path, &ReadOptions::tsv(), |header, mut cells| {
            let [name_at, bases_at] = *at.get_or_insert_with(|| {
                ["name", "genomic_sequence"].map(|column| {
                    header
                        .iter()
                        .position(|n| n == column)
                        .expect("the column was there when the table was opened")
                })
            });
            let names = std::mem::take(&mut cells[name_at]);
            let bases = std::mem::take(&mut cells[bases_at]);
            drop(cells);
            let reads = first..first + names.len();
            first = reads.end;
            each(Portion {
                reads: Frame::from_columns([
                    ("well", self.well.of(reads.clone())),
                    ("case", self.case.of(reads.clone())),
                    ("name", Column::Str(names)),
                    ("genomic_sequence", Column::Str(bases)),
                ])?,
                expected_errors: self.expected_errors.as_ref().map(|all| &all[reads]),
            })
        })
    }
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
            seen.extend(bases.iter().map(|b| b.to_string()));
            Ok(())
        })
        .unwrap();
        (plate, seen)
    }

    #[test]
    fn a_portion_is_the_part_of_the_whole_table() {
        let lines = [
            "well\tcase\tname\tgenomic_sequence\texpected_errors",
            "2\tD1\tr1\tACGT\t0.5",
            "10\tD2\tr2\tGGCC\t1",
            "2\tD1\tr3\tTTAA\t",
        ];
        let file = table(&lines);
        let (plate, seen) = open(&file);
        assert_eq!(seen, ["ACGT", "GGCC", "TTAA"]);
        let Plate::Portions(index) = plate else {
            panic!("an ordinary table is gone through in portions");
        };
        assert_eq!(index.len(), 3);
        let whole = read_tsv(file.path()).unwrap();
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
    fn a_table_with_a_repeated_name_is_read_whole() {
        let (plate, seen) = open(&table(&[
            "well\tcase\tname\tgenomic_sequence",
            "1\tD1\tr1\tACGT",
            "1\tD1\tr1\tGGCC",
        ]));
        // The bases are passed on all the same.
        assert_eq!(seen, ["ACGT", "GGCC"]);
        assert!(matches!(plate, Plate::Whole(reads) if reads.nrows() == 2));
    }

    #[test]
    fn names_that_are_numbers_are_left_to_the_whole_table() {
        // As numbers 7 and 007 are the same name.
        let (plate, _) = open(&table(&[
            "well\tcase\tname\tgenomic_sequence",
            "1\tD1\t7\tACGT",
            "1\tD1\t007\tGGCC",
        ]));
        assert!(matches!(plate, Plate::Whole(_)));
    }

    #[test]
    fn a_table_without_reads_is_read_whole() {
        let (plate, seen) = open(&table(&["well\tcase\tname\tgenomic_sequence"]));
        assert!(seen.is_empty());
        assert!(matches!(plate, Plate::Whole(reads) if reads.nrows() == 0));
    }
}
