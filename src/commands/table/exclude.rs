//! `table exclude`: take rows out of a table, and keep them in a second
//! table when one is named.
//!
//! A row is excluded when its donor or its allele is one of those named,
//! or when its sequence is a sequence of a FASTA file, is part of one, or
//! holds one. Sequences are compared as sequences: capital and small
//! letters are the same base. A row without a sequence is none of the
//! file and stays. The table is read and written piece by piece, so a
//! table of reads is never held whole, and every cell is written as it
//! was read.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::path::{Path, PathBuf};

use memchr::memmem;

use super::common::{same_file, split_list};
use crate::columns::DONOR;
use crate::commands::fasta::records::{self, name_and_rest};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::bgzf;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{
    column_names, for_each_piece, BlockedTable, ReadOptions, TablePieces, WriteOptions,
};
use crate::logging::{counted, with_thousands};
use crate::seq::Allele;

pub struct ExcludeParams {
    pub input: PathBuf,
    /// Where the rows that stay are written.
    pub output: PathBuf,
    /// Where the rows that are taken out are written, if anywhere.
    pub excluded: Option<PathBuf>,
    pub donors: Vec<String>,
    pub alleles: Vec<String>,
    pub fasta: Option<PathBuf>,
    pub name_column: String,
    /// The column with the sequences; several, comma-separated, hold a
    /// sequence in parts that are joined in the order given.
    pub sequence_column: String,
}

/// `rows` in a message: "1 row", "1,295 rows".
fn rows_in_words(rows: usize) -> String {
    match rows {
        1 => "1 row".to_string(),
        rows => format!("{} rows", with_thousands(rows)),
    }
}

/// The names given with `--donors` or `--alleles`, each with the rows it
/// took out.
struct Named {
    what: &'static str,
    /// In the order they were given, for the messages.
    order: Vec<String>,
    rows: HashMap<String, usize>,
}

impl Named {
    fn new(what: &'static str, names: &[String]) -> Self {
        let mut order = Vec::new();
        let mut rows = HashMap::new();
        for name in names.iter().filter(|name| !name.is_empty()) {
            if rows.insert(name.clone(), 0).is_none() {
                order.push(name.clone());
            }
        }
        Named { what, order, rows }
    }

    fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// Whether `cell` is one of the names; counted if so.
    fn has(&mut self, cell: Option<&str>) -> bool {
        match cell.and_then(|name| self.rows.get_mut(name)) {
            Some(rows) => {
                *rows += 1;
                true
            }
            None => false,
        }
    }

    fn report(&self) {
        for name in &self.order {
            match self.rows.get(name).copied().unwrap_or(0) {
                0 => info!("{} {name} is not in the table", self.what),
                rows => info!("{} {name}: {} excluded", self.what, rows_in_words(rows)),
            }
        }
    }
}

/// How the sequence of a row stands to a sequence of the FASTA file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Relation {
    Same,
    PartOf,
    Holds,
}

impl Relation {
    /// How `sequence` stands to `known`, if the one is the other or holds
    /// it. Both are written in capitals.
    fn of(sequence: &str, known: &str) -> Option<Relation> {
        if sequence == known {
            Some(Relation::Same)
        } else if memmem::find(known.as_bytes(), sequence.as_bytes()).is_some() {
            Some(Relation::PartOf)
        } else if memmem::find(sequence.as_bytes(), known.as_bytes()).is_some() {
            Some(Relation::Holds)
        } else {
            None
        }
    }

    fn in_words(self) -> &'static str {
        match self {
            Relation::Same => "the same as",
            Relation::PartOf => "part of",
            Relation::Holds => "longer than, and holds,",
        }
    }
}

/// `sequence` in capitals: small letters are the same bases.
fn in_capitals(sequence: &str) -> Cow<'_, str> {
    if sequence.bytes().any(|letter| letter.is_ascii_lowercase()) {
        Cow::Owned(sequence.to_ascii_uppercase())
    } else {
        Cow::Borrowed(sequence)
    }
}

/// What the FASTA file says of one sequence of the table.
#[derive(Default)]
struct Verdict {
    /// The sequences of the file that it is, is part of, or holds, each
    /// by its place in the file.
    found: Vec<(Relation, usize)>,
    /// The names it has in the table of which the verdict was said.
    said_for: HashSet<String>,
}

/// The sequences of a FASTA file, and what was found of them in the table.
struct Known {
    alleles: Vec<Allele>,
    names: HashSet<String>,
    /// Every sequence of the table is judged once, in capitals.
    judged: HashMap<String, Verdict>,
    same_name: usize,
    other_name: usize,
    name_only: usize,
    rows: usize,
    without_sequence: usize,
}

impl Known {
    fn new(alleles: Vec<Allele>) -> Self {
        let names = alleles.iter().map(|allele| allele.name.clone()).collect();
        Known {
            alleles,
            names,
            judged: HashMap::new(),
            same_name: 0,
            other_name: 0,
            name_only: 0,
            rows: 0,
            without_sequence: 0,
        }
    }

    /// Whether the sequence of a row is one of the file, part of one, or
    /// holds one. A row without a sequence is none of them.
    fn has(&mut self, name: &str, sequence: Option<&str>) -> bool {
        let Some(sequence) = sequence else {
            self.without_sequence += 1;
            return false;
        };
        let sequence = in_capitals(sequence);
        if !self.judged.contains_key(sequence.as_ref()) {
            let found = self
                .alleles
                .iter()
                .enumerate()
                .filter_map(|(at, allele)| {
                    Relation::of(&sequence, &allele.sequence).map(|relation| (relation, at))
                })
                .collect();
            self.judged.insert(
                sequence.to_string(),
                Verdict {
                    found,
                    said_for: HashSet::new(),
                },
            );
        }
        let Some(verdict) = self.judged.get_mut(sequence.as_ref()) else {
            return false;
        };
        let excluded = !verdict.found.is_empty();
        if excluded {
            self.rows += 1;
        }
        // What is found is said once for every name the sequence has in
        // the table.
        if verdict.said_for.contains(name) {
            return excluded;
        }
        verdict.said_for.insert(name.to_string());
        let allele_of_row = name_and_rest(name).0;
        if !excluded {
            if self.names.contains(allele_of_row) {
                self.name_only += 1;
                info!("Kept {name}: the FASTA file has this name, but with another sequence");
            }
            return false;
        }
        let mut under_its_name = false;
        for (relation, at) in &verdict.found {
            let Some(known) = self.alleles.get(*at) else {
                continue;
            };
            let names_agree = known.name == allele_of_row;
            under_its_name |= names_agree;
            info!(
                "Removed {name}: its sequence is {} {} ({})",
                relation.in_words(),
                known.name,
                if names_agree {
                    "the names agree"
                } else {
                    "the names differ"
                }
            );
        }
        if under_its_name {
            self.same_name += 1;
        } else {
            self.other_name += 1;
        }
        true
    }

    fn report(&self, all_rows: usize, sequence_column: &str) {
        info!(
            "{} of {} removed: {} found in the FASTA file, {} under the same name and {} under another name",
            with_thousands(self.rows),
            rows_in_words(all_rows),
            counted(self.same_name + self.other_name, "sequence", "sequences"),
            self.same_name,
            self.other_name
        );
        if self.name_only > 0 {
            info!(
                "Sequences kept although the FASTA file has their name, with another sequence: {}",
                self.name_only
            );
        }
        if self.without_sequence > 0 {
            info!(
                "{} nothing in the column '{sequence_column}'. A row without a sequence is no sequence of the FASTA file, so {} kept",
                match self.without_sequence {
                    1 => "1 row has".to_string(),
                    rows => format!("{} rows have", with_thousands(rows)),
                },
                if self.without_sequence == 1 { "it is" } else { "they are" }
            );
        }
    }
}

/// How a table is packed. The tables that are written are packed as the
/// table that is read: a table in blocked gzip (a table of reads) stays
/// one, with its index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Packing {
    Blocked,
    Gzip,
}

impl Packing {
    /// How the file `path` is packed.
    fn of(path: &Path) -> Result<Packing> {
        let mut start = [0u8; 18];
        let mut file = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
        let mut got = 0;
        while let Some(free) = start.get_mut(got..).filter(|free| !free.is_empty()) {
            match file.read(free).map_err(|e| Error::io(path, e))? {
                0 => break,
                n => got += n,
            }
        }
        let read = start.get(..got).unwrap_or(&start);
        Ok(if bgzf::is_bgzf(read) {
            Packing::Blocked
        } else {
            Packing::Gzip
        })
    }
}

/// A table written piece by piece.
enum Written {
    Blocked(BlockedTable),
    Gzip(TablePieces),
}

impl Written {
    fn create(path: &Path, packing: Packing) -> Result<Self> {
        Ok(match packing {
            Packing::Blocked => Written::Blocked(BlockedTable::create(path)?),
            Packing::Gzip => Written::Gzip(TablePieces::create(path, WriteOptions::tsv_gz())?),
        })
    }

    fn write(&mut self, rows: &Frame) -> Result<()> {
        match self {
            Written::Blocked(table) => table.write(rows),
            Written::Gzip(table) => table.write(rows),
        }
    }

    fn finish(self) -> Result<()> {
        match self {
            Written::Blocked(table) => table.finish(),
            Written::Gzip(table) => table.finish(),
        }
    }
}

/// Where the columns stand that the command looks at; `None` for a
/// column it does not need.
struct Places {
    donor: Option<usize>,
    name: Option<usize>,
    /// The columns that hold the parts of the sequence, in their order;
    /// none when no FASTA file is given.
    sequence: Vec<usize>,
}

impl Places {
    /// The places of the columns in the table `input`, each looked for
    /// only when what is asked for needs it.
    fn of(
        params: &ExcludeParams,
        sequence_columns: &[String],
        donors: &Named,
        alleles: &Named,
    ) -> Result<Self> {
        let names = column_names(&params.input)?;
        let place = |column: &str, needed: bool| -> Result<Option<usize>> {
            if !needed {
                return Ok(None);
            }
            match names.iter().position(|name| name == column) {
                Some(at) => Ok(Some(at)),
                None => Err(Error::MissingColumn {
                    file: Some(params.input.display().to_string()),
                    column: column.to_string(),
                    available: names.clone(),
                }),
            }
        };
        let by_sequence = params.fasta.is_some();
        Ok(Places {
            donor: place(DONOR, !donors.is_empty())?,
            name: place(&params.name_column, !alleles.is_empty() || by_sequence)?,
            sequence: sequence_columns
                .iter()
                .filter_map(|column| place(column, by_sequence).transpose())
                .collect::<Result<_>>()?,
        })
    }
}

pub fn run(params: &ExcludeParams) -> Result<()> {
    let mut donors = Named::new("Donor", &params.donors);
    let mut alleles = Named::new("Allele", &params.alleles);
    if donors.is_empty() && alleles.is_empty() && params.fasta.is_none() {
        return Err(Error::settings(
            "Nothing to exclude: name donors with --donors, alleles with --alleles, or give a FASTA file of sequences with --fasta",
        ));
    }
    let sequence_columns = split_list(&params.sequence_column);
    let mut columns: Vec<&str> = Vec::new();
    if !donors.is_empty() {
        columns.push(DONOR);
    }
    if !alleles.is_empty() || params.fasta.is_some() {
        columns.push(&params.name_column);
    }
    if params.fasta.is_some() {
        columns.extend(sequence_columns.iter().map(String::as_str));
    }
    let mut checked = vec![Input::table(&params.input, "table")
        .columns(&columns)
        .may_be_empty()];
    if let Some(fasta) = &params.fasta {
        checked.push(Input::fasta(fasta, "sequences to exclude").may_be_empty());
    }
    inputs::check(&checked)?;
    let mut read: Vec<&Path> = vec![&params.input];
    read.extend(params.fasta.as_deref());
    // The files that are written count, not the names that were given:
    // `.gz` is added to both, and `t.tsv` then names the table `t.tsv.gz`.
    let kept_path = always_gz(&params.output);
    let excluded_path = params.excluded.as_deref().map(always_gz);
    inputs::check_result_file(&kept_path, &read)?;
    if let Some(excluded) = &excluded_path {
        inputs::check_result_file(excluded, &read)?;
        if same_file(excluded, &kept_path) {
            return Err(Error::Inputs {
                problems: vec![format!(
                    "{} (--excluded): this is also the file the rows that stay are written to; give the two tables different names",
                    excluded.display()
                )],
                misplaced: false,
            });
        }
    }
    inputs::check_output_gz(&params.output, &read)?;
    if let Some(excluded) = &params.excluded {
        read.push(&params.output);
        inputs::check_output_gz(excluded, &read)?;
    }
    // The indexes of the two tables, which are written when the table
    // that is read is in blocked gzip.
    for table in std::iter::once(&kept_path).chain(&excluded_path) {
        inputs::check_written(&BlockedTable::index_path(table))?;
    }

    // Everything that can be wrong with what is read is found before a
    // file is written: the columns, and the sequences of the FASTA file.
    let places = Places::of(params, &sequence_columns, &donors, &alleles)?;
    let mut known = match &params.fasta {
        Some(fasta) => Some(Known::new(records::alleles(fasta)?)),
        None => None,
    };
    let packing = Packing::of(&params.input)?;
    let mut kept = Written::create(&kept_path, packing)?;
    let mut excluded = match &excluded_path {
        Some(path) => Some(Written::create(path, packing)?),
        None => None,
    };

    let (mut all_rows, mut out_rows, mut pieces) = (0usize, 0usize, 0usize);
    // The cells come as the text they are, and are written as that.
    for_each_piece(&params.input, &ReadOptions::tsv(), |names, cells| {
        let rows = cells.first().map_or(0, Vec::len);
        let cell = |column: Option<usize>, row: usize| -> Option<&str> {
            cells.get(column?)?.get(row)?.as_deref()
        };
        // Every row is asked every question, so that each donor, allele
        // and sequence is counted with all its rows.
        let mut out = Vec::with_capacity(rows);
        let mut sequence = String::new();
        for row in 0..rows {
            let by_donor = donors.has(cell(places.donor, row));
            let by_allele = alleles.has(cell(places.name, row));
            // The parts of a sequence are joined in the order given; an
            // empty part adds nothing, as in `table to-fasta` and
            // `search genome`. A row without any part has no sequence.
            sequence.clear();
            sequence.extend(places.sequence.iter().filter_map(|&at| cell(Some(at), row)));
            let by_sequence = known.as_mut().is_some_and(|known| {
                known.has(
                    cell(places.name, row).unwrap_or(""),
                    (!sequence.is_empty()).then_some(sequence.as_str()),
                )
            });
            out.push(by_donor || by_allele || by_sequence);
        }
        all_rows += rows;
        out_rows += out.iter().filter(|out| **out).count();
        pieces += 1;
        let piece = Frame::from_columns(
            names
                .iter()
                .cloned()
                .zip(cells.into_iter().map(Column::Str)),
        )?;
        let stays: Vec<bool> = out.iter().map(|out| !out).collect();
        kept.write(&piece.filter(&stays))?;
        if let Some(excluded) = excluded.as_mut() {
            excluded.write(&piece.filter(&out))?;
        }
        Ok(())
    })?;
    if pieces == 0 {
        // A table without rows: both tables get its columns.
        let empty = Frame::from_columns(
            column_names(&params.input)?
                .into_iter()
                .map(|name| (name, Column::Str(Vec::new()))),
        )?;
        kept.write(&empty)?;
        if let Some(excluded) = excluded.as_mut() {
            excluded.write(&empty)?;
        }
    }
    kept.finish()?;
    if let Some(excluded) = excluded {
        excluded.finish()?;
    }

    donors.report();
    alleles.report();
    if let Some(known) = &known {
        known.report(all_rows, &params.sequence_column);
    }
    info!(
        "{} of {} excluded, {} kept: {}",
        with_thousands(out_rows),
        rows_in_words(all_rows),
        with_thousands(all_rows - out_rows),
        kept_path.display()
    );
    if let Some(path) = &excluded_path {
        info!("The excluded rows: {}", path.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_sequence_is_another_is_part_of_it_or_holds_it() {
        assert_eq!(Relation::of("ACGT", "ACGT"), Some(Relation::Same));
        assert_eq!(Relation::of("CG", "ACGT"), Some(Relation::PartOf));
        assert_eq!(Relation::of("TACGTA", "ACGT"), Some(Relation::Holds));
        assert_eq!(Relation::of("ACGA", "ACGT"), None);
        // The same length and another letter: neither holds the other.
        assert_eq!(Relation::of("AAAA", "AAAT"), None);
    }

    /// The letters `acgt` are the bases `ACGT`: a row is excluded by its
    /// sequence however it is written, and a row without a sequence is no
    /// sequence of the file.
    #[test]
    fn sequences_are_compared_as_sequences() {
        let mut known = Known::new(vec![
            Allele::new("A*01", "ACGTACGT"),
            Allele::new("B*01", "GGGG"),
        ]);
        assert!(known.has("A*01", Some("acgtacgt")));
        assert!(known.has("A*01", Some("ACGTACGT")));
        assert!(known.has("x", Some("AcGtAcGt")));
        assert!(known.has("part", Some("gtac")));
        assert!(known.has("longer", Some("ttggggtt")));
        assert!(!known.has("other", Some("TTTT")));
        assert!(!known.has("B*01", Some("CCCC")));
        assert!(!known.has("none", None));
        assert!(!known.has("none", None));
        // Five rows have a sequence of the file. The first three hold
        // one sequence, written in three ways, under two names.
        assert_eq!(known.rows, 5);
        assert_eq!(known.without_sequence, 2);
        assert_eq!(known.judged.len(), 5);
        assert_eq!((known.same_name, known.other_name), (1, 3));
        assert_eq!(known.name_only, 1);
    }

    #[test]
    fn a_name_is_counted_with_the_rows_it_took_out() {
        let names = [
            "D2".to_string(),
            String::new(),
            "D9".to_string(),
            "D2".to_string(),
        ];
        let mut donors = Named::new("Donor", &names);
        assert_eq!(donors.order, ["D2", "D9"]);
        assert!(donors.has(Some("D2")));
        assert!(donors.has(Some("D2")));
        assert!(!donors.has(Some("d2")));
        assert!(!donors.has(None));
        assert_eq!(donors.rows.get("D2"), Some(&2));
        assert_eq!(donors.rows.get("D9"), Some(&0));
        assert!(Named::new("Allele", &[]).is_empty());
    }
}
