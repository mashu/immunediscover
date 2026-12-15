//! `table exclude`: take rows out of a table, and keep them in a second
//! table when one is named.
//!
//! A row is excluded when its donor or its allele is one of those named,
//! or when its sequence contains, or is contained in, a sequence of a
//! FASTA file. The table is read and written piece by piece, so a table
//! of reads is never held whole, and every cell is written as it was
//! read.

use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::path::{Path, PathBuf};

use memchr::memmem;

use super::common::{check_result, same_file, split_list};
use crate::columns::CASE;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::bgzf;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{
    column_names, for_each_piece, BlockedTable, ReadOptions, TablePieces, WriteOptions,
};
use crate::logging::with_thousands;
use crate::seq::{load_database, Allele};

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
            match self.rows[name] {
                0 => info!("{} {name} is not in the table", self.what),
                1 => info!("{} {name}: 1 row excluded", self.what),
                rows => info!(
                    "{} {name}: {} rows excluded",
                    self.what,
                    with_thousands(rows)
                ),
            }
        }
    }
}

/// The sequences of a FASTA file, and what was found of them in the table.
struct Known {
    alleles: Vec<Allele>,
    names: HashSet<String>,
    /// Every distinct name and sequence of the table is judged once, in
    /// the order of the table.
    judged: HashSet<(String, String)>,
    discard: HashSet<String>,
    same_name: usize,
    other_name: usize,
    name_only: usize,
    rows: usize,
}

fn first_word(name: &str) -> &str {
    name.split_whitespace().next().unwrap_or("")
}

impl Known {
    fn new(alleles: Vec<Allele>) -> Self {
        let names = alleles
            .iter()
            .map(|allele| first_word(&allele.name).to_string())
            .collect();
        Known {
            alleles,
            names,
            judged: HashSet::new(),
            discard: HashSet::new(),
            same_name: 0,
            other_name: 0,
            name_only: 0,
            rows: 0,
        }
    }

    /// Whether the sequence of a row is one of the file, part of one, or
    /// holds one.
    fn has(&mut self, name: &str, sequence: &str) -> bool {
        if self.judged.insert((name.to_string(), sequence.to_string())) {
            self.judge(name, sequence);
        }
        let found = self.discard.contains(sequence);
        if found {
            self.rows += 1;
        }
        found
    }

    fn judge(&mut self, name: &str, sequence: &str) {
        let found: Vec<(&str, &str)> = self
            .alleles
            .iter()
            .filter_map(|allele| {
                let how = if allele.sequence == sequence {
                    "the same as"
                } else if memmem::find(allele.sequence.as_bytes(), sequence.as_bytes()).is_some() {
                    "part of"
                } else if memmem::find(sequence.as_bytes(), allele.sequence.as_bytes()).is_some() {
                    "longer than, and holds,"
                } else {
                    return None;
                };
                Some((how, allele.name.as_str()))
            })
            .collect();
        if found.is_empty() {
            if self.names.contains(first_word(name)) {
                self.name_only += 1;
                info!("Kept {name}: the FASTA file has this name, but with another sequence");
            }
            return;
        }
        let by_name = found
            .iter()
            .any(|(_, known)| first_word(known) == first_word(name));
        if by_name {
            self.same_name += 1;
        } else {
            self.other_name += 1;
        }
        for (how, known) in &found {
            let names_agree = if first_word(known) == first_word(name) {
                "the names agree"
            } else {
                "the names differ"
            };
            info!("Removed {name}: its sequence is {how} {known} ({names_agree})");
        }
        self.discard.insert(sequence.to_string());
    }

    fn report(&self, all_rows: usize) {
        info!(
            "{} of {} rows removed: {} sequences found in the FASTA file, {} under the same name and {} under another name",
            self.rows,
            all_rows,
            self.same_name + self.other_name,
            self.same_name,
            self.other_name
        );
        if self.name_only > 0 {
            info!(
                "Sequences kept although the FASTA file has their name, with another sequence: {}",
                self.name_only
            );
        }
    }
}

/// A table written piece by piece, in the way its source was written: a
/// table in blocked gzip (a table of reads) stays one, with its index.
enum Written {
    Blocked(BlockedTable),
    Plain(TablePieces),
}

impl Written {
    fn create(path: &Path, blocked: bool) -> Result<Self> {
        Ok(if blocked {
            Written::Blocked(BlockedTable::create(path)?)
        } else {
            Written::Plain(TablePieces::create(path, WriteOptions::tsv_gz())?)
        })
    }

    fn write(&mut self, rows: &Frame) -> Result<()> {
        match self {
            Written::Blocked(table) => table.write(rows),
            Written::Plain(table) => table.write(rows),
        }
    }

    fn finish(self) -> Result<()> {
        match self {
            Written::Blocked(table) => table.finish(),
            Written::Plain(table) => table.finish(),
        }
    }
}

/// Whether the file is blocked gzip.
fn is_blocked(path: &Path) -> Result<bool> {
    let mut start = [0u8; 18];
    let mut file = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
    let mut got = 0;
    while got < start.len() {
        match file
            .read(&mut start[got..])
            .map_err(|e| Error::io(path, e))?
        {
            0 => break,
            n => got += n,
        }
    }
    Ok(bgzf::is_bgzf(&start[..got]))
}

fn rows_text(rows: usize) -> String {
    match rows {
        1 => "1 row".to_string(),
        rows => format!("{} rows", with_thousands(rows)),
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
        columns.push(CASE);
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
    check_result(&kept_path, &read)?;
    if let Some(excluded) = &excluded_path {
        check_result(excluded, &read)?;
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

    info!("Exclude");
    let mut known = match &params.fasta {
        Some(fasta) => Some(Known::new(load_database(fasta)?)),
        None => None,
    };
    let blocked = is_blocked(&params.input)?;
    let mut kept = Written::create(&kept_path, blocked)?;
    let mut excluded = match &excluded_path {
        Some(path) => Some(Written::create(path, blocked)?),
        None => None,
    };

    let (mut all_rows, mut out_rows, mut pieces) = (0usize, 0usize, 0usize);
    // The cells come as the text they are, and are written as that.
    for_each_piece(&params.input, &ReadOptions::tsv(), |names, cells| {
        let at = |column: &str| {
            names
                .iter()
                .position(|name| name == column)
                .ok_or_else(|| Error::invalid(format!("The table has no column '{column}'")))
        };
        let rows = cells.first().map_or(0, Vec::len);
        let mut out = vec![false; rows];
        if !donors.is_empty() {
            let case = &cells[at(CASE)?];
            for (row, out) in out.iter_mut().enumerate() {
                *out |= donors.has(case[row].as_deref());
            }
        }
        if !alleles.is_empty() {
            let name = &cells[at(&params.name_column)?];
            for (row, out) in out.iter_mut().enumerate() {
                *out |= alleles.has(name[row].as_deref());
            }
        }
        if let Some(known) = known.as_mut() {
            let name = &cells[at(&params.name_column)?];
            let parts = sequence_columns
                .iter()
                .map(|column| at(column).map(|at| &cells[at]))
                .collect::<Result<Vec<_>>>()?;
            let mut sequence = String::new();
            for (row, out) in out.iter_mut().enumerate() {
                // The parts of a sequence are joined; an empty part adds
                // nothing, as in `table to-fasta` and `search genome`.
                sequence.clear();
                sequence.extend(parts.iter().filter_map(|part| part[row].as_deref()));
                if sequence.is_empty() {
                    return Err(Error::invalid(format!(
                        "Column '{}' has an empty value",
                        params.sequence_column
                    )));
                }
                *out |= known.has(name[row].as_deref().unwrap_or(""), &sequence);
            }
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
        known.report(all_rows);
    }
    info!(
        "{} of {} excluded, {} kept: {}",
        with_thousands(out_rows),
        rows_text(all_rows),
        with_thousands(all_rows - out_rows),
        kept_path.display()
    );
    if let Some(path) = &excluded_path {
        info!("The excluded rows: {}", path.display());
    }
    Ok(())
}
