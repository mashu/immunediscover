//! `search heptamer`: locate the recombination-signal heptamer downstream
//! of V alleles and report the alleles as they end in the reads.
//!
//! The alleles are looked for without their last bases, the end of each
//! is taken from the read ([`ends`]), and what the sequence then is
//! follows from its bases alone ([`identity`]): an allele of the database
//! under its own name, or a sequence near one. A read counts once for a
//! sequence, however many alleles of the database led to it.

mod ends;
mod identity;
mod summary;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use self::ends::{Found, Heptamers, InRead, Searched};
use self::identity::{Compared, Identity};
use self::summary::Summed;
pub use self::summary::{SummaryThresholds, RATIO_WITHIN_ALLELE};
use crate::columns;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::compress::read_to_string;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, TablePieces, WriteOptions};
use crate::logging::with_thousands;
use crate::seq::{load_database, reads_input, Allele, Reads};

/// Heptamer sets shipped with the original repository (`heptamers.json`),
/// used when no file is given and none exists in the working directory.
const BUILTIN_HEPTAMERS: &str = r#"{"IGHV":["CACAGTG","CACAATG","CACAGAG","CACGGTG","CACAGCG"],"IGLV":["CACAGTG","CACGGTG","CATGGTG","CACGCTG","CACAGCG","CACAGTA","CATAGTG","CACAATG"],"IGKV":["CACAGTG","CACACTG","CACTGTG","CACGGTG","CACAATG","CACATTG"]}"#;

/// Default heptamer file name, looked up in the working directory.
pub const DEFAULT_HEPTAMER_FILE: &str = "heptamers.json";

#[derive(Debug, Clone)]
pub struct HeptamerParams {
    pub tsv: PathBuf,
    pub fasta: PathBuf,
    pub output: PathBuf,
    pub summary: PathBuf,
    pub json: PathBuf,
    pub chain: String,
    pub max_distance: usize,
    /// Bases at the 5' end of each allele that are not looked at.
    pub trim_begin: usize,
    /// Bases at the 3' end of each allele that are taken from the read.
    pub trim_end: usize,
    pub thresholds: SummaryThresholds,
    /// Use only the first `limit` reads (0 = all).
    pub limit: usize,
}

/// Load `chain -> heptamers` from JSON.
pub fn load_heptamers(path: &Path) -> Result<HashMap<String, Vec<String>>> {
    let text = if path.exists() || path != Path::new(DEFAULT_HEPTAMER_FILE) {
        read_to_string(path)?
    } else {
        info!(
            "{DEFAULT_HEPTAMER_FILE} not found in the working directory; using built-in heptamers"
        );
        BUILTIN_HEPTAMERS.to_string()
    };
    serde_json::from_str(&text).map_err(|e| {
        Error::parse(
            path,
            format!(
                "this is not a list of heptamers ({e}). Expected JSON like {{\"IGHV\": [\"CACAGTG\", \"CACAATG\"]}}"
            ),
        )
    })
}

/// Positions in a read as they are written: the first and the last base,
/// counted from 1.
fn positions((first, end): (usize, usize)) -> String {
    format!("{}:{end}", first + 1)
}

/// What the reads did not say, for the log.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct LeftOut {
    /// Reads with an allele whose end they do not tell.
    without_end: usize,
    /// Reads with a sequence that holds a letter that is no base.
    other_letters: usize,
}

impl LeftOut {
    fn count(&mut self, in_read: &InRead) {
        self.without_end += usize::from(in_read.without_end > 0);
        self.other_letters += usize::from(in_read.other_letters > 0);
    }

    fn messages(&self) -> Vec<String> {
        let mut messages = Vec::new();
        if self.without_end > 0 {
            messages.push(format!(
                "{} reads hold an allele without saying where it ends: no heptamer follows it, \
                 and its last bases are not those of an allele of the database. They are not \
                 counted for it. If they are many, the heptamer of these alleles may be missing \
                 from the list (--heptamers), or differ more from the listed ones than \
                 --max-heptamer-distance allows",
                with_thousands(self.without_end)
            ));
        }
        if self.other_letters > 0 {
            messages.push(format!(
                "{} reads are not counted for a sequence, because its bases up to the heptamer \
                 hold a letter other than A, C, G and T",
                with_thousands(self.other_letters)
            ));
        }
        messages
    }
}

/// The search for the sequences of the reads, and what is known of the
/// sequences met so far.
struct Search<'a> {
    db: &'a [Allele],
    searched: Searched,
    heptamers: Heptamers,
    compared: Compared<'a>,
    /// The identity of every sequence met, by its bases as they lie in
    /// the read.
    identities: HashMap<String, Identity>,
    left_out: LeftOut,
}

impl Search<'_> {
    /// The rows of the table of reads for a portion of the reads, whose
    /// first read is number `first` of the table: one row per read and
    /// sequence, in the order of the reads.
    fn rows_of(&mut self, table: &Reads, first: usize, reads: &[String]) -> Result<Frame> {
        let per_read: Vec<InRead> = reads
            .par_iter()
            .map(|read| self.searched.in_read(self.db, &self.heptamers, read))
            .collect();
        let shown: Vec<(usize, &str, &Found)> = per_read
            .iter()
            .enumerate()
            .flat_map(|(row, in_read)| {
                let read = reads[row].as_str();
                in_read
                    .found
                    .iter()
                    .map(move |found| (first + row, &read[found.span.0..found.span.1], found))
            })
            .collect();
        // What each sequence is, worked out once for the sequences not
        // met before.
        let mut unseen = HashSet::new();
        let new: Vec<(&str, usize)> = shown
            .iter()
            .filter(|(_, bases, _)| !self.identities.contains_key(*bases) && unseen.insert(*bases))
            .map(|&(_, bases, found)| (bases, found.pattern))
            .collect();
        let identified: Vec<Identity> = new
            .par_iter()
            .map(|&(bases, pattern)| {
                self.compared
                    .identify(bases, self.searched.found_by(pattern))
            })
            .collect();
        for ((bases, _), identity) in new.into_iter().zip(identified) {
            self.identities.insert(bases.to_string(), identity);
        }
        per_read
            .iter()
            .for_each(|in_read| self.left_out.count(in_read));

        let identity = |bases: &str| self.identities[bases];
        let nearest = |bases: &str| &self.db[identity(bases).allele];
        let sequences: Vec<String> = shown
            .iter()
            .map(|(_, bases, _)| self.compared.whole(bases, identity(bases)))
            .collect();
        Frame::from_columns([
            (
                "well",
                Column::from_strings(shown.iter().map(|(read, ..)| &*table.well[*read])),
            ),
            (
                "case",
                Column::from_strings(shown.iter().map(|(read, ..)| &*table.case[*read])),
            ),
            (
                "db_name",
                Column::from_strings(
                    shown
                        .iter()
                        .map(|(_, bases, _)| nearest(bases).name.as_str()),
                ),
            ),
            (
                "full_match",
                Column::from_strings(shown.iter().map(|(.., found)| positions(found.span))),
            ),
            (
                "trimmed_match",
                Column::from_strings(shown.iter().map(|(.., found)| positions(found.searched))),
            ),
            (
                "db_length",
                Column::from_ints(
                    shown
                        .iter()
                        .map(|(_, bases, _)| nearest(bases).sequence.len() as i64),
                ),
            ),
            (
                "full_length",
                Column::from_ints(sequences.iter().map(|s| s.len() as i64)),
            ),
            (
                "sequence",
                Column::from_strings(sequences.iter().map(String::as_str)),
            ),
            (
                "heptamer",
                Column::from_strings(shown.iter().map(|(.., found)| {
                    found
                        .heptamer
                        .map(|bases| String::from_utf8_lossy(&bases).into_owned())
                        .unwrap_or_default()
                })),
            ),
            (
                "expected_errors",
                Column::Float(
                    shown
                        .iter()
                        .map(|(read, ..)| table.expected_errors.as_ref().and_then(|e| e[*read]))
                        .collect(),
                ),
            ),
        ])
    }
}

/// Run the command.
pub fn run(params: &HeptamerParams) -> Result<()> {
    inputs::check(&[
        reads_input(&params.tsv),
        Input::fasta(&params.fasta, "known alleles"),
    ])?;
    inputs::check_output(&params.output, &[&params.tsv, &params.fasta])?;
    inputs::check_output(
        &params.summary,
        &[&params.tsv, &params.fasta, &params.output],
    )?;
    info!("Heptamer search");
    // What is looked for is checked before the reads are read.
    let db = load_database(&params.fasta)?;
    let all = load_heptamers(&params.json)?;
    let listed = all.get(&params.chain).ok_or_else(|| {
        let mut chains: Vec<&str> = all.keys().map(String::as_str).collect();
        chains.sort_unstable();
        Error::invalid(format!(
            "{} lists no heptamers for the chain {}; it has: {}",
            params.json.display(),
            params.chain,
            chains.join(", ")
        ))
    })?;
    let heptamers = Heptamers::new(listed, params.max_distance, &params.json, &params.chain)?;
    let searched = Searched::of(&db, params.trim_begin, params.trim_end, &params.fasta)?;
    for message in searched.messages(&db) {
        info!("{message}");
    }
    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;

    let mut search = Search {
        db: &db,
        searched,
        heptamers,
        compared: Compared::new(&db, params.trim_begin),
        identities: HashMap::new(),
        left_out: LeftOut::default(),
    };
    // The table with one row per read is written as the reads are gone
    // through, and summed up on the way.
    let output = always_gz(&params.output);
    let mut per_read = TablePieces::create(&output, WriteOptions::tsv_gz())?;
    let mut summed = Summed::default();
    let mut written = false;
    let mut write = |hits: &Frame| -> Result<()> {
        per_read.write(&columns::published(
            hits,
            &[("db_name", columns::NEAREST_ALLELE)],
            &[],
        )?)
    };
    table.for_each_portion(|first, reads| {
        let hits = search.rows_of(&table, first, reads)?;
        if hits.nrows() > 0 {
            write(&hits)?;
            written = true;
            summed.add(&hits)?;
        }
        Ok(())
    })?;
    if !written {
        // A table without rows still has its columns.
        write(&search.rows_of(&table, 0, &[])?)?;
    }
    per_read.finish()?;
    for message in search.left_out.messages() {
        info!("{message}");
    }
    info!("Heptamer search results saved to {}", output.display());

    let summary = summed.summary(&db, &params.thresholds)?;
    write_tsv(&params.summary, &summary)?;
    info!("Heptamer summary saved to {}", params.summary.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate of reads, one per line: `well case sequence`.
    fn reads(lines: &[&str]) -> (tempfile::NamedTempFile, Reads) {
        use std::io::Write;
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tcase\tname\tgenomic_sequence\texpected_errors").unwrap();
        for (number, line) in lines.iter().enumerate() {
            let cells: Vec<&str> = line.split(' ').collect();
            writeln!(
                file,
                "{}\t{}\tr{number}\t{}\t0.{number}",
                cells[0], cells[1], cells[2]
            )
            .unwrap();
        }
        let table = Reads::open(file.path(), None).unwrap();
        (file, table)
    }

    /// The table of reads of a search for `db` without `ignore` bases at
    /// the start and the end of every allele.
    fn hits(db: &[Allele], ignore: (usize, usize), lines: &[&str]) -> (Frame, LeftOut) {
        let (file, table) = reads(lines);
        let listed = ["CACAGTG".to_string(), "CACAATG".to_string()];
        let mut search = Search {
            db,
            searched: Searched::of(db, ignore.0, ignore.1, Path::new("db.fasta")).unwrap(),
            heptamers: Heptamers::new(&listed, 1, Path::new("heptamers.json"), "IGHV").unwrap(),
            compared: Compared::new(db, ignore.0),
            identities: HashMap::new(),
            left_out: LeftOut::default(),
        };
        let mut pieces = Vec::new();
        table
            .for_each_portion(|first, reads| {
                pieces.push(search.rows_of(&table, first, reads)?);
                Ok(())
            })
            .unwrap();
        drop(file);
        (Frame::vcat(pieces).unwrap(), search.left_out)
    }

    fn text(hits: &Frame, column: &str) -> Vec<String> {
        hits.column(column)
            .unwrap()
            .iter()
            .map(|cell| cell.julia_string())
            .collect()
    }

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHV1-1*01", "GGGGTTTTAAAACC"),
            Allele::new("IGHV2-2*01", "ACGTACGGACGTAA"),
            // As the first, with other last bases.
            Allele::new("IGHV1-1*02", "GGGGTTTTAAAAGT"),
        ]
    }

    #[test]
    fn rows_are_in_the_order_of_the_reads_and_hold_the_allele_up_to_the_heptamer() {
        let (hits, left_out) = hits(
            &db(),
            (2, 2),
            &[
                // The second allele, heptamer two bases after its end.
                "1 D1 TTACGTACGGACGTAAGGCACAGTGTT",
                // The first allele and no heptamer.
                "1 D1 CCGGGGTTTTAAAACCTTTT",
                // The third allele, with a heptamer at once. It is found
                // by the shortened form it shares with the first.
                "2 D2 GGGGTTTTAAAAGTCACAGTGA",
                // An end that no allele has, and no heptamer.
                "2 D2 GGGGTTTTAAAATATTTTTTTTTTT",
            ],
        );
        assert_eq!(
            text(&hits, "db_name"),
            ["IGHV2-2*01", "IGHV1-1*01", "IGHV1-1*02"]
        );
        assert_eq!(text(&hits, "well"), ["1", "1", "2"]);
        assert_eq!(text(&hits, "heptamer"), ["CACAGTG", "", "CACAGTG"]);
        // The bases that were not looked at are those of the nearest
        // allele; after them the read, up to the heptamer.
        assert_eq!(
            text(&hits, "sequence"),
            ["ACGTACGGACGTAAGG", "GGGGTTTTAAAACC", "GGGGTTTTAAAAGT"]
        );
        // Where the part that was read lies, and the shortened allele.
        assert_eq!(text(&hits, "full_match"), ["5:18", "5:16", "3:14"]);
        assert_eq!(text(&hits, "trimmed_match"), ["5:14", "5:14", "3:12"]);
        assert_eq!(text(&hits, "db_length"), ["14"; 3]);
        assert_eq!(text(&hits, "full_length"), ["16", "14", "14"]);
        assert_eq!(
            hits.floats("expected_errors").unwrap(),
            [Some(0.0), Some(0.1), Some(0.2)]
        );
        assert_eq!(
            left_out,
            LeftOut {
                without_end: 1,
                other_letters: 0
            }
        );
        assert_eq!(left_out.messages().len(), 1);
    }

    #[test]
    fn a_search_without_hits_gives_a_table_without_rows() {
        let (hits, left_out) = hits(&db(), (0, 0), &["1 D1 ACACACACACACACACAC"]);
        assert_eq!(hits.nrows(), 0);
        assert!(hits.has_column("heptamer"));
        assert!(left_out.messages().is_empty());
    }

    #[test]
    fn a_read_counts_once_for_a_sequence() {
        // The same gene twice in one read.
        let (hits, _) = hits(
            &db(),
            (0, 2),
            &["1 D1 TTGGGGTTTTAAAACCCACAGTGTTTTGGGGTTTTAAAACCCACAGTGTT"],
        );
        assert_eq!(text(&hits, "db_name"), ["IGHV1-1*01"]);
        assert_eq!(text(&hits, "full_match"), ["3:16"]);
    }
}
