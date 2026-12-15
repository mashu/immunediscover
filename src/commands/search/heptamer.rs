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

pub use self::ends::HEPTAMER_LENGTH;
use self::ends::{Found, Heptamers, InRead, Shortened};
use self::identity::{Compared, Identity};
use self::summary::Summed;
pub use self::summary::{SummaryThresholds, RATIO_WITHIN_ALLELE};
use super::LeftOut;
use crate::columns;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::compress::read_to_string;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, TablePieces, WriteOptions};
use crate::logging::with_thousands;
use crate::seq::dna::other_letter;
use crate::seq::{load_database, reads_input, Allele, Reads};
use crate::{info, warn};

/// The heptamers that are used when no file is given and none named
/// `heptamers.json` exists in the working directory: those that end the V
/// genes of the three human immunoglobulin loci.
const BUILTIN_HEPTAMERS: &str = r#"{"IGHV":["CACAGTG","CACAATG","CACAGAG","CACGGTG","CACAGCG"],"IGLV":["CACAGTG","CACGGTG","CATGGTG","CACGCTG","CACAGCG","CACAGTA","CATAGTG","CACAATG"],"IGKV":["CACAGTG","CACACTG","CACTGTG","CACGGTG","CACAATG","CACATTG"]}"#;

/// Default heptamer file name, looked up in the working directory.
pub const DEFAULT_HEPTAMER_FILE: &str = "heptamers.json";

#[derive(Debug, Clone)]
pub struct HeptamerParams {
    /// The reads of the plate (`<READS>`).
    pub reads: PathBuf,
    /// The V alleles of the database (`<ALLELES>`).
    pub alleles: PathBuf,
    /// The table of every read with an allele and its heptamer.
    pub output: PathBuf,
    /// The table of one row per sequence and donor.
    pub summary: PathBuf,
    /// The file of heptamers per chain (`--heptamers`).
    pub heptamers: PathBuf,
    /// The chain whose heptamers are taken (`--chain`).
    pub chain: String,
    /// Bases of a heptamer in a read that may differ from a listed one
    /// (`--max-heptamer-distance`).
    pub max_heptamer_distance: usize,
    /// Bases at the 5' end of each allele that are not looked at
    /// (`--ignore-start`).
    pub ignore_start: usize,
    /// Bases at the 3' end of each allele that are taken from the read
    /// (`--ignore-end`).
    pub ignore_end: usize,
    pub thresholds: SummaryThresholds,
    /// Use only the first this many reads (0 = all; `--max-reads`).
    pub max_reads: usize,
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

/// The reads that hold an allele and are not counted for a sequence, for
/// the log.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct NotCounted {
    /// Reads with an allele whose end they do not tell.
    without_end: usize,
    /// Reads with a sequence one of whose bases was not read.
    unread: usize,
}

impl NotCounted {
    fn count(&mut self, in_read: &InRead) {
        self.without_end += usize::from(in_read.without_end > 0);
        self.unread += usize::from(in_read.unread > 0);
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
        if self.unread > 0 {
            messages.push(format!(
                "{} reads are not counted for a sequence, because its bases up to the heptamer \
                 hold a letter other than A, C, G and T: a base that was not read (an N)",
                with_thousands(self.unread)
            ));
        }
        messages
    }
}

/// What one read gives.
enum OfRead {
    /// It holds a letter that is neither a base nor an N, at this place,
    /// and cannot be compared.
    LeftOut(usize, char),
    Shown(InRead),
}

/// A sequence in a read: the number of the read in the table, the bases
/// of the sequence as they lie in the read, and how it was found.
type Shown<'r> = (usize, &'r str, &'r Found);

/// The search for the sequences of the reads, and what is known of the
/// sequences met so far.
struct Search<'a> {
    db: &'a [Allele],
    shortened: Shortened,
    heptamers: Heptamers,
    compared: Compared<'a>,
    /// The identity of every sequence met, by its bases as they lie in
    /// the read.
    identities: HashMap<String, Identity>,
    /// Reads that cannot be compared.
    left_out: LeftOut,
    not_counted: NotCounted,
}

impl<'a> Search<'a> {
    fn new(db: &'a [Allele], shortened: Shortened, heptamers: Heptamers, ignored: usize) -> Self {
        Search {
            db,
            shortened,
            heptamers,
            compared: Compared::new(db, ignored),
            identities: HashMap::new(),
            left_out: LeftOut::default(),
            not_counted: NotCounted::default(),
        }
    }

    /// The rows of the table of reads for a portion of the reads, whose
    /// first read is number `first` of the table: one row per read and
    /// sequence, in the order of the reads.
    fn rows_of(&mut self, table: &Reads, first: usize, reads: &[String]) -> Result<Frame> {
        let per_read: Vec<OfRead> = reads
            .par_iter()
            .map(|read| match other_letter(read) {
                Some((place, letter)) => OfRead::LeftOut(place, letter),
                None => OfRead::Shown(self.shortened.in_read(
                    self.db,
                    &self.heptamers,
                    read.as_bytes(),
                )),
            })
            .collect();
        let mut shown: Vec<Shown<'_>> = Vec::new();
        for (row, (read, of_read)) in reads.iter().zip(&per_read).enumerate() {
            match of_read {
                OfRead::LeftOut(place, letter) => self.left_out.add(first + row, *place, *letter),
                OfRead::Shown(in_read) => {
                    self.not_counted.count(in_read);
                    shown.extend(in_read.found.iter().filter_map(|found| {
                        let bases = read.get(found.span.0..found.span.1)?;
                        Some((first + row, bases, found))
                    }));
                }
            }
        }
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
                    .identify(bases, self.shortened.found_by(pattern))
            })
            .collect();
        for ((bases, _), identity) in new.into_iter().zip(identified) {
            self.identities.insert(bases.to_string(), identity);
        }

        // Every sequence with its identity and the allele it is, or is
        // nearest to.
        let named: Vec<(Shown<'_>, Identity, &Allele)> = shown
            .into_iter()
            .filter_map(|shown| {
                let identity = *self.identities.get(shown.1)?;
                Some((shown, identity, self.db.get(identity.allele)?))
            })
            .collect();
        let sequences: Vec<String> = named
            .iter()
            .map(|((_, bases, _), identity, _)| self.compared.whole(bases, *identity))
            .collect();
        let reads_of = named.iter().map(|((read, ..), ..)| *read);
        let found_of = named.iter().map(|((.., found), ..)| *found);
        let alleles_of = named.iter().map(|(.., allele)| *allele);
        Frame::from_columns([
            (
                "well",
                Column::from_strings(reads_of.clone().map(|read| &*table.well[read])),
            ),
            (
                "case",
                Column::from_strings(reads_of.clone().map(|read| &*table.case[read])),
            ),
            (
                "db_name",
                Column::from_strings(alleles_of.clone().map(|allele| allele.name.as_str())),
            ),
            (
                "full_match",
                Column::from_strings(found_of.clone().map(|found| positions(found.span))),
            ),
            (
                "trimmed_match",
                Column::from_strings(found_of.clone().map(|found| positions(found.searched))),
            ),
            (
                "db_length",
                Column::from_ints(alleles_of.map(|allele| allele.sequence.len() as i64)),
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
                Column::from_strings(found_of.map(|found| {
                    found
                        .heptamer
                        .map(|bases| String::from_utf8_lossy(&bases).into_owned())
                        .unwrap_or_default()
                })),
            ),
            (
                "expected_errors",
                Column::Float(
                    reads_of
                        .map(|read| {
                            table
                                .expected_errors
                                .as_ref()
                                .and_then(|errors| errors.get(read).copied().flatten())
                        })
                        .collect(),
                ),
            ),
        ])
    }
}

/// Run the command.
pub fn run(params: &HeptamerParams) -> Result<()> {
    inputs::check(&[
        reads_input(&params.reads),
        Input::fasta(&params.alleles, "known alleles"),
    ])?;
    inputs::check_output_gz(&params.output, &[&params.reads, &params.alleles])?;
    inputs::check_output(
        &params.summary,
        &[&params.reads, &params.alleles, &params.output],
    )?;
    info!("Heptamer search");
    // What is looked for is checked before the reads are read.
    let db = load_database(&params.alleles)?;
    let all = load_heptamers(&params.heptamers)?;
    let listed = all.get(&params.chain).ok_or_else(|| {
        let mut chains: Vec<&str> = all.keys().map(String::as_str).collect();
        chains.sort_unstable();
        Error::invalid(format!(
            "{} lists no heptamers for the chain {}; it has: {}",
            params.heptamers.display(),
            params.chain,
            chains.join(", ")
        ))
    })?;
    let heptamers = Heptamers::new(
        listed,
        params.max_heptamer_distance,
        &params.heptamers,
        &params.chain,
    )?;
    let shortened = Shortened::of(&db, params.ignore_start, params.ignore_end, &params.alleles)?;
    for message in shortened.messages(&db) {
        info!("{message}");
    }
    let table = Reads::open(
        &params.reads,
        (params.max_reads > 0).then_some(params.max_reads),
    )?;

    let mut search = Search::new(&db, shortened, heptamers, params.ignore_start);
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
    if let Some(message) = search.left_out.message(table.len()) {
        warn!("{message}");
    }
    for message in search.not_counted.messages() {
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
    fn hits(db: &[Allele], ignore: (usize, usize), lines: &[&str]) -> (Frame, NotCounted) {
        let (hits, not_counted, _) = searched(db, ignore, lines);
        (hits, not_counted)
    }

    /// The same, with the reads that could not be compared.
    fn searched(
        db: &[Allele],
        ignore: (usize, usize),
        lines: &[&str],
    ) -> (Frame, NotCounted, LeftOut) {
        let (file, table) = reads(lines);
        let listed = ["CACAGTG".to_string(), "CACAATG".to_string()];
        let mut search = Search::new(
            db,
            Shortened::of(db, ignore.0, ignore.1, Path::new("db.fasta")).unwrap(),
            Heptamers::new(&listed, 1, Path::new("heptamers.json"), "IGHV").unwrap(),
            ignore.0,
        );
        let mut pieces = Vec::new();
        table
            .for_each_portion(|first, reads| {
                pieces.push(search.rows_of(&table, first, reads)?);
                Ok(())
            })
            .unwrap();
        drop(file);
        (
            Frame::vcat(pieces).unwrap(),
            search.not_counted,
            search.left_out,
        )
    }

    fn text(hits: &Frame, column: &str) -> Vec<String> {
        hits.column(column)
            .unwrap()
            .iter()
            .map(|cell| cell.text())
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
            NotCounted {
                without_end: 1,
                unread: 0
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

    #[test]
    fn a_read_that_cannot_be_compared_is_left_out_and_one_with_an_unread_base_is_said() {
        let (hits, not_counted, left_out) = searched(
            &db(),
            (0, 2),
            &[
                // The first allele and its heptamer.
                "1 D1 TTGGGGTTTTAAAACCCACAGTGTT",
                // A letter of two bytes after the allele, one inside the
                // heptamer, and a gap sign before the allele.
                "1 D1 TTGGGGTTTTAAAACC\u{e9}CACAGTGTT",
                "1 D1 TTGGGGTTTTAAAACCCACA\u{e9}TGTT",
                "1 D1 T-GGGGTTTTAAAACCCACAGTGTT",
                // A base of the end that was not read: no sequence.
                "1 D1 TTGGGGTTTTAAAANCCACAGTGTT",
                // A base of the heptamer that was not read: the sequence
                // is read, and the heptamer is what the read has.
                "2 D2 TTGGGGTTTTAAAACCCACNGTGTT",
            ],
        );
        assert_eq!(text(&hits, "well"), ["1", "2"]);
        assert_eq!(text(&hits, "sequence"), ["GGGGTTTTAAAACC"; 2]);
        assert_eq!(text(&hits, "heptamer"), ["CACAGTG", "CACNGTG"]);
        assert_eq!(
            not_counted,
            NotCounted {
                without_end: 0,
                unread: 1
            }
        );
        assert_eq!(
            not_counted.messages(),
            [
                "1 reads are not counted for a sequence, because its bases up to the heptamer \
              hold a letter other than A, C, G and T: a base that was not read (an N)"
            ]
        );
        // The first of the three is the second read; its letter is the
        // seventeenth of its sequence.
        assert_eq!(
            left_out.message(6).unwrap(),
            "3 of 6 reads hold a letter that is neither a base (A, C, G, T) nor an N, and are left out: such a read cannot be compared with an allele. The first of them holds '\u{e9}' as letter 17 of its sequence"
        );
    }
}
