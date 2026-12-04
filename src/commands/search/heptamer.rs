//! `search heptamer`: locate the recombination-signal heptamer downstream
//! of V alleles and report the allele extended up to it.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::columns;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::columns::read_quality::ReadErrors;
use crate::distance::{hamming, levenshtein};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::compress::read_to_string;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, TablePieces, WriteOptions};
use crate::seq::reads_input;
use crate::seq::search::{find_first, PatternSet};
use crate::seq::slice::range;
use crate::seq::{gene_of, load_database, unique_name, Allele, Reads};

const HEPTAMER_LENGTH: usize = 7;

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
    /// Bases trimmed from the 5' end of each allele before searching.
    pub trim_begin: usize,
    /// Bases trimmed from the 3' end of each allele before searching.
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

/// 1-based position of the first window of `suffix` within `max_distance`
/// mismatches of any heptamer, preferring smaller distances. Every window
/// is examined, including the one that ends at the last base.
pub fn find_heptamer(suffix: &str, heptamers: &[String], max_distance: usize) -> Option<usize> {
    let bytes = suffix.as_bytes();
    let n_windows = (bytes.len() + 1).saturating_sub(HEPTAMER_LENGTH);
    for distance in 0..=max_distance {
        for k in 0..n_windows {
            let window = &bytes[k..k + HEPTAMER_LENGTH];
            if heptamers
                .iter()
                .any(|h| hamming(h.as_bytes(), window).is_some_and(|d| d <= distance))
            {
                return Some(k + 1);
            }
        }
    }
    None
}

/// What one read shows of one allele, held small: the reads are many,
/// and every one of them may show several alleles.
struct HeptamerHit {
    /// Row of the read in the reads table.
    read: u32,
    /// Where the whole allele lies in the read, if it does.
    full_match: Option<(u32, u32)>,
    /// Where the trimmed allele lies in the read.
    trimmed_match: (u32, u32),
    /// The bases between the trimmed allele and the heptamer: where they
    /// start among those of the allele ([`OfAllele::extra`]), and how many.
    extra: (usize, u32),
    /// The heptamer, if one was found.
    heptamer: Option<[u8; HEPTAMER_LENGTH]>,
}

/// The reads that show one allele, in the order of the reads.
#[derive(Default)]
struct OfAllele {
    hits: Vec<HeptamerHit>,
    extra: Vec<u8>,
}

fn julia_range((first, last): (u32, u32)) -> String {
    format!("{first}:{last}")
}

/// The allele sequences as they are looked for: without `trim_begin`
/// bases at the start and `trim_end` at the end.
fn trimmed_alleles(db: &[Allele], trim_begin: usize, trim_end: usize) -> Result<Vec<&str>> {
    db.iter()
        .map(|allele| {
            let len = allele.sequence.len() as i64;
            let query = range(
                &allele.sequence,
                trim_begin as i64 + 1,
                len - trim_end as i64,
            );
            if query.is_empty() {
                Err(Error::invalid(format!(
                    "Allele {} is too short to trim {trim_begin} + {trim_end} bases",
                    allele.name
                )))
            } else {
                Ok(query)
            }
        })
        .collect()
}

/// For every allele and every read containing its trimmed sequence, find
/// the heptamer downstream. The reads are gone through in portions; what
/// is kept of a read is where the allele and the heptamer lie in it.
fn find_heptamers(
    table: &Reads,
    db: &[Allele],
    trimmed: &[&str],
    heptamers: &[String],
    max_distance: usize,
) -> Result<Vec<OfAllele>> {
    if let Some(bad) = heptamers.iter().find(|h| h.len() != HEPTAMER_LENGTH) {
        return Err(Error::invalid(format!(
            "Heptamer '{bad}' is not {HEPTAMER_LENGTH} nt long"
        )));
    }
    let patterns = PatternSet::new(trimmed.iter().map(|q| q.as_bytes()))?;
    let mut per_allele: Vec<OfAllele> = (0..db.len()).map(|_| OfAllele::default()).collect();
    let small = |position: usize| position as u32;
    table.for_each_portion(|first, sequences| {
        let per_read: Vec<Vec<(usize, HeptamerHit, &str)>> = sequences
            .par_iter()
            .enumerate()
            .map(|(row, read)| {
                patterns
                    .first_occurrences(read)
                    .into_iter()
                    .map(|hit| {
                        let suffix = &read[hit.end..];
                        let (extra, heptamer) = match find_heptamer(suffix, heptamers, max_distance)
                        {
                            Some(loc) => {
                                let mut bases = [0u8; HEPTAMER_LENGTH];
                                bases.copy_from_slice(
                                    &suffix.as_bytes()[loc - 1..loc - 1 + HEPTAMER_LENGTH],
                                );
                                (&suffix[..loc - 1], Some(bases))
                            }
                            None => ("", None),
                        };
                        (
                            hit.pattern,
                            HeptamerHit {
                                read: small(first + row),
                                full_match: find_first(&db[hit.pattern].sequence, read)
                                    .map(|(first, last)| (small(first), small(last))),
                                trimmed_match: (small(hit.start), small(hit.end)),
                                extra: (0, small(extra.len())),
                                heptamer,
                            },
                            extra,
                        )
                    })
                    .collect()
            })
            .collect();
        for (allele, mut hit, extra) in per_read.into_iter().flatten() {
            let of_allele = &mut per_allele[allele];
            hit.extra.0 = of_allele.extra.len();
            of_allele.extra.extend_from_slice(extra.as_bytes());
            of_allele.hits.push(hit);
        }
        Ok(())
    })?;
    Ok(per_allele)
}

/// How many rows of the table of reads are built and written at a time.
const PIECE: usize = 50_000;

/// The rows of the table with one row per read and allele: ordered by
/// allele (database order), then by read. `each` is given them a piece
/// at a time; a table without rows is one piece without rows.
fn for_each_piece_of_hits(
    table: &Reads,
    db: &[Allele],
    trimmed: &[&str],
    per_allele: &[OfAllele],
    mut each: impl FnMut(Frame) -> Result<()>,
) -> Result<()> {
    let rows: Vec<(usize, &HeptamerHit)> = per_allele
        .iter()
        .enumerate()
        .flat_map(|(allele, found)| found.hits.iter().map(move |hit| (allele, hit)))
        .collect();
    let piece_of = |rows: &[(usize, &HeptamerHit)]| -> Result<Frame> {
        let sequences: Vec<String> = rows
            .iter()
            .map(|&(allele, hit)| {
                let (start, length) = hit.extra;
                let extra = &per_allele[allele].extra[start..start + length as usize];
                let mut sequence = String::with_capacity(trimmed[allele].len() + extra.len());
                sequence.push_str(trimmed[allele]);
                sequence.push_str(std::str::from_utf8(extra).expect("part of a read"));
                sequence
            })
            .collect();
        Frame::from_columns([
            (
                "well",
                Column::from_strings(rows.iter().map(|(_, h)| &*table.well[h.read as usize])),
            ),
            (
                "case",
                Column::from_strings(rows.iter().map(|(_, h)| &*table.case[h.read as usize])),
            ),
            (
                "db_name",
                Column::from_strings(rows.iter().map(|(a, _)| db[*a].name.as_str())),
            ),
            (
                "full_match",
                Column::from_strings(
                    rows.iter()
                        .map(|(_, h)| h.full_match.map(julia_range).unwrap_or_default()),
                ),
            ),
            (
                "trimmed_match",
                Column::from_strings(rows.iter().map(|(_, h)| julia_range(h.trimmed_match))),
            ),
            (
                "db_length",
                Column::from_ints(rows.iter().map(|(a, _)| db[*a].sequence.len() as i64)),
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
                Column::from_strings(rows.iter().map(|(_, h)| {
                    h.heptamer.as_ref().map_or("", |bases| {
                        std::str::from_utf8(bases).expect("part of a read")
                    })
                })),
            ),
            (
                "expected_errors",
                Column::Float(
                    rows.iter()
                        .map(|(_, h)| {
                            table
                                .expected_errors
                                .as_ref()
                                .and_then(|e| e[h.read as usize])
                        })
                        .collect(),
                ),
            ),
        ])
    };
    if rows.is_empty() {
        return each(piece_of(&rows)?);
    }
    for piece in rows.chunks(PIECE) {
        each(piece_of(piece)?)?;
    }
    Ok(())
}

/// How the summary names donor, gene, allele and sequence while it is
/// worked on: the allele of the database a sequence was rebuilt from
/// stands for its name.
const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "db_name",
    sequence: "sequence",
};

/// Share of the reads of the best sequence rebuilt from the same allele
/// of the database in the same donor.
pub const RATIO_WITHIN_ALLELE: &str = "ratio_within_allele";

/// The thresholds on the rows of the summary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SummaryThresholds {
    /// Minimum reads of a sequence in a donor (`count`).
    pub min_count: i64,
    /// Minimum of those reads relative to the best sequence of the gene
    /// in the donor (`ratio`).
    pub min_ratio: f64,
    /// Minimum relative to the best sequence rebuilt from the same allele
    /// of the database in the donor ([`RATIO_WITHIN_ALLELE`]).
    pub min_ratio_within_allele: f64,
}

/// Reads with the same values in these columns are one row of the summary.
const SUMMED_BY: [&str; 5] = ["well", "case", "db_name", "sequence", "heptamer"];

/// The rows of the summary as they are gathered from the pieces of the
/// table of reads: of a piece only its groups are kept.
#[derive(Default)]
struct Summed {
    /// The groups of every piece, with their number of reads.
    groups: Vec<Frame>,
    /// The expected errors of the reads of every group, over all pieces.
    errors: Vec<Vec<Option<f64>>>,
}

impl Summed {
    /// Count the reads of a piece of the table of reads.
    fn add(&mut self, hits: &Frame) -> Result<()> {
        if hits.nrows() == 0 {
            return Ok(());
        }
        let groups = hits.group_by(&SUMMED_BY)?;
        let of_reads = hits.floats("expected_errors")?;
        self.errors.extend(
            groups
                .iter()
                .map(|rows| rows.iter().map(|&row| of_reads[row]).collect()),
        );
        let mut part = hits.take(&groups.first_rows()).select(&SUMMED_BY)?;
        part.push_column(
            "full_count",
            Column::from_ints(groups.iter().map(|rows| rows.len() as i64)),
        )?;
        self.groups.push(part);
        Ok(())
    }

    /// One row per donor, rebuilt sequence and heptamer, with the columns
    /// every table of sequences has ([`crate::columns`]).
    ///
    /// The heptamer takes the place the flanks have elsewhere:
    /// `full_count` are the reads that show the sequence followed by this
    /// heptamer, `count` all reads of the sequence in the donor.
    fn summary(self, db: &[Allele], thresholds: &SummaryThresholds) -> Result<Frame> {
        if self.groups.is_empty() {
            return Ok(Frame::new());
        }
        // A group found in several pieces is one row.
        let stacked = Frame::vcat(self.groups)?;
        let groups = stacked.group_by(&SUMMED_BY)?;
        let counted: Vec<i64> = stacked
            .ints("full_count")?
            .iter()
            .map(|c| c.unwrap_or(0))
            .collect();
        let mut read_errors = ReadErrors::default();
        for (group, rows) in groups.iter().enumerate() {
            for &row in rows {
                for &value in &self.errors[row] {
                    read_errors.add(group, value);
                }
            }
        }
        let summary = stacked.take(&groups.first_rows()).select(&SUMMED_BY)?;
        let full_count: Vec<i64> = groups
            .iter()
            .map(|rows| rows.iter().map(|&row| counted[row]).sum())
            .collect();
        summary_of(summary, full_count, read_errors, db, thresholds)
    }
}

fn summary_of(
    mut summary: Frame,
    full_count: Vec<i64>,
    read_errors: ReadErrors,
    db: &[Allele],
    thresholds: &SummaryThresholds,
) -> Result<Frame> {
    read_errors.push_columns(&mut summary)?;

    let text = |frame: &Frame, name: &str| -> Result<Vec<String>> {
        Ok(frame
            .strs(name)?
            .iter()
            .map(|cell| cell.clone().unwrap_or_default())
            .collect())
    };
    let names = text(&summary, "db_name")?;
    let sequences = text(&summary, "sequence")?;
    summary.push_column(
        "gene",
        Column::from_strings(names.iter().map(|name| gene_of(name))),
    )?;

    // Counts and ratios as in every other table.
    let count = allele_counts(&summary, &COLUMNS, &full_count)?;
    let ratio = ratio_to_gene_max(&summary, &COLUMNS, &count)?;
    let full_ratio = ratio_to_gene_max(&summary, &COLUMNS, &full_count)?;
    let within_allele: Vec<f64> =
        summary
            .group_by(&["well", "case", "db_name"])?
            .map_rows(|rows| {
                let max = rows.iter().map(|&r| count[r]).max().unwrap_or(1) as f64;
                rows.iter().map(|&r| count[r] as f64 / max).collect()
            });
    summary.push_column("count", Column::from_ints(count.iter().copied()))?;
    summary.push_column("ratio", Column::from_floats(ratio.iter().copied()))?;
    summary.push_column("full_count", Column::from_ints(full_count))?;
    summary.push_column("full_ratio", Column::from_floats(full_ratio))?;
    summary.push_column(
        RATIO_WITHIN_ALLELE,
        Column::from_floats(within_allele.iter().copied()),
    )?;

    // What the rebuilt sequence is called and how far it is from the
    // allele it was rebuilt from.
    let of_database: HashMap<&str, &str> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    let distance: Vec<i64> = names
        .iter()
        .zip(&sequences)
        .map(|(name, sequence)| {
            of_database.get(name.as_str()).map_or(0, |known| {
                levenshtein(sequence.as_bytes(), known.as_bytes()) as i64
            })
        })
        .collect();
    summary.push_column(
        columns::ALLELE_NAME,
        Column::from_strings(names.iter().zip(&sequences).zip(&distance).map(
            |((name, sequence), distance)| {
                if *distance == 0 {
                    name.clone()
                } else {
                    unique_name(name, sequence)
                }
            },
        )),
    )?;
    summary.push_column(columns::DB_DISTANCE, Column::from_ints(distance))?;
    let alleles: Vec<(&str, &str)> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    columns::add_differences(
        &mut summary,
        &alleles,
        (COLUMNS.name, COLUMNS.sequence, columns::DB_DISTANCE),
    )?;

    // The shared statistics rest on everything found, before the cuts.
    let found = summary.clone();
    let mask: Vec<bool> = (0..summary.nrows())
        .map(|row| {
            count[row] >= thresholds.min_count
                && ratio[row] >= thresholds.min_ratio
                && within_allele[row] >= thresholds.min_ratio_within_allele
        })
        .collect();
    let kept = summary.filter(&mask);
    let mut summary = rank_variants(&sort_variants(&kept, &COLUMNS)?, &COLUMNS, usize::MAX)?;
    if summary.nrows() > 0 {
        let named = VariantColumns {
            name: columns::ALLELE_NAME,
            ..COLUMNS
        };
        columns::plate::add_plate_context(&mut summary, &named, None)?;
        // Like `search exact`, this search follows the alleles of the
        // database, so the plate shows no artifacts to learn from.
        let (observations, donors) =
            columns::evidence::observations_of(&found, &COLUMNS, Some(columns::DB_DISTANCE))?;
        columns::evidence::add_evidence_columns(
            &mut summary,
            observations,
            &donors,
            COLUMNS.sequence,
            &columns::evidence::WITHOUT_ARTIFACTS,
        )?;
    }
    columns::published(&summary, &[("db_name", columns::NEAREST_ALLELE)], &[])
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
    let table = Reads::open(&params.tsv, (params.limit > 0).then_some(params.limit))?;
    let db = load_database(&params.fasta)?;
    let all = load_heptamers(&params.json)?;
    let heptamers = all.get(&params.chain).ok_or_else(|| {
        let mut chains: Vec<&str> = all.keys().map(String::as_str).collect();
        chains.sort_unstable();
        Error::invalid(format!(
            "{} lists no heptamers for the chain {}; it has: {}",
            params.json.display(),
            params.chain,
            chains.join(", ")
        ))
    })?;

    let trimmed = trimmed_alleles(&db, params.trim_begin, params.trim_end)?;
    let per_allele = find_heptamers(&table, &db, &trimmed, heptamers, params.max_distance)?;
    // The table with one row per read is written as it is built, and
    // summed up on the way.
    let output = always_gz(&params.output);
    let mut per_read = TablePieces::create(&output, WriteOptions::tsv_gz())?;
    let mut summed = Summed::default();
    for_each_piece_of_hits(&table, &db, &trimmed, &per_allele, |hits| {
        per_read.write(&columns::published(
            &hits,
            &[("db_name", columns::NEAREST_ALLELE)],
            &[],
        )?)?;
        summed.add(&hits)
    })?;
    per_read.finish()?;
    drop(per_allele);
    info!("Heptamer search results saved to {}", output.display());

    let summary = summed.summary(&db, &params.thresholds)?;
    write_tsv(&params.summary, &summary)?;
    info!("Heptamer summary saved to {}", params.summary.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn heptamers() -> Vec<String> {
        vec!["CACAGTG".to_string(), "CACAATG".to_string()]
    }

    #[test]
    fn exact_heptamer_is_preferred_over_closer_inexact_one() {
        // Position 2 is one mismatch away, position 10 is exact.
        let suffix = "TCACTGTGGCACAGTGAAAA";
        assert_eq!(find_heptamer(suffix, &heptamers(), 1), Some(10));
        assert_eq!(find_heptamer("TCACTGTGGAAAAAAAA", &heptamers(), 1), Some(2));
        assert_eq!(find_heptamer("TCACTGTGGAAAAAAAA", &heptamers(), 0), None);
    }

    /// A plate of two reads per line: `well case sequence`.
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

    #[test]
    fn rows_are_ordered_by_allele_and_hold_the_allele_up_to_the_heptamer() {
        let db = [
            Allele::new("IGHV1-1*01", "GGGGTTTTAAAACC"),
            Allele::new("IGHV2-2*01", "ACGTACGGACGTAA"),
        ];
        let (_file, table) = reads(&[
            // The second allele, heptamer two bases after its end.
            "1 D1 TTACGTACGGACGTAAGGCACAGTGTT",
            // The first allele and no heptamer.
            "1 D1 CCGGGGTTTTAAAACCTTTT",
            // The first allele again, with a heptamer at once.
            "2 D2 GGGGTTTTAAAACCCACAGTGA",
        ]);
        let trimmed = trimmed_alleles(&db, 2, 2).unwrap();
        let found = find_heptamers(&table, &db, &trimmed, &heptamers(), 0).unwrap();
        let mut pieces = Vec::new();
        for_each_piece_of_hits(&table, &db, &trimmed, &found, |piece| {
            pieces.push(piece);
            Ok(())
        })
        .unwrap();
        let hits = Frame::vcat(pieces).unwrap();
        let text = |column: &str| -> Vec<String> {
            hits.strs(column)
                .unwrap()
                .iter()
                .map(|cell| cell.clone().unwrap_or_default())
                .collect()
        };
        assert_eq!(text("db_name"), ["IGHV1-1*01", "IGHV1-1*01", "IGHV2-2*01"]);
        assert_eq!(text("well"), ["1", "2", "1"]);
        assert_eq!(text("heptamer"), ["", "CACAGTG", "CACAGTG"]);
        // The trimmed allele, and the bases up to the heptamer.
        assert_eq!(
            text("sequence"),
            ["GGTTTTAAAA", "GGTTTTAAAACC", "GTACGGACGTAAGG"]
        );
        assert_eq!(text("full_match"), ["3:16", "1:14", "3:16"]);
        assert_eq!(
            hits.floats("expected_errors").unwrap(),
            [Some(0.1), Some(0.2), Some(0.0)]
        );
    }

    #[test]
    fn a_search_without_hits_gives_a_table_without_rows() {
        let db = [Allele::new("IGHV1-1*01", "GGGGTTTTAAAACC")];
        let (_file, table) = reads(&["1 D1 ACACACACACACACACAC"]);
        let trimmed = trimmed_alleles(&db, 0, 0).unwrap();
        let found = find_heptamers(&table, &db, &trimmed, &heptamers(), 0).unwrap();
        let mut pieces = Vec::new();
        for_each_piece_of_hits(&table, &db, &trimmed, &found, |piece| {
            pieces.push(piece);
            Ok(())
        })
        .unwrap();
        assert_eq!(pieces.len(), 1);
        assert_eq!(pieces[0].nrows(), 0);
        assert!(pieces[0].has_column("heptamer"));
    }

    #[test]
    fn a_summary_gathered_from_pieces_is_the_summary_of_the_whole() {
        let db = [Allele::new("IGHV1-1*01", "GGGGTTTTAAAACC")];
        let hits = Frame::from_columns([
            ("well", Column::from_strings(["1", "1", "1", "2", "1"])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D2", "D1"])),
            ("db_name", Column::from_strings(["IGHV1-1*01"; 5])),
            (
                "sequence",
                Column::from_strings(["GGGG", "GGGGA", "GGGG", "GGGG", "GGGG"]),
            ),
            ("heptamer", Column::from_strings(["CACAGTG"; 5])),
            (
                "expected_errors",
                Column::Float(vec![Some(0.5), Some(1.0), None, Some(2.0), Some(1.5)]),
            ),
        ])
        .unwrap();
        let thresholds = SummaryThresholds {
            min_count: 1,
            min_ratio: 0.0,
            min_ratio_within_allele: 0.0,
        };
        let mut whole = Summed::default();
        whole.add(&hits).unwrap();
        let mut in_pieces = Summed::default();
        for rows in [[0, 1], [2, 3]] {
            in_pieces.add(&hits.take(&rows)).unwrap();
        }
        in_pieces.add(&hits.take(&[4])).unwrap();
        let whole = whole.summary(&db, &thresholds).unwrap();
        assert_eq!(whole.nrows(), 3);
        assert_eq!(in_pieces.summary(&db, &thresholds).unwrap(), whole);
    }

    #[test]
    fn window_ending_at_the_last_base_is_examined() {
        assert_eq!(find_heptamer("AACACAGTG", &heptamers(), 0), Some(3));
        assert_eq!(find_heptamer("CACAGT", &heptamers(), 1), None);
        assert_eq!(find_heptamer("AACACAGTGA", &heptamers(), 0), Some(3));
    }
}
