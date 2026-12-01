//! `search heptamer`: locate the recombination-signal heptamer downstream
//! of V alleles and report the allele extended up to it.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::align::{hamming, levenshtein};
use crate::columns;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::columns::read_quality::ReadErrors;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::compress::read_to_string;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{write_tsv, write_tsv_gz};
use crate::seq::reads_input;
use crate::seq::search::{find_first, PatternSet};
use crate::seq::slice::range;
use crate::seq::{gene_of, load_database, load_demultiplex, unique_name, Allele, DemuxTable};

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

struct HeptamerHit {
    /// Row of the read in the reads table.
    read: usize,
    full_match: String,
    trimmed_match: String,
    sequence: String,
    heptamer: String,
}

fn julia_range(first: usize, last: usize) -> String {
    format!("{first}:{last}")
}

/// For every allele and every read containing its trimmed sequence, find
/// the heptamer downstream and extend the allele up to it.
pub fn extract_heptamers(
    table: &DemuxTable,
    db: &[Allele],
    heptamers: &[String],
    max_distance: usize,
    trim_begin: usize,
    trim_end: usize,
) -> Result<Frame> {
    if let Some(bad) = heptamers.iter().find(|h| h.len() != HEPTAMER_LENGTH) {
        return Err(Error::invalid(format!(
            "Heptamer '{bad}' is not {HEPTAMER_LENGTH} nt long"
        )));
    }
    let trimmed: Vec<&str> = db
        .iter()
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
        .collect::<Result<_>>()?;
    let patterns = PatternSet::new(trimmed.iter().map(|q| q.as_bytes()))?;

    let per_read: Vec<Vec<(usize, HeptamerHit)>> = table
        .sequence
        .par_iter()
        .enumerate()
        .map(|(read_row, read)| {
            patterns
                .first_occurrences(read)
                .into_iter()
                .map(|hit| {
                    let suffix = &read[hit.end..];
                    let (extra, heptamer) = match find_heptamer(suffix, heptamers, max_distance) {
                        Some(loc) => (
                            &suffix[..loc - 1],
                            &suffix[loc - 1..loc - 1 + HEPTAMER_LENGTH],
                        ),
                        None => ("", ""),
                    };
                    let full_match = find_first(&db[hit.pattern].sequence, read)
                        .map(|(first, last)| julia_range(first, last))
                        .unwrap_or_default();
                    (
                        hit.pattern,
                        HeptamerHit {
                            read: read_row,
                            full_match,
                            trimmed_match: julia_range(hit.start, hit.end),
                            sequence: format!("{}{}", trimmed[hit.pattern], extra),
                            heptamer: heptamer.to_string(),
                        },
                    )
                })
                .collect()
        })
        .collect();

    // Output is ordered by allele (database order), then by read.
    let mut per_allele: Vec<Vec<HeptamerHit>> = (0..db.len()).map(|_| Vec::new()).collect();
    for (allele, hit) in per_read.into_iter().flatten() {
        per_allele[allele].push(hit);
    }
    let rows: Vec<(usize, &HeptamerHit)> = per_allele
        .iter()
        .enumerate()
        .flat_map(|(allele, hits)| hits.iter().map(move |hit| (allele, hit)))
        .collect();

    Frame::from_columns([
        (
            "well",
            Column::from_strings(rows.iter().map(|(_, h)| table.well[h.read].as_str())),
        ),
        (
            "case",
            Column::from_strings(rows.iter().map(|(_, h)| table.case[h.read].as_str())),
        ),
        (
            "db_name",
            Column::from_strings(rows.iter().map(|(a, _)| db[*a].name.as_str())),
        ),
        (
            "full_match",
            Column::from_strings(rows.iter().map(|(_, h)| h.full_match.as_str())),
        ),
        (
            "trimmed_match",
            Column::from_strings(rows.iter().map(|(_, h)| h.trimmed_match.as_str())),
        ),
        (
            "db_length",
            Column::from_ints(rows.iter().map(|(a, _)| db[*a].sequence.len() as i64)),
        ),
        (
            "full_length",
            Column::from_ints(rows.iter().map(|(_, h)| h.sequence.len() as i64)),
        ),
        (
            "sequence",
            Column::from_strings(rows.iter().map(|(_, h)| h.sequence.as_str())),
        ),
        (
            "heptamer",
            Column::from_strings(rows.iter().map(|(_, h)| h.heptamer.as_str())),
        ),
        (
            "expected_errors",
            Column::Float(
                rows.iter()
                    .map(|(_, h)| table.expected_errors.as_ref().and_then(|e| e[h.read]))
                    .collect(),
            ),
        ),
    ])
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

/// One row per donor, rebuilt sequence and heptamer, with the columns
/// every table of sequences has ([`crate::columns`]).
///
/// The heptamer takes the place the flanks have elsewhere: `full_count`
/// are the reads that show the sequence followed by this heptamer,
/// `count` all reads of the sequence in the donor.
pub fn summarize(hits: &Frame, db: &[Allele], thresholds: &SummaryThresholds) -> Result<Frame> {
    if hits.nrows() == 0 {
        return Ok(Frame::new());
    }
    let by = ["well", "case", "db_name", "sequence", "heptamer"];
    let groups = hits.group_by(&by)?;
    let of_reads = hits.floats("expected_errors")?;
    let mut read_errors = ReadErrors::default();
    for (group, rows) in groups.iter().enumerate() {
        for &row in rows {
            read_errors.add(group, of_reads[row]);
        }
    }
    let mut summary = hits.take(&groups.first_rows()).select(&by)?;
    let full_count: Vec<i64> = groups.iter().map(|rows| rows.len() as i64).collect();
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
    let table = load_demultiplex(&params.tsv, (params.limit > 0).then_some(params.limit))?;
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

    let hits = extract_heptamers(
        &table,
        &db,
        heptamers,
        params.max_distance,
        params.trim_begin,
        params.trim_end,
    )?;
    let output = always_gz(&params.output);
    let per_read = columns::published(&hits, &[("db_name", columns::NEAREST_ALLELE)], &[])?;
    write_tsv_gz(&output, &per_read)?;
    info!("Heptamer search results saved to {}", output.display());

    let summary = summarize(&hits, &db, &params.thresholds)?;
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

    #[test]
    fn window_ending_at_the_last_base_is_examined() {
        assert_eq!(find_heptamer("AACACAGTG", &heptamers(), 0), Some(3));
        assert_eq!(find_heptamer("CACAGT", &heptamers(), 1), None);
        assert_eq!(find_heptamer("AACACAGTGA", &heptamers(), 0), Some(3));
    }
}
