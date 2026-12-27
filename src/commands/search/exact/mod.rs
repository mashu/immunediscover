//! `search exact`: count exact occurrences of database alleles in reads.

mod beside;
pub mod border;
mod chart;
mod command;
mod files;
pub mod flanks;
pub mod frequencies;
mod genes;
mod messages;
mod other_end;
mod plate;
pub mod refgene;
pub mod rows;
pub mod scan;
mod searched;
pub mod signal;
pub mod summarize;
mod tables;
pub mod thresholds;

use std::collections::HashSet;
use std::path::{Path, PathBuf};

pub use command::{load_compared_fasta, run, ExactParams};
pub use flanks::{FlankMode, RssElement, Side, Spacer, Spacers};
pub use frequencies::Thresholds;
pub use scan::BorderRow;
pub use signal::{Evidence, SpacerEvidence, SpacerRule};
pub use summarize::ThresholdOptions;
pub use tables::border_table;
pub use thresholds::ShareRule;

use self::flanks::Layout;
use self::messages::log_border_statistics;
use self::rows::{CountRow, Shown};
use crate::columns;
use crate::columns::counts::CountThresholds;
use crate::error::Result;
use crate::frame::Frame;
use crate::info;
use crate::io::tsv::write_tsv_gz;
use crate::logging::with_thousands;
use crate::seq::{Allele, GeneType, Reads};

/// Settings of the search itself, which `discover dgenes` uses as well.
/// There are no defaults: every command states what it asks for, in its
/// own terms, and names the options its user sets the thresholds with.
#[derive(Debug, Clone)]
pub struct ExactSearchSettings {
    pub gene: GeneType,
    /// Minimum reads and ratios, for an allele and for its flank variants.
    pub thresholds: CountThresholds,
    /// The options that set these thresholds in the command that runs
    /// the search, for what is said about them.
    pub options: ThresholdOptions,
    /// Bases reported on the side without a recombination signal.
    pub far_side_bases: usize,
    /// What is reported on the side of the signal: parts of it (`--rss`)
    /// or a number of bases (`--rss-side-bases`).
    pub rss_side: FlankMode,
    /// How the spacers of the signals are known (`--spacer-bases`).
    pub spacer_bases: SpacerRule,
    /// Maximum number of flank variants reported per allele.
    pub flank_variants: usize,
    /// Alleles/genes exempt from ratio thresholds (`--allele-thresholds`).
    pub allele_thresholds: Thresholds,
    /// The sequences of the file of `--compare-fasta`, for the column
    /// `in_compared_fasta`.
    pub compared_fasta: Option<HashSet<String>>,
    /// Bases at each end of a read that what is reported on the side of
    /// the signal stays clear of; 0 for none.
    pub read_border: usize,
    /// Shorten a number of bases on the side of the signal gene by gene,
    /// so that this share of the reads of a gene stays clear of the
    /// border (`--adjust-rss-side`, with the share of `--adjust-share`).
    pub adjust_rss_side: Option<f64>,
    /// Write every match before the thresholds to this path (gzip;
    /// `--write-unfiltered`).
    pub write_unfiltered: Option<PathBuf>,
}

/// Result of the core search.
pub struct ExactSearch {
    /// One row per allele (and flank variant) passing the thresholds.
    pub counts: Vec<CountRow>,
    /// The same before the thresholds: every allele found in any donor.
    pub found: Vec<CountRow>,
    /// Border-filter statistics per donor and gene (with a read border).
    pub border: Vec<BorderRow>,
    /// What the reads show of the spacers of the genes, where they were
    /// asked.
    pub spacers: Option<SpacerEvidence>,
    /// The columns of what the reads show beside the alleles: the parts
    /// of every row.
    pub layout: Layout,
    /// Whether the rows say if their sequence is in the file of
    /// `--compare-fasta`.
    pub compared: bool,
}

/// Why a search reports no allele. A search that finds nothing has not
/// failed: what follows from it is for the command to say, in its own
/// words and with its own remedies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Nothing {
    /// No sequence of the database lies unchanged in any read.
    InNoRead,
    /// They lie in reads, at this many places, and the read border left
    /// none of the places to count: another fault with another remedy.
    BehindTheBorder { places: usize },
    /// Alleles were found and counted, this many, but none in reads
    /// enough for the thresholds; the most reads of one in a donor.
    BelowTheThresholds { alleles: usize, most_reads: i64 },
}

impl ExactSearch {
    /// Why no allele is reported; `None` when one is.
    pub fn nothing(&self) -> Option<Nothing> {
        if !self.counts.is_empty() {
            return None;
        }
        if !self.found.is_empty() {
            let alleles: HashSet<&str> = self.found.iter().map(|row| row.allele.as_str()).collect();
            let most_reads = self.found.iter().map(|row| row.count).max().unwrap_or(0);
            return Some(Nothing::BelowTheThresholds {
                alleles: alleles.len(),
                most_reads,
            });
        }
        let places: usize = self.border.iter().map(|row| row.matched_total).sum();
        Some(if places == 0 {
            Nothing::InNoRead
        } else {
            Nothing::BehindTheBorder { places }
        })
    }

    /// The rows that are reported, as a table.
    pub fn table(&self) -> Result<Frame> {
        self.table_of(&self.counts)
    }

    /// Rows of this search as a table, in its columns.
    pub fn table_of(&self, rows: &[CountRow]) -> Result<Frame> {
        tables::count_table(rows, &self.layout, self.compared)
    }
}

impl Nothing {
    /// What was found, in words that hold in every command; the command
    /// adds what its user can do about it.
    pub fn said(&self, settings: &ExactSearchSettings) -> String {
        match *self {
            Nothing::InNoRead => {
                "none of the database sequences occurs unchanged in any read".to_string()
            }
            Nothing::BehindTheBorder { places } => format!(
                "the database sequences occur unchanged at {} in the reads, but none of them is counted: at every one the bases reported beside the allele, on the side of the recombination signal, reach into the {} {} at the end of the read that are kept clear, or the read ends before them",
                if places == 1 {
                    "1 place".to_string()
                } else {
                    format!("{} places", with_thousands(places))
                },
                settings.read_border,
                if settings.read_border == 1 { "base" } else { "bases" },
            ),
            Nothing::BelowTheThresholds {
                alleles,
                most_reads,
            } => format!(
                "{} of the database {} unchanged in reads, but none in reads enough for the thresholds ({}): the most reads of an allele in a donor are {}",
                if alleles == 1 {
                    "1 allele".to_string()
                } else {
                    format!("{} alleles", with_thousands(alleles))
                },
                if alleles == 1 { "occurs" } else { "occur" },
                settings.options.in_force(&settings.thresholds),
                most_reads
            ),
        }
    }
}

/// The alleles of a database that are looked for, with what is said of
/// those that are not.
fn searched_in(db: &[Allele], gene: GeneType) -> Result<searched::Searched> {
    let searched = searched::Searched::of(db, gene)?;
    for message in searched.messages(db) {
        info!("{message}");
    }
    Ok(searched)
}

/// Search every read for every allele and summarise per donor.
pub fn exact_search(
    table: &Reads,
    db: &[Allele],
    settings: &ExactSearchSettings,
) -> Result<ExactSearch> {
    search(table, db, &searched_in(db, settings.gene)?, settings)
}

/// [`exact_search`] with the alleles that are looked for already worked
/// out.
fn search(
    table: &Reads,
    db: &[Allele],
    searched: &searched::Searched,
    settings: &ExactSearchSettings,
) -> Result<ExactSearch> {
    info!(
        "Thresholds for {} genes: {}",
        settings.gene,
        settings.options.in_force(&settings.thresholds)
    );
    let scanned = scan::scan(
        table,
        db,
        searched,
        &scan::ScanSettings {
            gene: settings.gene,
            far_side_bases: settings.far_side_bases,
            rss_side: &settings.rss_side,
            spacer_bases: settings.spacer_bases,
            read_border: settings.read_border,
            adjust_rss_side: settings.adjust_rss_side,
            keep_unfiltered: settings.write_unfiltered.is_some(),
        },
    )?;
    log_border_statistics(&scanned.border);
    if let (Some(path), Some(shown)) = (&settings.write_unfiltered, &scanned.unfiltered) {
        write_unfiltered(path, shown, &scanned.layout)?;
    }
    let found = summarize::counted(
        scanned.versions,
        &scanned.layout,
        settings.compared_fasta.as_ref(),
    );
    let counts = summarize::filter_and_rank(
        found.clone(),
        &summarize::CountFilters {
            thresholds: settings.thresholds,
            options: settings.options,
            allele_thresholds: &settings.allele_thresholds,
            flank_variants: settings.flank_variants,
        },
    );
    Ok(ExactSearch {
        counts,
        found,
        border: scanned.border,
        spacers: scanned.spacers,
        layout: scanned.layout,
        compared: settings.compared_fasta.is_some(),
    })
}

/// Write every match before the thresholds (`--write-unfiltered`), when
/// there is one.
fn write_unfiltered(path: &Path, shown: &[Shown], layout: &Layout) -> Result<()> {
    if shown.is_empty() {
        return Ok(());
    }
    let table = columns::published(
        &tables::unfiltered_table(shown, layout)?,
        &[("db_name", columns::ALLELE_NAME)],
        &[],
    )?;
    write_tsv_gz(path, &table)?;
    info!(
        "Matches before the thresholds written to {}",
        path.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings(border: usize) -> ExactSearchSettings {
        ExactSearchSettings {
            gene: GeneType::D,
            thresholds: CountThresholds::same(50, 0.0),
            options: ThresholdOptions {
                min_count: "--train-min-count",
                min_ratio: None,
                min_full_count: None,
                min_full_ratio: None,
                own_thresholds: None,
            },
            far_side_bases: 13,
            rss_side: FlankMode::all_rss(),
            spacer_bases: SpacerRule::FromReads,
            flank_variants: 1,
            allele_thresholds: Thresholds::new(),
            compared_fasta: None,
            read_border: border,
            adjust_rss_side: None,
            write_unfiltered: None,
        }
    }

    fn found(rows: &[(&str, i64)], passing: usize, places: usize) -> ExactSearch {
        let rows: Vec<CountRow> = rows
            .iter()
            .map(|&(name, count)| CountRow {
                well: "1".to_string(),
                donor: "D1".to_string(),
                gene: "G".to_string(),
                allele: name.to_string(),
                sequence: String::new(),
                parts: Vec::new(),
                count,
                full_count: count,
                ratio: 1.0,
                full_ratio: 1.0,
                in_compared_fasta: None,
                flank_index: None,
                read_errors: None,
            })
            .collect();
        ExactSearch {
            counts: rows[..passing].to_vec(),
            found: rows,
            border: vec![BorderRow {
                donor: "D1".to_string(),
                gene: "G".to_string(),
                matched_total: places,
                accepted_total: 0,
            }],
            spacers: None,
            layout: Layout::of(GeneType::D, &FlankMode::all_rss(), 13),
            compared: false,
        }
    }

    /// A search that reports nothing says why as a value, and in words
    /// that name the options of the command that ran it.
    #[test]
    fn why_nothing_is_reported_is_told_apart() {
        let reported = found(&[("G*01", 60)], 1, 0);
        assert_eq!(reported.nothing(), None);
        assert_eq!(found(&[], 0, 0).nothing(), Some(Nothing::InNoRead));
        assert_eq!(
            found(&[], 0, 12).nothing(),
            Some(Nothing::BehindTheBorder { places: 12 })
        );
        // Two alleles in three rows, the most reads 12.
        let few = found(&[("G*01", 12), ("G*01", 12), ("G*02", 3)], 0, 0);
        let nothing = few.nothing().unwrap();
        assert_eq!(
            nothing,
            Nothing::BelowTheThresholds {
                alleles: 2,
                most_reads: 12
            }
        );
        assert_eq!(
            nothing.said(&settings(0)),
            "2 alleles of the database occur unchanged in reads, but none in reads enough for the thresholds (--train-min-count 50; the same for flank versions): the most reads of an allele in a donor are 12"
        );
        assert_eq!(
            Nothing::InNoRead.said(&settings(0)),
            "none of the database sequences occurs unchanged in any read"
        );
        let said = Nothing::BehindTheBorder { places: 1 }.said(&settings(1));
        assert!(
            said.starts_with("the database sequences occur unchanged at 1 place in the reads, but none of them is counted"),
            "{said}"
        );
        assert!(said.contains("the 1 base at the end of the read"), "{said}");
        // No word of another command's options.
        for nothing in [
            Nothing::InNoRead,
            Nothing::BehindTheBorder { places: 3 },
            nothing,
        ] {
            let said = nothing.said(&settings(5));
            assert!(!said.contains("--min-") && !said.contains("--r"), "{said}");
        }
    }
}
