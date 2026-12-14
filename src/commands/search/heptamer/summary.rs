//! The summary of `search heptamer`: one row per donor, sequence and
//! heptamer, with the columns every table of sequences has.

use std::collections::HashMap;

use super::identity::differences;
use crate::columns;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::columns::flank_versions::{self, Relation};
use crate::columns::read_quality::ReadErrors;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::info;
use crate::logging::with_thousands;
use crate::seq::{gene_of, Allele, Names};

/// How the summary names donor, gene, allele and sequence while it is
/// worked on: `db_name` is the allele of the database a sequence is, or is
/// nearest to.
const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "db_name",
    sequence: "sequence",
};

/// Share of the reads of the best sequence with the same nearest allele
/// in the same donor.
pub const RATIO_WITHIN_ALLELE: &str = "ratio_within_allele";

/// The thresholds on the rows of the summary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SummaryThresholds {
    /// Minimum reads of a sequence in a donor (`count`).
    pub min_count: i64,
    /// Minimum of those reads relative to the best sequence of the gene
    /// in the donor (`ratio`).
    pub min_ratio: f64,
    /// Minimum relative to the best sequence with the same nearest allele
    /// in the donor ([`RATIO_WITHIN_ALLELE`]).
    pub min_ratio_within_allele: f64,
}

/// Reads with the same values in these columns are one row of the
/// summary. The nearest allele follows from the sequence, so a row is a
/// donor, a sequence and a heptamer.
const SUMMED_BY: [&str; 5] = ["well", "case", "db_name", "sequence", "heptamer"];

/// The rows of the summary as they are gathered from the pieces of the
/// table of reads: of a piece only its groups are kept.
#[derive(Default)]
pub struct Summed {
    /// The groups of every piece, with their number of reads.
    groups: Vec<Frame>,
    /// The expected errors of the reads of every group, over all pieces.
    errors: Vec<Vec<Option<f64>>>,
}

impl Summed {
    /// Count the reads of a piece of the table of reads.
    pub fn add(&mut self, hits: &Frame) -> Result<()> {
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

    /// One row per donor, sequence and heptamer, with the columns every
    /// table of sequences has ([`crate::columns`]).
    ///
    /// The heptamer takes the place the flanks have elsewhere:
    /// `full_count` are the reads that show the sequence followed by this
    /// heptamer, `count` all reads of the sequence in the donor.
    pub fn summary(self, db: &[Allele], thresholds: &SummaryThresholds) -> Result<Frame> {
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

fn text(frame: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(frame
        .strs(name)?
        .iter()
        .map(|cell| cell.clone().unwrap_or_default())
        .collect())
}

/// Count the reads whose heptamer was not read at a base (an `N` stands
/// there) with the heptamer they agree with: the most abundant heptamer
/// of bases alone that follows the same sequence in the same donor and
/// has the bases the read has ([`flank_versions`]). A base that was not
/// read is no heptamer of its own, and no row. A heptamer that was read,
/// and read differently, stays a row: nothing is cut by `full_count`
/// here, and the row says what the read shows.
fn count_with_their_heptamer(summary: &mut Frame) -> Result<()> {
    let heptamers = text(summary, "heptamer")?;
    let counted = flank_versions::count_with_their_version(
        summary,
        &["well", "case", "db_name", "sequence"],
        &heptamers,
        |first, second| match flank_versions::relation_of(
            &[heptamers[first].as_str()],
            &[heptamers[second].as_str()],
        ) {
            Relation::Unread => Relation::Unread,
            _ => Relation::Apart,
        },
    )?;
    if counted.unread_versions > 0 {
        info!(
            "Reads whose heptamer was not read at a base (an N), counted with the heptamer they agree with: {} reads",
            with_thousands(counted.unread_reads as usize)
        );
    }
    Ok(())
}

fn summary_of(
    mut summary: Frame,
    full_count: Vec<i64>,
    read_errors: ReadErrors,
    db: &[Allele],
    thresholds: &SummaryThresholds,
) -> Result<Frame> {
    read_errors.push_columns(&mut summary)?;
    summary.push_column("full_count", Column::from_ints(full_count))?;
    // The rows were met in the order of the reads. Nothing may rest on
    // that order: from here on they stand in the order of their values.
    let mut summary = summary.sorted_asc(&SUMMED_BY)?;
    count_with_their_heptamer(&mut summary)?;
    let full_count: Vec<i64> = summary
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();

    let nearest = text(&summary, "db_name")?;
    let sequences = text(&summary, "sequence")?;
    summary.push_column(
        "gene",
        Column::from_strings(nearest.iter().map(|name| gene_of(name))),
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
    summary.push_column("full_ratio", Column::from_floats(full_ratio))?;
    summary.push_column(
        RATIO_WITHIN_ALLELE,
        Column::from_floats(within_allele.iter().copied()),
    )?;

    // What the sequence is called and how far it is from its nearest
    // allele: both follow from its bases.
    let of_database: HashMap<&str, &str> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.as_str()))
        .collect();
    let mut known: HashMap<(&str, &str), i64> = HashMap::new();
    let distance: Vec<i64> = nearest
        .iter()
        .zip(&sequences)
        .map(|(name, sequence)| {
            *known
                .entry((name.as_str(), sequence.as_str()))
                .or_insert_with(|| {
                    of_database.get(name.as_str()).map_or(0, |allele| {
                        differences(sequence.as_bytes(), allele.as_bytes()) as i64
                    })
                })
        })
        .collect();
    let named = Names::of_database(db).name_all(
        nearest
            .iter()
            .zip(&sequences)
            .map(|(name, sequence)| (name.as_str(), sequence.as_str())),
    );
    summary.push_column(columns::ALLELE_NAME, Column::from_strings(named))?;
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

#[cfg(test)]
mod tests {
    use super::*;

    const ALL: SummaryThresholds = SummaryThresholds {
        min_count: 1,
        min_ratio: 0.0,
        min_ratio_within_allele: 0.0,
    };

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHV1-1*01", "GGGGTTTTAAAACC"),
            Allele::new("IGHV1-1*02", "GGGGTTTTAAAAGG"),
        ]
    }

    /// Rows of the table of reads: `well case nearest sequence heptamer`,
    /// with expected errors that grow with the row.
    fn hits(rows: &[&str]) -> Frame {
        let cells: Vec<Vec<&str>> = rows.iter().map(|row| row.split(' ').collect()).collect();
        let column = |at: usize| Column::from_strings(cells.iter().map(|row| row[at]));
        Frame::from_columns([
            ("well", column(0)),
            ("case", column(1)),
            ("db_name", column(2)),
            ("sequence", column(3)),
            ("heptamer", column(4)),
            (
                "expected_errors",
                Column::Float((0..rows.len()).map(|row| Some(row as f64 / 2.0)).collect()),
            ),
        ])
        .unwrap()
    }

    fn cells(frame: &Frame, column: &str) -> Vec<String> {
        frame
            .column(column)
            .unwrap()
            .iter()
            .map(|cell| cell.text())
            .collect()
    }

    #[test]
    fn a_summary_gathered_from_pieces_is_the_summary_of_the_whole() {
        let hits = hits(&[
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACCA CACAGTG",
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "2 D2 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
        ]);
        let mut whole = Summed::default();
        whole.add(&hits).unwrap();
        let mut in_pieces = Summed::default();
        for rows in [[0, 1], [2, 3]] {
            in_pieces.add(&hits.take(&rows)).unwrap();
        }
        in_pieces.add(&hits.take(&[4])).unwrap();
        let whole = whole.summary(&db(), &ALL).unwrap();
        assert_eq!(whole.nrows(), 3);
        assert_eq!(in_pieces.summary(&db(), &ALL).unwrap(), whole);
    }

    #[test]
    fn a_sequence_is_named_and_measured_by_its_bases() {
        let hits = hits(&[
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "1 D1 IGHV1-1*02 GGGGTTTTAAAAGG CACAGTG",
            // One base more than the first allele has.
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACCT CACAATG",
        ]);
        let mut summed = Summed::default();
        summed.add(&hits).unwrap();
        let summary = summed.summary(&db(), &ALL).unwrap();
        assert_eq!(
            cells(&summary, "allele_name"),
            ["IGHV1-1*01", "IGHV1-1*01_S3399", "IGHV1-1*02"]
        );
        assert_eq!(cells(&summary, "db_distance"), ["0", "1", "0"]);
        assert_eq!(cells(&summary, "count"), ["2", "1", "1"]);
        assert_eq!(cells(&summary, "gene_count"), ["4"; 3]);
        // The sequence with one base more beside the allele it is nearest to.
        assert_eq!(cells(&summary, RATIO_WITHIN_ALLELE), ["1.0", "0.5", "1.0"]);
        assert_eq!(cells(&summary, "db_differences"), ["", "14_15insT", ""]);
    }

    #[test]
    fn the_order_of_the_reads_does_not_decide_the_rows() {
        let rows = [
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAGTG",
            "1 D1 IGHV1-1*01 GGGGTTTTAAAACC CACAATG",
            "2 D2 IGHV1-1*02 GGGGTTTTAAAAGG CACAGTG",
            "1 D1 IGHV1-1*02 GGGGTTTTAAAAGG CACAGTG",
        ];
        let summary_of = |order: [usize; 4]| {
            let mut summed = Summed::default();
            summed.add(&hits(&rows).take(&order)).unwrap();
            // The expected errors belong to the reads, not to their place.
            let mut summary = summed.summary(&db(), &ALL).unwrap();
            for column in crate::columns::read_quality::READ_ERROR_COLUMNS {
                summary = summary
                    .select(
                        &summary
                            .names()
                            .iter()
                            .filter(|name| name.as_str() != column)
                            .cloned()
                            .collect::<Vec<_>>(),
                    )
                    .unwrap();
            }
            summary
        };
        let first = summary_of([0, 1, 2, 3]);
        // Two heptamers with one read each: the order of their bases
        // decides which is the first version, not the order of the reads.
        assert_eq!(cells(&first, "heptamer")[..2], ["CACAATG", "CACAGTG"]);
        assert_eq!(cells(&first, "flank_index")[..2], ["1", "2"]);
        for order in [[1, 0, 3, 2], [3, 2, 1, 0], [2, 0, 3, 1]] {
            assert_eq!(summary_of(order), first, "{order:?}");
        }
    }
}
