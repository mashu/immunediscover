//! The filters of `search exact` built on the plate columns
//! ([`crate::columns::plate`]).
//!
//! The plate columns say how a row stands among the rows of the table:
//! its share of the gene's reads, and what is usual across donors. Three
//! of the filters ask one question at three levels, each against the
//! median of the donors: has the well reads enough to say anything
//! (`--min-donor-median-ratio`), and in a well that has, is the share of
//! the gene, or of the allele, more than a trace
//! (`--min-gene-median-ratio`, `--min-allele-median-ratio`)? A well that
//! is all but empty goes as a whole and is named: what stands in it may
//! have come from the other wells, and a part of its alleles would look
//! like a genotype.
//!
//! A filter on them takes rows out, and the totals and medians of
//! the rows that are left change with that. So the columns are computed
//! and the filters applied again until every row that is left passes
//! them: the table that is written holds the columns of its own rows, and
//! no row in it fails a filter as its columns stand.

use std::collections::{BTreeMap, HashMap};

use super::plate::Plate;
use super::rows::CountRow;
use crate::commands::search::some_of;
use crate::error::Result;
use crate::{info, warn};

/// Per-allele or per-gene thresholds read from an expectation table.
pub type Thresholds = HashMap<String, f64>;

/// Threshold for a row: allele entry first, then gene entry; `None` for
/// a row the table does not name.
fn threshold_for(thresholds: &Thresholds, db_name: &str, gene: &str) -> Option<f64> {
    thresholds
        .get(db_name)
        .or_else(|| thresholds.get(gene))
        .copied()
}

/// Say once which thresholds of a table are in force: every entry that
/// meets an allele of the result, with its threshold. Not once per row.
fn announce(option: &str, column: &str, thresholds: &Thresholds, rows: &[CountRow]) {
    if thresholds.is_empty() {
        return;
    }
    let mut met: BTreeMap<&str, f64> = BTreeMap::new();
    for row in rows {
        for name in [&row.allele, &row.gene] {
            if let Some((entry, value)) = thresholds.get_key_value(name) {
                met.insert(entry.as_str(), *value);
                break;
            }
        }
    }
    if met.is_empty() {
        info!("{option}: no entry of the table names an allele or gene of the result");
        return;
    }
    let named = met
        .iter()
        .map(|(name, value)| format!("{name} at least {value}"));
    info!(
        "{option}: {column} is held to the threshold of the table for {} of its {} entries: {}",
        met.len(),
        thresholds.len(),
        some_of(named)
    );
}

/// The filters on the plate columns, as the command line gives them.
#[derive(Debug, Clone, Copy)]
pub struct FrequencyFilters<'a> {
    /// `--gene-prefix`, when given: the genes whose reads are a donor's
    /// reads. The three median filters are for these genes only.
    pub gene_prefix: Option<&'a str>,
    /// The table of `--allele-thresholds`, when given.
    pub allele_thresholds: Option<&'a Thresholds>,
    /// The table of `--gene-thresholds`, when given.
    pub gene_thresholds: Option<&'a Thresholds>,
    pub min_donor_median_ratio: f64,
    pub min_allele_median_ratio: f64,
    pub min_gene_median_ratio: f64,
}

/// The options in the order their filters are applied: the well before
/// what stands in it.
const OPTIONS: [&str; 5] = [
    BY_DONOR,
    "--allele-thresholds",
    "--gene-thresholds",
    "--min-allele-median-ratio",
    "--min-gene-median-ratio",
];

/// The filter that takes out a well as a whole.
const BY_DONOR: &str = "--min-donor-median-ratio";

impl FrequencyFilters<'_> {
    /// Which of the filters apply at all: the two tables when given, the
    /// three ratios always (they have defaults).
    fn in_force(&self) -> [bool; 5] {
        [
            true,
            self.allele_thresholds.is_some(),
            self.gene_thresholds.is_some(),
            true,
            true,
        ]
    }

    /// For every row, with its plate columns: the first filter it
    /// fails, `None` when it passes all.
    fn verdicts(&self, rows: &[CountRow], plate: &Plate) -> Vec<Option<usize>> {
        // A value that is not known (a share of no reads) fails nothing:
        // there is nothing to hold against the row.
        let at_least = |value: Option<f64>, least: f64| value.is_none_or(|value| value >= least);
        rows.iter()
            .enumerate()
            .map(|(number, row)| {
                let inside = self
                    .gene_prefix
                    .is_none_or(|prefix| row.allele.starts_with(prefix));
                let listed = |table: Option<&Thresholds>| {
                    table.and_then(|table| threshold_for(table, &row.allele, &row.gene))
                };
                let passes = [
                    !inside
                        || at_least(
                            plate.donor_to_cross_donor_median_ratio[number],
                            self.min_donor_median_ratio,
                        ),
                    listed(self.allele_thresholds)
                        .is_none_or(|least| at_least(plate.allele_share_of_gene[number], least)),
                    listed(self.gene_thresholds)
                        .is_none_or(|least| at_least(plate.gene_share_of_donor[number], least)),
                    !inside
                        || at_least(
                            plate.allele_to_cross_donor_median_ratio[number],
                            self.min_allele_median_ratio,
                        ),
                    !inside
                        || at_least(
                            plate.gene_to_cross_donor_median_ratio[number],
                            self.min_gene_median_ratio,
                        ),
                ];
                passes.iter().position(|passed| !passed)
            })
            .collect()
    }
}

/// What the filters did: the rows each took out, and how often the
/// columns had to be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Filtered {
    /// Rows before the filters.
    pub rows: usize,
    /// Rows taken out by each of [`OPTIONS`], in that order.
    pub removed: [usize; 5],
    /// The wells that `--min-donor-median-ratio` took out.
    pub nearly_empty: Vec<NearlyEmpty>,
    /// Times the filters were applied until every row passed.
    pub rounds: usize,
}

/// A well with so few reads beside the others that nothing of it is
/// reported.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NearlyEmpty {
    pub well: String,
    pub donor: String,
    /// Its reads of alleles that passed the thresholds.
    pub reads: i64,
}

impl NearlyEmpty {
    /// How the log names it: by the well, or by the donor in a table that
    /// does not say where its donors sit.
    fn name(&self) -> String {
        match self.well.as_str() {
            "" => self.donor.clone(),
            well => format!("well {well}"),
        }
    }
}

/// Work out the plate columns of `counts` and apply the filters on them,
/// as often as it takes for every row that is left to pass. Returns the
/// rows that are left, with their own plate columns.
pub fn apply_frequency_filters(
    counts: Vec<CountRow>,
    filters: &FrequencyFilters<'_>,
) -> Result<(Vec<CountRow>, Plate, Filtered)> {
    let mut done = Filtered {
        rows: counts.len(),
        removed: [0; 5],
        nearly_empty: Vec::new(),
        rounds: 0,
    };
    let mut rows = counts;
    loop {
        let plate = Plate::of(&rows, filters.gene_prefix)?;
        if done.rounds == 0 {
            for (option, column, table) in [
                (
                    "--allele-thresholds",
                    "allele_share_of_gene",
                    filters.allele_thresholds,
                ),
                (
                    "--gene-thresholds",
                    "gene_share_of_donor",
                    filters.gene_thresholds,
                ),
            ] {
                if let Some(table) = table {
                    announce(option, column, table, &rows);
                }
            }
        }
        done.rounds += 1;
        let verdicts = filters.verdicts(&rows, &plate);
        if verdicts.iter().all(Option::is_none) {
            return Ok((rows, plate, done));
        }
        for (number, failed) in verdicts.iter().enumerate() {
            let Some(failed) = *failed else { continue };
            done.removed[failed] += 1;
            if OPTIONS[failed] == BY_DONOR {
                let row = &rows[number];
                let gone = NearlyEmpty {
                    well: row.well.clone(),
                    donor: row.donor.clone(),
                    reads: plate.donor_count[number],
                };
                if !done.nearly_empty.contains(&gone) {
                    done.nearly_empty.push(gone);
                }
            }
        }
        rows = rows
            .into_iter()
            .zip(verdicts)
            .filter_map(|(row, failed)| failed.is_none().then_some(row))
            .collect();
    }
}

impl Filtered {
    /// What the log says: for every filter in force the rows it kept, and
    /// a line more when rows went in more than one round.
    pub fn messages(&self, filters: &FrequencyFilters<'_>) -> Vec<String> {
        let mut messages = Vec::new();
        let mut before = self.rows;
        for ((option, removed), in_force) in
            OPTIONS.iter().zip(self.removed).zip(filters.in_force())
        {
            if in_force {
                let kept = before - removed;
                messages.push(format!("{kept} of {before} rows pass {option}"));
                before = kept;
            }
        }
        // The last round only finds that every row passes.
        if self.rounds > 2 {
            messages.push(format!(
                "The filters above were applied {} times: taking rows out changes the totals and medians of the rows that stay, and every row of the table passes the filters as its columns now stand",
                self.rounds - 1
            ));
        }
        messages
    }

    /// The warning that names the wells of which nothing is reported.
    fn nearly_empty_message(&self, filters: &FrequencyFilters<'_>) -> Option<String> {
        if self.nearly_empty.is_empty() {
            return None;
        }
        let named = self
            .nearly_empty
            .iter()
            .map(|gone| format!("{} ({} reads)", gone.name(), gone.reads));
        Some(format!(
            "{} not reported: with less than {} times the reads a donor of this plate usually has, what stands in {} may have come from other wells, and of two alleles one can be missing by chance ({BY_DONOR}; 0 reports every well): {}",
            match self.nearly_empty.len() {
                1 => "1 well is".to_string(),
                wells => format!("{wells} wells are"),
            },
            filters.min_donor_median_ratio,
            if self.nearly_empty.len() == 1 { "it" } else { "them" },
            some_of(named)
        ))
    }

    /// Write [`Filtered::messages`] to the log, and what is not reported
    /// at all as a warning.
    pub fn say(&self, filters: &FrequencyFilters<'_>) {
        for message in self.messages(filters) {
            info!("{message}");
        }
        if let Some(message) = self.nearly_empty_message(filters) {
            warn!("{message}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::plate::plate_table;
    use super::*;
    use crate::frame::Frame;

    fn only(gene_prefix: Option<&str>) -> FrequencyFilters<'_> {
        FrequencyFilters {
            gene_prefix,
            allele_thresholds: None,
            gene_thresholds: None,
            min_donor_median_ratio: 0.1,
            min_allele_median_ratio: 0.1,
            min_gene_median_ratio: 0.1,
        }
    }

    fn table(rows: &[(&str, &str, i64)]) -> Vec<CountRow> {
        let gene = |name: &str| name.split('*').next().unwrap_or_default().to_string();
        rows.iter()
            .map(|&(donor, name, count)| CountRow {
                well: donor.to_string(),
                donor: donor.to_string(),
                gene: gene(name),
                allele: name.to_string(),
                sequence: format!("sequence of {name}"),
                parts: Vec::new(),
                count,
                full_count: count,
                ratio: 1.0,
                full_ratio: 1.0,
                in_compared_fasta: None,
                flank_index: Some(1),
                read_errors: None,
            })
            .collect()
    }

    fn names(rows: &[CountRow]) -> Vec<(String, String)> {
        rows.iter()
            .map(|row| (row.donor.clone(), row.allele.clone()))
            .collect()
    }

    /// The rows that are left with their plate columns, as they are
    /// written.
    fn written(rows: &[CountRow], filters: &FrequencyFilters<'_>) -> Frame {
        plate_table(rows, filters.gene_prefix).unwrap()
    }

    /// Donor D1: A*01 (30), A*02 (10), B*01 (20) and the control CTRL*01
    /// (50). Donor D2: A*01 (8). Donor D3: the control alone (40).
    fn counts() -> Vec<CountRow> {
        table(&[
            ("D1", "A*01", 30),
            ("D1", "A*02", 10),
            ("D1", "B*01", 20),
            ("D1", "CTRL*01", 50),
            ("D2", "A*01", 8),
            ("D3", "CTRL*01", 40),
        ])
    }

    #[test]
    fn control_genes_stay_out_of_the_totals_but_in_the_table() {
        let filters = only(Some("A"));
        let (kept, _, done) = apply_frequency_filters(counts(), &filters).unwrap();
        let table = written(&kept, &filters);
        // Only locus alleles enter the donor total, each once: 30 + 10.
        assert_eq!(table.ints("donor_count").unwrap()[0], Some(40));
        // B and CTRL are outside the locus "A": the median filters do not
        // apply to them, so the control gene is still there for
        // --reference-genes, also in the donor that has nothing else.
        assert_eq!(names(&kept).len(), 6);
        assert_eq!(done.removed, [0; 5]);
        // Only the filters in force are spoken of.
        assert_eq!(
            done.messages(&filters),
            [
                "6 of 6 rows pass --min-donor-median-ratio",
                "6 of 6 rows pass --min-allele-median-ratio",
                "6 of 6 rows pass --min-gene-median-ratio"
            ]
        );
    }

    #[test]
    fn a_table_of_thresholds_is_held_to_the_rows_it_names() {
        let expected: Thresholds = [("A*02".to_string(), 0.3), ("B".to_string(), 0.5)].into();
        let deletion: Thresholds = [("B".to_string(), 0.5)].into();
        let mut filters = only(None);
        filters.allele_thresholds = Some(&expected);
        let (kept, _, done) = apply_frequency_filters(counts(), &filters).unwrap();
        let table = written(&kept, &filters);
        // A*02 has a quarter of the reads of its gene; B*01 has all of B.
        assert!(!names(&kept).contains(&("D1".to_string(), "A*02".to_string())));
        assert_eq!(kept.len(), 5);
        assert_eq!(done.removed, [0, 1, 0, 0, 0]);
        // The columns are those of the rows that are left: A*01 is now
        // the whole of its gene in D1.
        assert_eq!(table.ints("gene_count").unwrap()[0], Some(30));
        assert_eq!(table.floats("allele_share_of_gene").unwrap()[0], Some(1.0));
        assert_eq!(
            done.messages(&filters)[1],
            "5 of 6 rows pass --allele-thresholds"
        );

        // B has 20 of the 110 reads of D1: below the half asked for.
        let mut filters = only(None);
        filters.gene_thresholds = Some(&deletion);
        let (kept, _, done) = apply_frequency_filters(counts(), &filters).unwrap();
        let table = written(&kept, &filters);
        assert!(!names(&kept).contains(&("D1".to_string(), "B*01".to_string())));
        assert_eq!(done.removed, [0, 0, 1, 0, 0]);
        assert_eq!(table.ints("donor_count").unwrap()[0], Some(90));
    }

    #[test]
    fn rows_go_until_every_row_left_passes_and_the_columns_are_those_of_the_table() {
        // Three donors have the allele twice, one with 900 reads and
        // three with 400: half the reads usual for the allele are asked
        // for. The median is the row in the middle, with 900, which so
        // passes at first; without the three below it, it stands beside
        // the first three, with less than half. Every donor has as many
        // reads.
        let of_reads = |counts: [i64; 7]| -> Vec<CountRow> {
            let rows = counts.iter().enumerate().flat_map(|(donor, &count)| {
                let donor = format!("D{donor}");
                [
                    (donor.clone(), "A*01", count),
                    (donor, "B*01", 8000 - count),
                ]
            });
            let rows: Vec<(String, &str, i64)> = rows.collect();
            let rows: Vec<(&str, &str, i64)> =
                rows.iter().map(|r| (r.0.as_str(), r.1, r.2)).collect();
            table(&rows)
        };
        let mut filters = only(None);
        filters.min_allele_median_ratio = 0.5;
        let counts = of_reads([2000, 2000, 2000, 900, 400, 400, 400]);
        let (kept, _, done) = apply_frequency_filters(counts, &filters).unwrap();
        let table = written(&kept, &filters);
        assert_eq!(kept.iter().filter(|row| row.gene == "A").count(), 3);
        assert_eq!(done.removed, [0, 0, 0, 4, 0]);
        assert_eq!(done.rounds, 3);
        // No row of the table fails the filter as its columns stand.
        let ratios = table.floats("allele_to_cross_donor_median_ratio").unwrap();
        assert!(ratios.iter().all(|ratio| ratio.unwrap() >= 0.5));
        assert_eq!(
            table.floats("cross_donor_median_allele_count").unwrap()[0],
            Some(2000.0)
        );
        let messages = done.messages(&filters);
        assert_eq!(messages[1], "10 of 14 rows pass --min-allele-median-ratio");
        assert!(messages[3].contains("applied 2 times"), "{messages:?}");
        assert_eq!(done.nearly_empty_message(&filters), None);

        // Traces do not pull the median down: they are not counted as
        // reads of donors that have the allele, and go at once.
        let filters = only(None);
        let counts = of_reads([2000, 2000, 2000, 90, 4, 4, 4]);
        let (kept, _, done) = apply_frequency_filters(counts, &filters).unwrap();
        assert_eq!(kept.iter().filter(|row| row.gene == "A").count(), 3);
        assert_eq!((done.removed, done.rounds), ([0, 0, 0, 4, 0], 2));
    }

    /// Ten donors with two alleles of every gene, one of them with a
    /// tenth of the reads of the others: all its alleles are reported.
    /// (Held against the reads of the others, alleles of common genes
    /// fell below the limit and those of rare ones did not.)
    #[test]
    fn a_shallow_well_keeps_all_its_alleles_and_an_empty_one_none() {
        let depths = [100, 90, 110, 95, 105, 100, 90, 110, 10, 1];
        let rows: Vec<(String, String, i64)> = depths
            .iter()
            .enumerate()
            .flat_map(|(donor, depth)| {
                (0..6).map(move |allele| {
                    let gene = ["A", "B", "C"][allele / 2];
                    // An allele with half the reads of the other.
                    let part = [2, 1][allele % 2];
                    (
                        format!("D{donor}"),
                        format!("{gene}*0{}", 1 + allele % 2),
                        depth * part,
                    )
                })
            })
            .collect();
        let rows: Vec<(&str, &str, i64)> = rows
            .iter()
            .map(|row| (row.0.as_str(), row.1.as_str(), row.2))
            .collect();
        let mut filters = only(None);
        filters.min_donor_median_ratio = 0.05;
        filters.min_allele_median_ratio = 0.5;
        filters.min_gene_median_ratio = 0.5;
        let (kept, _, done) = apply_frequency_filters(table(&rows), &filters).unwrap();
        assert_eq!(kept.len(), 9 * 6);
        assert_eq!(done.removed, [6, 0, 0, 0, 0]);
        let said = done.nearly_empty_message(&filters).unwrap();
        assert!(
            said.starts_with("1 well is not reported: with less than 0.05 times the reads"),
            "{said}"
        );
        assert!(said.ends_with(": well D9 (9 reads)"), "{said}");
        // With 0 every well is reported.
        filters.min_donor_median_ratio = 0.0;
        let (kept, _, done) = apply_frequency_filters(table(&rows), &filters).unwrap();
        assert_eq!(kept.len(), 10 * 6);
        assert_eq!(done.nearly_empty, []);
    }

    #[test]
    fn names_outside_the_prefix_do_not_empty_the_table() {
        // No name starts with the prefix: no row is counted as a read of
        // its donor, and no row is lost for that.
        let filters = only(Some("IG"));
        let (kept, _, _) = apply_frequency_filters(counts(), &filters).unwrap();
        let table = written(&kept, &filters);
        assert_eq!(kept.len(), 6);
        assert!(table
            .floats("gene_share_of_donor")
            .unwrap()
            .iter()
            .all(Option::is_none));
    }
}
