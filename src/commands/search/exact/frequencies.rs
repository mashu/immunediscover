//! The filters of `search exact` built on the plate columns
//! ([`crate::columns::plate`]).
//!
//! The plate columns say how a row stands among the rows of the table:
//! its share of the gene's reads, its reads beside what is usual across
//! donors. A filter on them takes rows out, and the totals and medians of
//! the rows that are left change with that. So the columns are computed
//! and the filters applied again until every row that is left passes
//! them: the table that is written holds the columns of its own rows, and
//! no row in it fails a filter as its columns stand.

use std::collections::{BTreeMap, HashMap};

use super::summarize::COLUMNS;
use crate::columns::plate::{add_plate_context, locus_rows};
use crate::commands::search::some_of;
use crate::error::Result;
use crate::frame::Frame;
use crate::info;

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
fn announce(option: &str, column: &str, thresholds: &Thresholds, frame: &Frame) -> Result<()> {
    if thresholds.is_empty() {
        return Ok(());
    }
    let mut met: BTreeMap<&str, f64> = BTreeMap::new();
    for row in 0..frame.nrows() {
        let db_name = frame.value(row, "db_name")?.text();
        let gene = frame.value(row, "gene")?.text();
        for name in [db_name, gene] {
            if let Some((entry, value)) = thresholds.get_key_value(&name) {
                met.insert(entry.as_str(), *value);
                break;
            }
        }
    }
    if met.is_empty() {
        info!("{option}: no entry of the table names an allele or gene of the result");
        return Ok(());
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
    Ok(())
}

/// The filters on the plate columns, as the command line gives them.
#[derive(Debug, Clone, Copy)]
pub struct FrequencyFilters<'a> {
    /// `--gene-prefix`, when given: the genes whose reads are a donor's
    /// reads. The two median filters are for these genes only.
    pub gene_prefix: Option<&'a str>,
    /// The table of `--allele-thresholds`, when given.
    pub allele_thresholds: Option<&'a Thresholds>,
    /// The table of `--gene-thresholds`, when given.
    pub gene_thresholds: Option<&'a Thresholds>,
    pub min_allele_median_ratio: f64,
    pub min_gene_median_ratio: f64,
}

/// The options in the order their filters are applied.
const OPTIONS: [&str; 4] = [
    "--allele-thresholds",
    "--gene-thresholds",
    "--min-allele-median-ratio",
    "--min-gene-median-ratio",
];

impl FrequencyFilters<'_> {
    /// Which of the filters apply at all: the two tables when given, the
    /// two ratios always (they have defaults).
    fn in_force(&self) -> [bool; 4] {
        [
            self.allele_thresholds.is_some(),
            self.gene_thresholds.is_some(),
            true,
            true,
        ]
    }

    /// For every row of a table with the plate columns: the first filter
    /// it fails, `None` when it passes all.
    fn verdicts(&self, frame: &Frame) -> Result<Vec<Option<usize>>> {
        let names = frame.strs("db_name")?;
        let genes = frame.strs("gene")?;
        let inside = locus_rows(frame, "db_name", self.gene_prefix)?;
        let share_of_gene = frame.floats("allele_share_of_gene")?;
        let share_of_case = frame.floats("gene_share_of_case")?;
        let allele_ratio = frame.floats("allele_to_cross_case_median_ratio")?;
        let gene_ratio = frame.floats("gene_to_cross_case_median_ratio")?;
        // A value that is not known (a share of no reads) fails nothing:
        // there is nothing to hold against the row.
        let at_least = |value: Option<f64>, least: f64| value.is_none_or(|value| value >= least);
        Ok((0..frame.nrows())
            .map(|row| {
                let name = names[row].as_deref().unwrap_or_default();
                let gene = genes[row].as_deref().unwrap_or_default();
                let listed = |table: Option<&Thresholds>| {
                    table.and_then(|table| threshold_for(table, name, gene))
                };
                let passes = [
                    listed(self.allele_thresholds)
                        .is_none_or(|least| at_least(share_of_gene[row], least)),
                    listed(self.gene_thresholds)
                        .is_none_or(|least| at_least(share_of_case[row], least)),
                    !inside[row] || at_least(allele_ratio[row], self.min_allele_median_ratio),
                    !inside[row] || at_least(gene_ratio[row], self.min_gene_median_ratio),
                ];
                passes.iter().position(|passed| !passed)
            })
            .collect())
    }
}

/// What the filters did: the rows each took out, and how often the
/// columns had to be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Filtered {
    /// Rows before the filters.
    pub rows: usize,
    /// Rows taken out by each of [`OPTIONS`], in that order.
    pub removed: [usize; 4],
    /// Times the filters were applied until every row passed.
    pub rounds: usize,
}

/// Add the plate columns to `counts` and apply the filters on them, as
/// often as it takes for every row that is left to pass. The table that
/// comes back holds the plate columns of its own rows.
pub fn apply_frequency_filters(
    counts: &Frame,
    filters: &FrequencyFilters<'_>,
) -> Result<(Frame, Filtered)> {
    let mut rows = counts.clone();
    let mut done = Filtered {
        rows: counts.nrows(),
        removed: [0; 4],
        rounds: 0,
    };
    loop {
        let mut with_columns = rows.clone();
        add_plate_context(&mut with_columns, &COLUMNS, filters.gene_prefix)?;
        if done.rounds == 0 {
            for (option, column, table) in [
                (
                    OPTIONS[0],
                    "allele_share_of_gene",
                    filters.allele_thresholds,
                ),
                (OPTIONS[1], "gene_share_of_case", filters.gene_thresholds),
            ] {
                if let Some(table) = table {
                    announce(option, column, table, &with_columns)?;
                }
            }
        }
        done.rounds += 1;
        let verdicts = filters.verdicts(&with_columns)?;
        if verdicts.iter().all(Option::is_none) {
            return Ok((with_columns, done));
        }
        for failed in verdicts.iter().flatten() {
            done.removed[*failed] += 1;
        }
        let keep: Vec<bool> = verdicts.iter().map(Option::is_none).collect();
        rows = rows.filter(&keep);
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
                messages.push(format!("{option}: {kept} of {before} rows kept"));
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

    /// Write [`Filtered::messages`] to the log.
    pub fn say(&self, filters: &FrequencyFilters<'_>) {
        for message in self.messages(filters) {
            info!("{message}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn only(gene_prefix: Option<&str>) -> FrequencyFilters<'_> {
        FrequencyFilters {
            gene_prefix,
            allele_thresholds: None,
            gene_thresholds: None,
            min_allele_median_ratio: 0.1,
            min_gene_median_ratio: 0.1,
        }
    }

    fn table(rows: &[(&str, &str, i64)]) -> Frame {
        let gene = |name: &str| name.split('*').next().unwrap_or_default().to_string();
        Frame::from_columns([
            (
                "well",
                Column::from_strings(rows.iter().map(|row| row.0.to_string())),
            ),
            ("case", Column::from_strings(rows.iter().map(|row| row.0))),
            (
                "db_name",
                Column::from_strings(rows.iter().map(|row| row.1)),
            ),
            (
                "sequence",
                Column::from_strings(rows.iter().map(|row| format!("sequence of {}", row.1))),
            ),
            (
                "gene",
                Column::from_strings(rows.iter().map(|row| gene(row.1))),
            ),
            ("count", Column::from_ints(rows.iter().map(|row| row.2))),
        ])
        .unwrap()
    }

    fn names(frame: &Frame) -> Vec<(String, String)> {
        let case = frame.strs("case").unwrap();
        let name = frame.strs("db_name").unwrap();
        (0..frame.nrows())
            .map(|row| (case[row].clone().unwrap(), name[row].clone().unwrap()))
            .collect()
    }

    /// Donor D1: A*01 (30), A*02 (10), B*01 (20) and the control CTRL*01
    /// (50). Donor D2: A*01 (8). Donor D3: the control alone (40).
    fn counts() -> Frame {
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
        let (kept, done) = apply_frequency_filters(&counts(), &filters).unwrap();
        // Only locus alleles enter the donor total, each once: 30 + 10.
        assert_eq!(kept.ints("case_count").unwrap()[0], Some(40));
        // B and CTRL are outside the locus "A": the median filters do not
        // apply to them, so the control gene is still there for
        // --reference-genes, also in the donor that has nothing else.
        assert_eq!(names(&kept).len(), 6);
        assert_eq!(done.removed, [0; 4]);
        // Only the filters in force are spoken of.
        assert_eq!(
            done.messages(&filters),
            [
                "--min-allele-median-ratio: 6 of 6 rows kept",
                "--min-gene-median-ratio: 6 of 6 rows kept"
            ]
        );
    }

    #[test]
    fn a_table_of_thresholds_is_held_to_the_rows_it_names() {
        let expected: Thresholds = [("A*02".to_string(), 0.3), ("B".to_string(), 0.5)].into();
        let deletion: Thresholds = [("B".to_string(), 0.5)].into();
        let mut filters = only(None);
        filters.allele_thresholds = Some(&expected);
        let (kept, done) = apply_frequency_filters(&counts(), &filters).unwrap();
        // A*02 has a quarter of the reads of its gene; B*01 has all of B.
        assert!(!names(&kept).contains(&("D1".to_string(), "A*02".to_string())));
        assert_eq!(kept.nrows(), 5);
        assert_eq!(done.removed, [1, 0, 0, 0]);
        // The columns are those of the rows that are left: A*01 is now
        // the whole of its gene in D1.
        assert_eq!(kept.ints("gene_count").unwrap()[0], Some(30));
        assert_eq!(kept.floats("allele_share_of_gene").unwrap()[0], Some(1.0));
        assert_eq!(
            done.messages(&filters)[0],
            "--allele-thresholds: 5 of 6 rows kept"
        );

        // B has 20 of the 110 reads of D1: below the half asked for.
        let mut filters = only(None);
        filters.gene_thresholds = Some(&deletion);
        let (kept, done) = apply_frequency_filters(&counts(), &filters).unwrap();
        assert!(!names(&kept).contains(&("D1".to_string(), "B*01".to_string())));
        assert_eq!(done.removed, [0, 1, 0, 0]);
        assert_eq!(kept.ints("case_count").unwrap()[0], Some(90));
    }

    #[test]
    fn rows_go_until_every_row_left_passes_and_the_columns_are_those_of_the_table() {
        // Three donors carry the allele, one has a hundredth of their
        // reads, three hold traces. The traces pull the median down to
        // the row in the middle, so that row passes at first; without
        // them it stands beside the carriers, with less than a tenth.
        let rows: Vec<(String, &str, i64)> = [2000, 2000, 2000, 90, 4, 4, 4]
            .iter()
            .enumerate()
            .map(|(donor, &count)| (format!("D{donor}"), "A*01", count))
            .collect();
        let rows: Vec<(&str, &str, i64)> = rows.iter().map(|r| (r.0.as_str(), r.1, r.2)).collect();
        let filters = only(None);
        let (kept, done) = apply_frequency_filters(&table(&rows), &filters).unwrap();
        assert_eq!(kept.ints("count").unwrap(), [2000, 2000, 2000].map(Some));
        assert_eq!(done.removed, [0, 0, 4, 0]);
        assert_eq!(done.rounds, 3);
        // No row of the table fails the filter as its columns stand.
        let ratios = kept.floats("allele_to_cross_case_median_ratio").unwrap();
        assert!(ratios.iter().all(|ratio| ratio.unwrap() >= 0.1));
        assert_eq!(
            kept.floats("cross_case_median_allele_count").unwrap()[0],
            Some(2000.0)
        );
        let messages = done.messages(&filters);
        assert_eq!(messages[0], "--min-allele-median-ratio: 3 of 7 rows kept");
        assert!(messages[2].contains("applied 2 times"), "{messages:?}");
    }

    #[test]
    fn names_outside_the_prefix_do_not_empty_the_table() {
        // No name starts with the prefix: no row is counted as a read of
        // its donor, and no row is lost for that.
        let filters = only(Some("IG"));
        let (kept, _) = apply_frequency_filters(&counts(), &filters).unwrap();
        assert_eq!(kept.nrows(), 6);
        assert!(kept
            .floats("gene_share_of_case")
            .unwrap()
            .iter()
            .all(Option::is_none));
    }
}
