//! The sequences of a table as `analyze chimera` takes them: every
//! sequence of a well once, and the wells of every donor.
//!
//! A table can hold a sequence of a well in several rows: one for every
//! version of its flanks (`--flank-variants` above 1), or one for every
//! name it goes by. Such rows are one sequence with one number of reads,
//! the `count` they share. Taken row by row, the sequence would be
//! joined from itself and its donor counted once for every row.
//!
//! A chimera is made in a well, so the two sequences it could be joined
//! from are looked for in the well, and its reads are held beside theirs
//! there. Where donors are counted, a donor is a `case`: a donor in two
//! wells is one donor.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::path::Path;

use super::chimera::{
    alone_in_a_well, in_donor, join_in, judge, Answer, Joined, Reported, Verdict,
};
use super::chimera_errors::{error_rate, Counted, ErrorRate, Level, Limit};
use super::chimera_hmm::Mutation;
use crate::error::{Error, Result};
use crate::frame::Frame;

/// A sequence of a well.
#[derive(Debug, Clone)]
struct Entry {
    /// The name of the row with the most reads; of several, the first by
    /// name.
    name: String,
    sequence: String,
    /// The largest `count` among its rows.
    reads: i64,
    rows: Vec<usize>,
}

impl Entry {
    /// The sequence as the measurement of the error rate takes it. At
    /// every level of counting, the one of its rows with the most reads
    /// stands for it. Its reads are those of the last level, and it is
    /// certain to be in the table when they pass the limits of every
    /// level.
    fn counted(&self, levels: &[&Vec<Level>], limits: &[Option<Limit>]) -> Counted<'_> {
        let mut reads = 0;
        let mut at_least = Some(0);
        for (level, limit) in levels.iter().zip(limits) {
            let best = self
                .rows
                .iter()
                .map(|&row| level[row])
                .max_by(|a, b| {
                    (a.reads, a.top.unwrap_or(0.0))
                        .partial_cmp(&(b.reads, b.top.unwrap_or(0.0)))
                        .expect("counts are numbers")
                })
                .expect("a sequence has a row");
            reads = best.reads;
            let needed = limit
                .zip(best.top)
                .map(|(limit, top)| limit.reads_needed(top));
            at_least = at_least
                .zip(needed)
                .map(|(held, needed): (i64, i64)| held.max(needed));
        }
        Counted {
            sequence: self.sequence.as_bytes(),
            reads,
            at_least,
        }
    }
}

/// A well: its donor, and its sequences in the order of their bases, as
/// numbers in the list of the plate.
#[derive(Debug, Clone)]
struct Well {
    donor: usize,
    entries: Vec<usize>,
}

/// The sequences of a table, well by well.
pub struct Plate {
    entries: Vec<Entry>,
    /// In the order of well and donor.
    wells: Vec<Well>,
    entry_of_row: Vec<usize>,
}

/// The cells of a column as text; a missing one is empty.
fn text(table: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(table
        .column(name)?
        .iter()
        .map(|value| {
            if value.is_missing() {
                String::new()
            } else {
                value.julia_string()
            }
        })
        .collect())
}

/// The cells of a column as whole numbers; one that is none is 0.
fn whole_numbers(table: &Frame, name: &str) -> Result<Vec<i64>> {
    Ok(text(table, name)?
        .iter()
        .map(|count| count.parse::<f64>().map_or(0, |count| count as i64))
        .collect())
}

/// What every row says of its reads at one level of counting: `reads`
/// is the column of the counts, `share` that of the shares. A table
/// without the shares gives them through its genes: the most abundant
/// sequence of a gene in a well is the one of its rows with the most
/// reads. `None` for a table with neither.
fn levels(table: &Frame, reads: &str, share: &str) -> Result<Option<Vec<Level>>> {
    let counts = whole_numbers(table, reads)?;
    if table.has_column(share) {
        let shares = table.floats(share)?;
        return Ok(Some(
            counts
                .iter()
                .zip(shares)
                .map(|(&reads, share)| Level::from_share(reads, share))
                .collect(),
        ));
    }
    if !table.has_column("gene") {
        return Ok(None);
    }
    let mut by = vec!["case", "gene"];
    if table.has_column("well") {
        by.insert(0, "well");
    }
    let tops = table
        .group_by(&by)?
        .broadcast(|rows| rows.iter().map(|&row| counts[row]).max().unwrap_or(0));
    Ok(Some(
        counts
            .iter()
            .zip(tops)
            .map(|(&reads, top)| Level {
                reads,
                top: (top > 0).then_some(top as f64),
            })
            .collect(),
    ))
}

impl Plate {
    /// Read the sequences per well from a table with the columns `case`,
    /// `allele_name`, `sequence` and `count` (and `well`). Without the
    /// column `well`, every donor is one well.
    pub fn read(table: &Frame) -> Result<Plate> {
        let cases = text(table, "case")?;
        let wells = if table.has_column("well") {
            text(table, "well")?
        } else {
            vec![String::new(); cases.len()]
        };
        let names = text(table, "allele_name")?;
        let sequences: Vec<String> = text(table, "sequence")?
            .into_iter()
            .map(|sequence| sequence.to_ascii_uppercase())
            .collect();
        let reads = whole_numbers(table, "count")?;
        // Everything in an order of its own, so that the order of the rows
        // decides nothing.
        let mut rows_of: BTreeMap<(&str, &str), BTreeMap<&str, Vec<usize>>> = BTreeMap::new();
        for row in 0..table.nrows() {
            rows_of
                .entry((wells[row].as_str(), cases[row].as_str()))
                .or_default()
                .entry(sequences[row].as_str())
                .or_default()
                .push(row);
        }
        let mut donors: BTreeMap<&str, usize> =
            cases.iter().map(|case| (case.as_str(), 0)).collect();
        for (number, donor) in donors.values_mut().enumerate() {
            *donor = number;
        }
        let mut plate = Plate {
            entries: Vec::new(),
            wells: Vec::new(),
            entry_of_row: vec![0; table.nrows()],
        };
        for ((_, case), by_sequence) in rows_of {
            let mut held = Vec::new();
            for (sequence, rows) in by_sequence {
                let named = rows
                    .iter()
                    .copied()
                    .min_by_key(|&row| (Reverse(reads[row]), names[row].as_str()))
                    .expect("a sequence has a row");
                for &row in &rows {
                    plate.entry_of_row[row] = plate.entries.len();
                }
                held.push(plate.entries.len());
                plate.entries.push(Entry {
                    name: names[named].clone(),
                    sequence: sequence.to_string(),
                    reads: reads[named],
                    rows,
                });
            }
            plate.wells.push(Well {
                donor: donors[case],
                entries: held,
            });
        }
        Ok(plate)
    }

    /// The sequences of a well.
    fn reported(&self, well: &Well) -> Vec<Reported<'_>> {
        well.entries
            .iter()
            .map(|&entry| {
                let entry = &self.entries[entry];
                Reported {
                    name: &entry.name,
                    sequence: entry.sequence.as_bytes(),
                    reads: entry.reads,
                }
            })
            .collect()
    }

    /// The error rate of the plate, measured on the copies with one
    /// error among its sequences; `Err` with their number when they are
    /// too few. A copy has at most `max_share` of the reads of the
    /// sequence it is a copy of. `table` is the table the plate was read
    /// from, `file` its name: a table that does not show the limits it
    /// was made with is refused.
    pub fn error_rate(
        &self,
        table: &Frame,
        file: &Path,
        max_share: f64,
    ) -> Result<std::result::Result<ErrorRate, usize>> {
        let refused = |why: &str| {
            Error::parse(
                file,
                format!("the error rate of the plate cannot be measured on this table. {why}, or run without --error-rate-from-plate"),
            )
        };
        if table.has_column("absorbed_reads") {
            return Err(refused(
                "It has the column 'absorbed_reads', so it was made with --absorb-errors: most copies with one error were counted with the sequence they are copies of, and the few that are left do not show how often a base is copied wrong. Make the table with `discover alleles` without --absorb-errors",
            ));
        }
        let missing = |share: &str| {
            refused(&format!(
                "It has neither the column '{share}' nor the column 'gene', so it does not show from which share of the reads of its gene on a sequence was reported, and without that limit the rate comes out too high. Use the table as `discover alleles` writes it"
            ))
        };
        let counts = levels(table, "count", "ratio")?.ok_or_else(|| missing("ratio"))?;
        let with_flanks = if table.has_column("full_count") {
            Some(levels(table, "full_count", "full_ratio")?.ok_or_else(|| missing("full_ratio"))?)
        } else {
            None
        };
        // The reads of a sequence with the same flanks are the smaller
        // number and have limits of their own: where the table has them,
        // the measurement is made on them, and a copy must pass the
        // limits of both levels with them.
        let levels: Vec<&Vec<Level>> = [Some(&counts), with_flanks.as_ref()]
            .into_iter()
            .flatten()
            .collect();
        let limits: Vec<Option<Limit>> = levels
            .iter()
            .map(|level| Limit::of(level.iter().copied()))
            .collect();
        let wells: Vec<(usize, Vec<Counted<'_>>)> = self
            .wells
            .iter()
            .map(|well| {
                let sequences = well
                    .entries
                    .iter()
                    .map(|&entry| self.entries[entry].counted(&levels, &limits))
                    .collect();
                (well.donor, sequences)
            })
            .collect();
        Ok(error_rate(
            wells
                .iter()
                .map(|(donor, sequences)| (*donor, sequences.as_slice())),
            max_share,
        ))
    }

    /// Judge every sequence. Returns, for every row of the table, the
    /// verdict of its sequence and what holds in its well. `mutation`
    /// says where the model takes its mutation rates from.
    pub fn judge(
        &self,
        min_overlap: usize,
        max_ratio: f64,
        min_probability: f64,
        mutation: Mutation,
    ) -> Vec<(Verdict, Answer)> {
        // What every sequence could be joined from in its well.
        let mut joined: Vec<Option<Joined>> = vec![None; self.entries.len()];
        // Where every sequence is: its wells, donor by donor.
        let mut held: BTreeMap<&str, BTreeMap<usize, Vec<usize>>> = BTreeMap::new();
        for well in &self.wells {
            let reported = self.reported(well);
            for (number, &entry) in well.entries.iter().enumerate() {
                joined[entry] = join_in(&reported, number, min_overlap, mutation);
                held.entry(self.entries[entry].sequence.as_str())
                    .or_default()
                    .entry(well.donor)
                    .or_default()
                    .push(entry);
            }
        }
        let verdicts: BTreeMap<&str, Verdict> = held
            .iter()
            .map(|(sequence, donors)| {
                // A donor that has it in a well without two sequences it
                // could be joined from has it on its own. Of the wells of
                // another, the one with the most reads of it speaks.
                let mut found = Vec::new();
                let mut alone = 0;
                for wells in donors.values() {
                    if wells.iter().any(|&entry| joined[entry].is_none()) {
                        alone += 1;
                        continue;
                    }
                    let most = wells
                        .iter()
                        .copied()
                        .min_by_key(|&entry| Reverse(self.entries[entry].reads))
                        .expect("a donor with the sequence has a well with it");
                    found.extend(joined[most].clone());
                }
                let mut verdict = judge(&found, alone, max_ratio, min_probability);
                let somewhere = donors
                    .values()
                    .flatten()
                    .any(|&entry| joined[entry].is_some());
                if found.is_empty() && somewhere {
                    verdict.reason = alone_in_a_well(alone);
                }
                (*sequence, verdict)
            })
            .collect();
        self.entry_of_row
            .iter()
            .map(|&entry| {
                let here = joined[entry]
                    .as_ref()
                    .map(|found| (found.ratio, found.probability));
                (
                    verdicts[self.entries[entry].sequence.as_str()].clone(),
                    in_donor(here, max_ratio, min_probability),
                )
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::analyze::chimera_hmm::BASE_MUTATION;
    use crate::frame::Column;

    // Two sequences that differ at bases 3 and 28 of 30, and the first
    // joined to the second.
    const FIRST: &str = "ACGTACGTACGTACGTACGTACGTACGTAC";
    const SECOND: &str = "ACTTACGTACGTACGTACGTACGTACGAAC";
    const JOINED: &str = "ACGTACGTACGTACGTACGTACGTACGAAC";

    /// A table from rows of well, donor, name, sequence and reads.
    fn table(rows: &[(i64, &str, &str, &str, i64)]) -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|row| row.0))),
            ("case", Column::from_strings(rows.iter().map(|row| row.1))),
            (
                "allele_name",
                Column::from_strings(rows.iter().map(|row| row.2)),
            ),
            (
                "sequence",
                Column::from_strings(rows.iter().map(|row| row.3)),
            ),
            ("count", Column::from_ints(rows.iter().map(|row| row.4))),
        ])
        .unwrap()
    }

    fn judged(rows: &[(i64, &str, &str, &str, i64)]) -> Vec<(Verdict, Answer)> {
        Plate::read(&table(rows))
            .unwrap()
            .judge(10, 0.25, 0.0, Mutation::Estimated(BASE_MUTATION))
    }

    #[test]
    fn a_sequence_in_several_rows_of_a_well_is_one_sequence() {
        // The join in three rows of the first donor, as with three
        // versions of its flanks; one row in the two others.
        let mut rows = Vec::new();
        for (well, donor) in [(1, "D1"), (2, "D2"), (3, "D3")] {
            rows.push((well, donor, "A*01", FIRST, 500));
            rows.push((well, donor, "A*02", SECOND, 400));
            rows.push((well, donor, "A*01_S1", JOINED, 20));
        }
        rows.push((1, "D1", "A*01_S1", JOINED, 20));
        rows.push((1, "D1", "A*01_S1", JOINED, 20));
        let all = judged(&rows);
        let (verdict, here) = &all[2];
        assert_eq!((verdict.donors, verdict.other_donors), (3, 0));
        assert_eq!(verdict.parent_ratio, Some(0.05));
        assert_eq!(*here, Answer::Yes);
        // Every row of the sequence says the same.
        assert_eq!(all[9], all[2]);
        assert_eq!(all[10], all[2]);
    }

    #[test]
    fn a_sequence_is_not_joined_from_itself() {
        // The same allele under two names, the second with more reads:
        // row by row the first would start like the second and end like
        // it.
        let rows = [
            (1, "D1", "A*01", FIRST, 300),
            (1, "D1", "B*01", FIRST, 310),
            (1, "D1", "A*02", SECOND, 20),
        ];
        let all = judged(&rows);
        assert!(all.iter().all(|(verdict, here)| {
            verdict.answer == Answer::No && verdict.donors == 0 && *here == Answer::No
        }));
        // It has the reads of the row with the most, and its name.
        let plate = Plate::read(&table(&rows)).unwrap();
        assert_eq!(plate.entries.len(), 2);
        let first = &plate.entries[plate.entry_of_row[0]];
        assert_eq!((first.name.as_str(), first.reads), ("B*01", 310));
        assert_eq!(plate.entry_of_row[0], plate.entry_of_row[1]);
    }

    #[test]
    fn two_wells_of_a_donor_are_one_donor() {
        let mut rows = Vec::new();
        for (well, donor) in [(1, "D1"), (2, "D1"), (3, "D2")] {
            rows.push((well, donor, "A*01", FIRST, 500));
            rows.push((well, donor, "A*02", SECOND, 400));
        }
        // In both wells of the first donor, with more reads in the
        // second; in the one well of the other.
        rows.push((1, "D1", "A*01_S1", JOINED, 8));
        rows.push((2, "D1", "A*01_S1", JOINED, 100));
        rows.push((3, "D2", "A*01_S1", JOINED, 50));
        let all = judged(&rows);
        let (verdict, _) = &all[6];
        assert_eq!((verdict.donors, verdict.other_donors), (2, 0));
        // The well with the most reads of it speaks for the donor: 100
        // of 400 there, 50 of 400 in the other donor.
        assert_eq!(verdict.parent_ratio, Some(0.1875));
        // A donor that has it in one well without the two has it on its
        // own, whatever its other well shows.
        let mut alone = rows.clone();
        alone.push((4, "D2", "A*01_S1", JOINED, 30));
        let (verdict, _) = &judged(&alone)[6];
        assert_eq!((verdict.donors, verdict.other_donors), (1, 1));
        assert_eq!(verdict.answer, Answer::No);
    }

    #[test]
    fn what_holds_in_a_row_is_what_holds_in_its_well() {
        let rows = [
            (1, "D1", "A*01", FIRST, 500),
            (1, "D1", "A*02", SECOND, 400),
            (1, "D1", "A*01_S1", JOINED, 20),
            (2, "D1", "A*01_S1", JOINED, 20),
        ];
        let all = judged(&rows);
        assert_eq!(all[2].1, Answer::Yes);
        assert_eq!(all[3].1, Answer::No);
        let verdict = &all[2].0;
        assert_eq!(verdict.answer, Answer::No);
        assert_eq!((verdict.donors, verdict.other_donors), (0, 1));
        assert!(
            verdict
                .reason
                .starts_with("Its donor has it in a well without two sequences"),
            "{}",
            verdict.reason
        );
    }

    #[test]
    fn the_order_of_the_rows_decides_nothing() {
        // Two sequences fit the end equally far and have the same reads:
        // the first by name is named, whichever row comes first.
        let third = "TTTTACGTACGTACGTACGTACGTACGAAC";
        let rows = [
            (1, "D1", "A*01", FIRST, 500),
            (1, "D1", "A*03", third, 400),
            (1, "D1", "A*02", SECOND, 400),
            (1, "D1", "A*01_S1", JOINED, 20),
        ];
        let mut turned = rows;
        turned.reverse();
        let (one, other) = (judged(&rows), judged(&turned));
        assert_eq!(one[3], other[0]);
        assert_eq!(
            one[3].0.parents,
            Some(("A*01".to_string(), "A*02".to_string()))
        );
    }

    /// A table of 40 wells: in each, one sequence with `reads(well)`
    /// reads of gene G and its copies with one error, each with the
    /// reads `copy(well, place)` gives it.
    fn with_copies(
        reads: impl Fn(usize) -> i64,
        copy: impl Fn(usize, usize) -> i64,
        keep: impl Fn(i64, i64) -> bool,
    ) -> Frame {
        let parent = "ACGT".repeat(15);
        let mut rows: Vec<(i64, String, String, String, i64, f64)> = Vec::new();
        for well in 0..40 {
            let top = reads(well);
            let donor = format!("D{well}");
            rows.push((
                well as i64 + 1,
                donor.clone(),
                "G*01".to_string(),
                parent.clone(),
                top,
                1.0,
            ));
            for place in 0..parent.len() {
                let count = copy(well, place);
                if !keep(count, top) {
                    continue;
                }
                let mut bases = parent.clone().into_bytes();
                bases[place] = if bases[place] == b'A' { b'C' } else { b'A' };
                rows.push((
                    well as i64 + 1,
                    donor.clone(),
                    format!("G*01_S{place}"),
                    String::from_utf8(bases).unwrap(),
                    count,
                    count as f64 / top as f64,
                ));
            }
        }
        Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|row| row.0))),
            (
                "case",
                Column::from_strings(rows.iter().map(|row| row.1.as_str())),
            ),
            ("gene", Column::from_strings(rows.iter().map(|_| "G"))),
            (
                "allele_name",
                Column::from_strings(rows.iter().map(|row| row.2.as_str())),
            ),
            (
                "sequence",
                Column::from_strings(rows.iter().map(|row| row.3.as_str())),
            ),
            ("count", Column::from_ints(rows.iter().map(|row| row.4))),
            ("ratio", Column::from_floats(rows.iter().map(|row| row.5))),
        ])
        .unwrap()
    }

    /// Poisson counts made up by rule, the same in every run.
    fn poisson(mean: f64, state: &mut u64) -> i64 {
        let mut uniform = || {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        let (limit, mut product, mut count) = ((-mean).exp(), uniform(), 0);
        while product > limit {
            product *= uniform();
            count += 1;
        }
        count
    }

    /// Copies at a rate of 0.004 per read beside 500 to 4400 reads,
    /// reported from five reads and from 0.5 % of the reads of the
    /// sequence on.
    fn drawn() -> Frame {
        let reads = |well: usize| 500 + 100 * well as i64;
        let mut state = 5u64;
        let counts: Vec<Vec<i64>> = (0..40)
            .map(|well| {
                (0..60)
                    .map(|_| poisson(reads(well) as f64 * 0.004, &mut state))
                    .collect()
            })
            .collect();
        with_copies(
            reads,
            |well, place| counts[well][place],
            |count, top| count >= 5 && count as f64 >= 0.005 * top as f64,
        )
    }

    #[test]
    fn the_error_rate_allows_for_the_share_a_sequence_was_reported_from() {
        let table = drawn();
        let plate = Plate::read(&table).unwrap();
        let rate = plate
            .error_rate(&table, Path::new("table.tsv"), 0.25)
            .unwrap()
            .unwrap();
        // One wrong base at 0.004 per read: 0.012 / 1.012 of the bases.
        let truth = 0.012 / 1.012;
        assert!(
            (rate.per_base / truth - 1.0).abs() < 0.1,
            "{} against {truth}",
            rate.per_base
        );
        assert_eq!(rate.donors, 40);
        // Without the column of the shares, the genes give them.
        let names: Vec<&str> = table
            .names()
            .iter()
            .map(String::as_str)
            .filter(|name| *name != "ratio")
            .collect();
        let by_gene = table.select(&names).unwrap();
        let same = Plate::read(&by_gene)
            .unwrap()
            .error_rate(&by_gene, Path::new("table.tsv"), 0.25)
            .unwrap()
            .unwrap();
        assert_eq!(same, rate);
    }

    #[test]
    fn a_table_that_does_not_show_its_limits_is_refused() {
        let table = drawn();
        let without = |left_out: &[&str]| {
            let names: Vec<&str> = table
                .names()
                .iter()
                .map(String::as_str)
                .filter(|name| !left_out.contains(name))
                .collect();
            table.select(&names).unwrap()
        };
        let refusal = |table: &Frame| {
            Plate::read(table)
                .unwrap()
                .error_rate(table, Path::new("table.tsv"), 0.25)
                .unwrap_err()
                .to_string()
        };
        let neither = refusal(&without(&["ratio", "gene"]));
        assert!(
            neither.starts_with("table.tsv: the error rate of the plate cannot be measured")
                && neither.contains("neither the column 'ratio' nor the column 'gene'")
                && neither.ends_with("or run without --error-rate-from-plate"),
            "{neither}"
        );
        // Reads with the same flanks have a limit of their own.
        let mut flanks = without(&["gene"]);
        flanks
            .push_column("full_count", flanks.column("count").unwrap().clone())
            .unwrap();
        assert!(
            refusal(&flanks).contains("neither the column 'full_ratio' nor the column 'gene'"),
            "{}",
            refusal(&flanks)
        );
        // A table made with --absorb-errors holds what was not taken in.
        let mut absorbed = table.clone();
        absorbed
            .push_column("absorbed_reads", Column::from_ints(vec![0; table.nrows()]))
            .unwrap();
        assert!(
            refusal(&absorbed).contains("--absorb-errors"),
            "{}",
            refusal(&absorbed)
        );
    }
}
