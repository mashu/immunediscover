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
//! there. Where donors are counted, a donor is a name of the column `donor`: a donor in two
//! wells is one donor.

use std::cmp::Reverse;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use super::errors::{error_rate, CopySettings, Counted, ErrorRate, Level, Limit};
use super::hmm::Mutation;
use super::join::{join_in, Joined, Reported};
use super::verdict::{Answer, Rules, Shown, Verdict};
use crate::commands::analyze::results::{whole_numbers, Needs, Row, COUNT};
use crate::commands::analyze::wells::{holders_of, much_more, FromElsewhere, Holder};
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::io::index_sheet::SheetRow;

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
    /// Its number, where wells are numbered.
    number: Option<i64>,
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

/// What every row says of its reads at one level of counting: `reads`
/// is the column of the counts, `share` that of the shares. A table
/// without the shares gives them through its genes: the most abundant
/// sequence of a gene in a well is the one of its rows with the most
/// reads. `None` for a table with neither.
fn levels(table: &Frame, file: &Path, reads: &str, share: &str) -> Result<Option<Vec<Level>>> {
    let counts = whole_numbers(table, file, reads)?;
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
    let mut by = vec!["donor", "gene"];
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
    /// What a table has to hold for the plate: a donor, a name, a
    /// sequence and its reads in every row.
    pub const NEEDS: Needs<'static> = Needs {
        donor: "donor",
        allele: "allele_name",
        gene: None,
        sequence: true,
        count: true,
        numbered_wells: false,
    };

    /// The sequences per well of the rows of a table ([`Plate::NEEDS`]).
    /// Without wells, every donor is one well.
    pub fn of(rows: &[Row]) -> Plate {
        // Everything in an order of its own, so that the order of the rows
        // decides nothing.
        let mut rows_of: BTreeMap<(&str, &str), BTreeMap<&str, Vec<usize>>> = BTreeMap::new();
        for (at, row) in rows.iter().enumerate() {
            rows_of
                .entry((row.well.as_str(), row.donor.as_str()))
                .or_default()
                .entry(row.sequence.as_str())
                .or_default()
                .push(at);
        }
        let mut donors: BTreeMap<&str, usize> =
            rows.iter().map(|row| (row.donor.as_str(), 0)).collect();
        for (number, donor) in donors.values_mut().enumerate() {
            *donor = number;
        }
        let mut plate = Plate {
            entries: Vec::new(),
            wells: Vec::new(),
            entry_of_row: vec![0; rows.len()],
        };
        for ((well, donor), by_sequence) in rows_of {
            let mut held = Vec::new();
            for (sequence, of_sequence) in by_sequence {
                // The row with the most reads names it; of several, the
                // first by name.
                let Some(named) = of_sequence
                    .iter()
                    .map(|&at| &rows[at])
                    .min_by_key(|row| (Reverse(row.count), row.allele.as_str()))
                else {
                    continue;
                };
                for &at in &of_sequence {
                    plate.entry_of_row[at] = plate.entries.len();
                }
                held.push(plate.entries.len());
                plate.entries.push(Entry {
                    name: named.allele.clone(),
                    sequence: sequence.to_string(),
                    reads: named.count,
                    rows: of_sequence,
                });
            }
            plate.wells.push(Well {
                number: well.parse().ok(),
                donor: donors.get(donor).copied().unwrap_or(0),
                entries: held,
            });
        }
        plate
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
    /// too few. `copies` says what a copy is. `table` is the table the
    /// plate was read from, `file` its name: a table that does not show
    /// the limits it was made with is refused.
    pub fn error_rate(
        &self,
        table: &Frame,
        file: &Path,
        copies: CopySettings,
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
        let counts = levels(table, file, COUNT, "ratio")?.ok_or_else(|| missing("ratio"))?;
        let with_flanks = if table.has_column("full_count") {
            Some(
                levels(table, file, "full_count", "full_ratio")?
                    .ok_or_else(|| missing("full_ratio"))?,
            )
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
                let sequences = (well.entries.iter())
                    .map(|&entry| self.entries[entry].counted(&levels, &limits))
                    .collect();
                (well.donor, sequences)
            })
            .collect();
        Ok(error_rate(
            wells
                .iter()
                .map(|(donor, sequences)| (*donor, sequences.as_slice())),
            copies,
        ))
    }

    /// Where every sequence is: its entries, one for every well.
    fn by_sequence(&self) -> BTreeMap<&str, Vec<usize>> {
        let mut found: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for (at, entry) in self.entries.iter().enumerate() {
            found.entry(&entry.sequence).or_default().push(at);
        }
        found
    }

    /// The well of every entry.
    fn wells_of_entries(&self) -> Vec<&Well> {
        let mut wells: Vec<Option<&Well>> = vec![None; self.entries.len()];
        for well in &self.wells {
            for &entry in &well.entries {
                wells[entry] = Some(well);
            }
        }
        wells.into_iter().flatten().collect()
    }

    /// For every row, which other wells have the sequence of the row and
    /// whether its reads can have come from there, by the index sheet
    /// `sheet` whose rows are the wells.
    pub fn spread(&self, sheet: &[SheetRow]) -> Spread {
        let wells = self.wells_of_entries();
        let mut of_entry: Vec<Option<Holder>> = vec![None; self.entries.len()];
        for held in self.by_sequence().values() {
            let numbered = || {
                held.iter()
                    .filter_map(|&entry| Some((entry, wells[entry].number?)))
            };
            let mut reads: HashMap<i64, i64> = HashMap::new();
            for (entry, well) in numbered() {
                let of_well = reads.entry(well).or_insert(0);
                *of_well = (*of_well).max(self.entries[entry].reads);
            }
            let holders: HashMap<i64, Holder> = holders_of(&reads, sheet)
                .into_iter()
                .map(|holder| (holder.well, holder))
                .collect();
            for (entry, well) in numbered() {
                of_entry[entry] = holders.get(&well).cloned();
            }
        }
        Spread { of_entry }
    }

    /// Of every row, what is known of its well and the others with its
    /// sequence.
    pub fn holders<'a>(&self, spread: &'a Spread) -> Vec<Option<&'a Holder>> {
        self.entry_of_row
            .iter()
            .map(|&entry| spread.of_entry[entry].as_ref())
            .collect()
    }

    /// Whether the reads of an entry can have come from another well:
    /// from what is known of the wells, or, where nothing is, from the
    /// reads alone. `held` are the entries of its sequence.
    fn strayed(&self, entry: usize, held: &[usize], spread: Option<&Spread>) -> FromElsewhere {
        let known = spread.and_then(|spread| spread.of_entry[entry].as_ref());
        known.map_or_else(
            || {
                let own = self.entries[entry].reads;
                let more = held
                    .iter()
                    .any(|&other| other != entry && much_more(self.entries[other].reads, own));
                if more {
                    FromElsewhere::Perhaps
                } else {
                    FromElsewhere::No
                }
            },
            Holder::strayed,
        )
    }

    /// What each donor of a sequence shows of it. `held` are its entries,
    /// and `joined` the join that every entry of the plate could be.
    ///
    /// A donor that has it in a well without two sequences it could be
    /// joined from has it on its own, unless its few reads there can have
    /// come from another well. Of the wells in which it could be joined,
    /// the one with the most reads of it speaks for the donor.
    fn shown(
        &self,
        held: &[usize],
        joined: &[Option<Joined>],
        spread: Option<&Spread>,
        wells: &[&Well],
    ) -> Shown {
        let mut donors: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &entry in held {
            donors.entry(wells[entry].donor).or_default().push(entry);
        }
        let mut shown = Shown::default();
        for entries in donors.values() {
            let (with_two, without): (Vec<usize>, Vec<usize>) = entries
                .iter()
                .copied()
                .partition(|&entry| joined[entry].is_some());
            let from: Vec<FromElsewhere> = without
                .iter()
                .map(|&entry| self.strayed(entry, held, spread))
                .collect();
            let most = with_two
                .iter()
                .min_by_key(|&&entry| Reverse(self.entries[entry].reads))
                .and_then(|&entry| joined[entry].clone());
            if from.contains(&FromElsewhere::No) {
                shown.on_its_own += 1;
                shown.joined_beside |= most.is_some();
            } else if let Some(join) = most {
                shown.joined.push(join);
            } else if from.contains(&FromElsewhere::Perhaps) {
                shown.perhaps_from_elsewhere += 1;
            } else {
                shown.from_elsewhere += 1;
            }
        }
        shown
    }

    /// Judge every sequence. Returns, for every row of the table, the
    /// verdict of its sequence and what holds in its well. `mutation`
    /// says where the model takes its mutation rates from, `spread` what
    /// is known of reads that pass between the wells.
    pub fn judge(
        &self,
        rules: &Rules,
        min_overlap: usize,
        mutation: Mutation,
        spread: Option<&Spread>,
    ) -> Vec<(Verdict, Answer)> {
        // What every sequence could be joined from in its well.
        let mut joined: Vec<Option<Joined>> = vec![None; self.entries.len()];
        for well in &self.wells {
            let reported = self.reported(well);
            for (number, &entry) in well.entries.iter().enumerate() {
                joined[entry] = join_in(&reported, number, min_overlap, mutation);
            }
        }
        let wells = self.wells_of_entries();
        let verdicts: BTreeMap<&str, Verdict> = self
            .by_sequence()
            .into_iter()
            .map(|(sequence, held)| {
                let shown = self.shown(&held, &joined, spread, &wells);
                (sequence, rules.judge(&shown))
            })
            .collect();
        self.entry_of_row
            .iter()
            .map(|&entry| {
                (
                    verdicts[self.entries[entry].sequence.as_str()].clone(),
                    rules.in_well(joined[entry].as_ref()),
                )
            })
            .collect()
    }
}

/// What is known of the wells that share a sequence ([`Plate::spread`]).
pub struct Spread {
    /// For every entry of the plate; nothing for one without a numbered
    /// well or without reads.
    of_entry: Vec<Option<Holder>>,
}

#[cfg(test)]
mod tests {
    use super::super::hmm::BASE_MUTATION;
    use super::super::verdict::{Bases, Cause};
    use super::*;
    use crate::commands::analyze::results::rows;
    use crate::commands::analyze::wells::{add_columns, COLUMNS};
    use crate::frame::Column;

    const COPIES: CopySettings = CopySettings {
        max_share: 0.25,
        min_overlap: 10,
    };

    // Two sequences that differ at bases 3 to 5 and 26 to 28 of 30, and
    // the first joined to the second: three bases from either.
    const FIRST: &str = "ACGTACGTACGTACGTACGTACGTACGTAC";
    const SECOND: &str = "ACTGCCGTACGTACGTACGTACGTAATAAC";
    const JOINED: &str = "ACGTACGTACGTACGTACGTACGTAATAAC";

    /// A table from rows of well, donor, name, sequence and reads.
    fn table(rows: &[(i64, &str, &str, &str, i64)]) -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|row| row.0))),
            ("donor", Column::from_strings(rows.iter().map(|row| row.1))),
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

    /// The plate of a table.
    fn plate(table: &Frame) -> Plate {
        Plate::of(&rows(table, Path::new("plate.tsv"), &Plate::NEEDS).unwrap())
    }

    /// What is said of every row by its reads and its bases alone, with
    /// the index sheet when there is one.
    fn judged_with(
        rows: &[(i64, &str, &str, &str, i64)],
        sheet: Option<&[SheetRow]>,
    ) -> Vec<(Verdict, Answer)> {
        let mutation = Mutation::Estimated(BASE_MUTATION);
        let rules = Rules {
            max_ratio: 0.25,
            bases: Bases::new(0.0, mutation),
        };
        let plate = plate(&table(rows));
        let spread = sheet.map(|sheet| plate.spread(sheet));
        plate.judge(&rules, 10, mutation, spread.as_ref())
    }

    fn judged(rows: &[(i64, &str, &str, &str, i64)]) -> Vec<(Verdict, Answer)> {
        judged_with(rows, None)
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
            verdict.cause.answer() == Answer::No && verdict.donors == 0 && *here == Answer::No
        }));
        // It has the reads of the row with the most, and its name.
        let plate = plate(&table(&rows));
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
        assert_eq!(verdict.cause.answer(), Answer::No);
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
        assert_eq!(verdict.cause.answer(), Answer::No);
        assert_eq!((verdict.donors, verdict.other_donors), (0, 1));
        assert!(
            verdict
                .reason
                .starts_with("Its donor has it in a well without two sequences"),
            "{}",
            verdict.reason
        );
    }

    /// Ten donors with the two and their join, and an eleventh that has
    /// the join without them, with so many reads.
    fn ten_and_one(reads: i64) -> Vec<(i64, &'static str, &'static str, &'static str, i64)> {
        const DONORS: [&str; 10] = ["D1", "D2", "D3", "D4", "D5", "D6", "D7", "D8", "D9", "D10"];
        let mut rows = Vec::new();
        for (well, donor) in (1..).zip(DONORS) {
            rows.push((well, donor, "A*01_S1", JOINED, 60));
            rows.push((well, donor, "A*01", FIRST, 1000));
            rows.push((well, donor, "A*02", SECOND, 800));
        }
        rows.push((11, "D11", "A*01_S1", JOINED, reads));
        rows
    }

    /// The sheet of a plate: twelve forward indices, one for every
    /// column, and one reverse index for every row.
    fn sheet() -> Vec<SheetRow> {
        let index = |number: usize, base: u8| {
            let mut index = vec![base; 12];
            index[number] = if base == b'A' { b'C' } else { b'T' };
            String::from_utf8(index).unwrap()
        };
        (0..96)
            .map(|well| SheetRow {
                forward_index: index(well % 12, b'A'),
                reverse_index: index(well / 12, b'G'),
                donor: format!("D{}", well + 1),
            })
            .collect()
    }

    #[test]
    fn a_few_reads_in_a_well_without_the_two_do_not_undo_what_ten_donors_show() {
        let sheet = sheet();
        let of = |reads: i64, sheet: Option<&[SheetRow]>| {
            let (verdict, _) = judged_with(&ten_and_one(reads), sheet)[0].clone();
            assert_eq!((verdict.donors, verdict.other_donors), (10, 1));
            verdict.cause
        };
        // Five reads beside the sixty of ten other wells. Well 11 shares
        // its reverse index with them: the reads can have come from there.
        assert_eq!(of(5, Some(&sheet)), Cause::AllAgree);
        // Without the sheet it cannot be told.
        assert_eq!(of(5, None), Cause::PerhapsOnItsOwn);
        // Fifty reads are its own, with a sheet and without.
        assert_eq!(of(50, Some(&sheet)), Cause::OnItsOwn);
        assert_eq!(of(50, None), Cause::OnItsOwn);
        // Five in a well that is tied to none of the ten are its own too.
        let mut far = ten_and_one(5);
        far[30].0 = 96;
        let (verdict, _) = &judged_with(&far, Some(&sheet))[0];
        assert_eq!(verdict.cause, Cause::OnItsOwn);
    }

    #[test]
    fn a_donor_with_a_few_reads_beside_a_well_that_shows_the_join_has_the_join() {
        // The first donor has a second well, without the two, with a few
        // reads of the join that its first well can have given it.
        let mut rows = ten_and_one(5);
        rows[30].1 = "D1";
        let (verdict, here) = &judged_with(&rows, Some(&sheet()))[0];
        assert_eq!((verdict.donors, verdict.other_donors), (10, 0));
        assert_eq!((verdict.cause, *here), (Cause::AllAgree, Answer::Yes));
    }

    /// The cells of the columns that say from where the reads of a row
    /// can have come.
    fn spread_of(
        rows: &[(i64, &str, &str, &str, i64)],
        sheet: &[SheetRow],
    ) -> BTreeMap<&'static str, Vec<String>> {
        let mut table = table(rows);
        let plate = plate(&table);
        let spread = plate.spread(sheet);
        add_columns(&mut table, &plate.holders(&spread)).unwrap();
        COLUMNS
            .into_iter()
            .map(|name| {
                let cells = table.column(name).unwrap().iter();
                (name, cells.map(|cell| cell.text()).collect())
            })
            .collect()
    }

    #[test]
    fn every_row_of_a_sequence_says_where_its_reads_can_have_come_from() {
        // Well 2 shares its reverse index with well 1 and lies beside it.
        // Well 27 lies two rows and two columns away and shares none.
        let cells = spread_of(
            &[
                (1, "D1", "A*01", FIRST, 500),
                (2, "D2", "A*01", FIRST, 20),
                (2, "D2", "A*02", SECOND, 9),
                (27, "D27", "A*01", FIRST, 30),
            ],
            &sheet(),
        );
        assert_eq!(cells["plate_wells"], ["3", "3", "1", "3"]);
        assert_eq!(cells["plate_wells_with_more"], ["0", "1", "0", "1"]);
        assert_eq!(
            cells["plate_reads_could_come_from"],
            ["", "1:reverse+beside", "", ""]
        );
        assert_eq!(cells["plate_nearest_well_with_more"], ["", "", "", "1:2:2"]);
    }

    #[test]
    fn the_reads_of_a_sequence_in_a_well_are_held_against_other_wells_once() {
        // Well 1 has 40 reads of the sequence, written in three rows (as
        // with three versions of its flanks, one of them in small
        // letters). They are more than ten times 3, and less than ten
        // times 5; the three rows added up, 120 reads, would be more.
        let small = FIRST.to_lowercase();
        for (reads, with_more) in [(3, "1"), (5, "0")] {
            let cells = spread_of(
                &[
                    (1, "D1", "A*01", FIRST, 40),
                    (1, "D1", "A*01", FIRST, 40),
                    (1, "D1", "A*01", &small, 40),
                    (2, "D2", "A*01", FIRST, reads),
                ],
                &sheet(),
            );
            assert_eq!(cells["plate_wells_with_more"], ["0", "0", "0", with_more]);
        }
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
                "donor",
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
        let rate = plate(&table)
            .error_rate(&table, Path::new("table.tsv"), COPIES)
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
        let same = plate(&by_gene)
            .error_rate(&by_gene, Path::new("table.tsv"), COPIES)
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
            plate(table)
                .error_rate(table, Path::new("table.tsv"), COPIES)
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
