//! The columns that say what is made of a well, and the table of what
//! they rest on.

use std::collections::{HashMap, HashSet};

use super::naming::{likeliest, Origin, Weighed};
use super::plate::{Plate, Shows};
use super::Spill;
use crate::columns::counts::VariantColumns;
use crate::error::{Error, Result};
use crate::frame::{round_digits, Column, Frame};

/// Names of the columns added, in table order.
pub const COLUMNS: [&str; 8] = [
    "allele_few_reads",
    "donor_alleles_few_reads",
    "donor_spill_log10_ratio",
    "donor_possible_spill",
    "donor_spill_from",
    "donor_spill_alleles",
    "spill_from",
    "spill_from_count",
];

/// Names of the columns of the table of [`Spill::evidence`], in table
/// order.
pub const EVIDENCE_COLUMNS: [&str; 18] = [
    "well",
    "donor",
    "gene",
    "allele_name",
    "count",
    "ratio",
    "reads_share",
    "reported",
    "few_reads_elsewhere",
    "other_well",
    "other_donor",
    "other_count",
    "other_reads_share",
    "share_times",
    "is_spill_from",
    "other_foreign_alleles",
    "other_foreign_alleles_found",
    "other_log10_ratio",
];

/// Decimals of a log10 ratio in a table.
const RATIO_DIGITS: i32 = 2;

/// The wells of the rows of a table, as text; empty where the table
/// does not say in which well a donor sits.
fn wells_of(frame: &Frame, names: &VariantColumns<'_>) -> Result<Vec<String>> {
    if !frame.has_column(names.well) {
        return Ok(vec![String::new(); frame.nrows()]);
    }
    frame.written(names.well)
}

/// The well named for another that carries `allele`, one of its alleles
/// with few reads.
fn origin_of(made: &Weighed, allele: usize) -> Option<&Origin> {
    made.from
        .iter()
        .find(|origin| origin.alleles.contains(&allele))
}

/// The highest of the ratios of a well, as a table gives it.
fn highest(made: &Weighed) -> Option<f64> {
    likeliest(&made.ratios).map(|(_, ratio)| round_digits(ratio, RATIO_DIGITS))
}

/// A cell of [`Spill::evidence`] about the other well; empty in a row
/// without one.
fn of_other<T>(rows: &[Row], of: impl Fn(&Row, usize) -> T) -> Vec<Option<T>> {
    let cell = |row: &Row| row.other.map(|other| of(row, other));
    rows.iter().map(cell).collect()
}

/// A row of the table of [`Spill::evidence`]: an allele with few reads of
/// a well, and a well that carries it as a main allele.
struct Row {
    well: usize,
    allele: usize,
    other: Option<usize>,
}

/// How many alleles the reads of a well would bring to another
/// ([`Plate::brought`]), and how many of them are there with few reads.
struct Brought {
    alleles: usize,
    found: usize,
}

impl Brought {
    fn of(plate: &Plate<'_>, other: usize, well: usize) -> Self {
        let few = |allele: &usize| plate.shows(well, *allele) == Shows::Few;
        Brought {
            alleles: plate.brought(other, well).count(),
            found: plate.brought(other, well).filter(few).count(),
        }
    }
}

impl Spill<'_> {
    /// Add the columns ([`COLUMNS`]) to a table of alleles per well and
    /// donor. The table holds those of the alleles seen that are reported.
    /// A row is told what is made of its well.
    pub fn add_columns(&self, frame: &mut Frame, names: &VariantColumns<'_>) -> Result<()> {
        let plate = &self.plate;
        let rows = self.rows_of(frame, names)?;
        let few_of_well: Vec<i64> = (0..plate.wells())
            .map(|well| plate.few(well).count() as i64)
            .collect();
        let made: Vec<&Weighed> = rows.iter().map(|(well, _)| &self.weighed[*well]).collect();
        // The well named for the row's allele, if any.
        let origins: Vec<Option<usize>> = made
            .iter()
            .zip(&rows)
            .map(|(made, (_, allele))| Some(origin_of(made, *allele)?.well))
            .collect();
        let named = |of: &dyn Fn(&Origin) -> String| {
            let listed = |made: &&Weighed| made.from.iter().map(of).collect::<Vec<_>>().join(";");
            Column::from_strings(made.iter().map(listed))
        };
        let columns =
            [
                Column::from_bools(
                    rows.iter()
                        .map(|(well, allele)| plate.shows(*well, *allele) == Shows::Few),
                ),
                Column::from_ints(rows.iter().map(|(well, _)| few_of_well[*well])),
                Column::Float(made.iter().map(|made| highest(made)).collect()),
                Column::from_bools(made.iter().map(|made| !made.from.is_empty())),
                named(&|origin| plate.name(origin.well).to_string()),
                named(&|origin| origin.alleles.len().to_string()),
                Column::from_strings(origins.iter().map(|origin| {
                    origin.map_or(String::new(), |well| plate.name(well).to_string())
                })),
                Column::Int(
                    origins
                        .iter()
                        .zip(&rows)
                        .map(|(origin, (_, allele))| Some(plate.reads((*origin)?, *allele)))
                        .collect(),
                ),
            ];
        for (name, column) in COLUMNS.iter().zip(columns) {
            frame.push_column(*name, column)?;
        }
        Ok(())
    }

    /// The well and the allele of every row of a table, by their numbers.
    fn rows_of(&self, frame: &Frame, names: &VariantColumns<'_>) -> Result<Vec<(usize, usize)>> {
        let plate = &self.plate;
        let wells: HashMap<(&str, &str), usize> = (0..plate.wells())
            .map(|well| (plate.well(well), well))
            .collect();
        let alleles: HashMap<(&str, &str), usize> = (0..plate.alleles())
            .map(|allele| (plate.allele(allele), allele))
            .collect();
        let well = wells_of(frame, names)?;
        let (donor, gene) = (frame.texts(names.donor)?, frame.texts(names.gene)?);
        let name = frame.texts(names.name)?;
        (0..frame.nrows())
            .map(|row| {
                let well = wells.get(&(well[row].as_str(), donor[row].as_str()));
                let allele = alleles.get(&(gene[row].as_str(), name[row].as_str()));
                let both = well.copied().zip(allele.copied());
                both.ok_or_else(|| {
                    Error::invalid(format!(
                        "Row {} of the table holds an allele that is not among those seen: {} of donor {}",
                        row + 1,
                        name[row],
                        donor[row]
                    ))
                })
            })
            .collect()
    }

    /// What the marks rest on, as a table: a row for every allele with few
    /// reads of a well and every well of another donor that carries the
    /// allele as a main allele, with the reads and the share of the reads
    /// here and there. An allele that no other donor carries has one row,
    /// with nothing in the columns of the other well. `reported` holds the
    /// donors and alleles that are in the table of the command (for a donor
    /// in several wells: in any of them).
    ///
    /// Of the rows of an allele, that of the likeliest well comes first.
    /// The last three columns are about the two wells, the same in each of
    /// their rows: how many alleles the reads of the other would bring,
    /// how many of those are here with few reads, and how many times
    /// likelier this well is with reads of the other than without, as a
    /// log10.
    pub fn evidence(&self, reported: &HashSet<(String, String)>) -> Result<Frame> {
        let plate = &self.plate;
        let rows = self.evidence_rows();
        let mut brought: HashMap<(usize, usize), Brought> = HashMap::new();
        for row in &rows {
            if let Some(other) = row.other {
                brought
                    .entry((row.well, other))
                    .or_insert_with(|| Brought::of(plate, other, row.well));
            }
        }
        let share = |row: &Row| plate.share(row.well, row.allele);
        let share_there = |row: &Row, other: usize| plate.share(other, row.allele);

        let text = |of: &dyn Fn(&Row) -> String| Column::from_strings(rows.iter().map(of));
        let number = |digits: i32, of: &dyn Fn(&Row) -> f64| {
            Column::from_floats(rows.iter().map(|row| round_digits(of(row), digits)))
        };
        let columns = [
            text(&|row| plate.well(row.well).0.to_string()),
            text(&|row| plate.well(row.well).1.to_string()),
            text(&|row| plate.allele(row.allele).0.to_string()),
            text(&|row| plate.allele(row.allele).1.to_string()),
            Column::from_ints(rows.iter().map(|row| plate.reads(row.well, row.allele))),
            number(4, &|row| plate.ratio(row.well, row.allele)),
            number(6, &share),
            Column::from_bools(rows.iter().map(|row| {
                let (donor, allele) = (plate.well(row.well).1, plate.allele(row.allele).1);
                reported.contains(&(donor.to_string(), allele.to_string()))
            })),
            number(4, &|row| self.background.in_well(row.well, row.allele)),
            Column::Str(of_other(&rows, |_, other| plate.well(other).0.to_string())),
            Column::Str(of_other(&rows, |_, other| plate.well(other).1.to_string())),
            Column::Int(of_other(&rows, |row, other| plate.reads(other, row.allele))),
            Column::Float(of_other(&rows, |row, other| {
                round_digits(share_there(row, other), 6)
            })),
            Column::Float(of_other(&rows, |row, other| {
                round_digits(share_there(row, other) / share(row), 2)
            })),
            Column::Bool(of_other(&rows, |row, other| {
                origin_of(&self.weighed[row.well], row.allele)
                    .is_some_and(|origin| origin.well == other)
            })),
            Column::Int(of_other(&rows, |row, other| {
                brought[&(row.well, other)].alleles as i64
            })),
            Column::Int(of_other(&rows, |row, other| {
                brought[&(row.well, other)].found as i64
            })),
            Column::Float(of_other(&rows, |row, other| {
                round_digits(self.ratio(row.well, other), RATIO_DIGITS)
            })),
        ];
        Frame::from_columns(EVIDENCE_COLUMNS.into_iter().zip(columns))
    }

    /// The ratio of another well for a well with an allele in few reads
    /// that the other carries: with such an allele there is one.
    fn ratio(&self, well: usize, other: usize) -> f64 {
        self.weighed[well].ratios[other].unwrap_or(f64::NEG_INFINITY)
    }

    fn evidence_rows(&self) -> Vec<Row> {
        let plate = &self.plate;
        let mut rows = Vec::new();
        for well in 0..plate.wells() {
            for allele in plate.few(well) {
                let mut others: Vec<usize> = (0..plate.wells())
                    .filter(|&other| plate.carries(other, allele))
                    .collect();
                others.sort_by(|&x, &y| {
                    let (ratio_x, ratio_y) = (self.ratio(well, x), self.ratio(well, y));
                    ratio_y.total_cmp(&ratio_x).then(x.cmp(&y))
                });
                let row = |other: Option<usize>| Row {
                    well,
                    allele,
                    other,
                };
                if others.is_empty() {
                    rows.push(row(None));
                }
                rows.extend(others.into_iter().map(|other| row(Some(other))));
            }
        }
        rows
    }
}

#[cfg(test)]
mod tests {
    use super::super::Seen;
    use super::*;

    const NAMES: VariantColumns<'static> = VariantColumns {
        well: "well",
        donor: "donor",
        gene: "gene",
        name: "db_name",
        sequence: "sequence",
    };

    /// Forty donors with allele 01 of twenty genes. D08 and D09 carry
    /// allele 03 of the first eight genes as well, D09 also of three more.
    /// D20 has few reads of the eight: 10 of the first four and 4 of the
    /// others, and an allele in few reads that nobody carries.
    fn seen() -> Vec<Seen> {
        let one = |donor: usize, gene: usize, allele: usize, count: i64| Seen {
            well: String::new(),
            donor: format!("D{donor:02}"),
            gene: format!("G{gene:02}"),
            allele: format!("G{gene:02}*{allele:02}"),
            count,
        };
        let mut seen: Vec<Seen> = (0..40)
            .flat_map(|donor| (0..20).map(move |gene| one(donor, gene, 1, 100)))
            .collect();
        for gene in 0..11 {
            seen.push(one(9, gene, 3, 100));
            if gene < 8 {
                seen.push(one(8, gene, 3, 80));
                seen.push(one(20, gene, 3, if gene < 4 { 10 } else { 4 }));
            }
        }
        seen.push(one(20, 19, 6, 7));
        seen
    }

    /// The table of the alleles with at least five reads, as `search exact`
    /// reports them.
    fn reported(seen: &[Seen]) -> Frame {
        let rows: Vec<&Seen> = seen.iter().filter(|row| row.count >= 5).collect();
        let text =
            |of: fn(&Seen) -> &String| Column::from_strings(rows.iter().map(|row| of(row).clone()));
        Frame::from_columns([
            ("donor", text(|row| &row.donor)),
            ("gene", text(|row| &row.gene)),
            ("db_name", text(|row| &row.allele)),
        ])
        .unwrap()
    }

    #[test]
    fn a_table_says_of_a_row_what_is_made_of_its_well_and_its_allele() {
        let seen = seen();
        let mut frame = reported(&seen);
        let spill = Spill::of(&seen);
        spill.add_columns(&mut frame, &NAMES).unwrap();
        assert_eq!(&frame.names()[3..], COLUMNS);
        let cells = |donor: &str, allele: &str| -> Vec<String> {
            let row = (0..frame.nrows())
                .find(|&row| {
                    frame.written("donor").unwrap()[row] == donor
                        && frame.written("db_name").unwrap()[row] == allele
                })
                .unwrap();
            let of = |name: &&str| frame.written(name).unwrap().swap_remove(row);
            COLUMNS.iter().map(of).collect()
        };
        let ratio = cells("D20", "G00*01")[2].clone();
        assert!(ratio.parse::<f64>().unwrap() > 4.0, "{ratio}");
        // Nine alleles have few reads, those included that are not
        // reported; eight of them are alleles of D08.
        let well = ["9", &ratio, "true", "D08", "8"];
        assert_eq!(cells("D20", "G00*03")[0], "true");
        assert_eq!(cells("D20", "G00*03")[1..6], well);
        assert_eq!(cells("D20", "G00*03")[6..], ["D08", "80"]);
        assert_eq!(cells("D20", "G00*01")[0], "false");
        assert_eq!(cells("D20", "G00*01")[1..6], well);
        assert_eq!(cells("D20", "G00*01")[6..], ["", ""]);
        // An allele with few reads that no well named for this one carries.
        assert_eq!(cells("D20", "G19*06")[0], "true");
        assert_eq!(cells("D20", "G19*06")[6..], ["", ""]);
        // A donor that is not marked has its highest ratio, here for reads
        // that would have brought eleven alleles of which it shows none.
        let clean = cells("D30", "G00*01");
        assert!(clean[2].parse::<f64>().unwrap() < 0.0, "{clean:?}");
        assert_eq!(clean[3..], ["false", "", "", "", ""]);
        // To D09 no other well can bring anything.
        assert_eq!(cells("D09", "G00*01")[2], "");
    }

    #[test]
    fn a_table_with_an_allele_that_was_not_seen_is_refused() {
        let seen = seen();
        let mut frame = reported(&seen);
        let error = Spill::of(&seen[..20])
            .add_columns(&mut frame, &NAMES)
            .unwrap_err();
        assert!(error.to_string().contains("not among those seen"));
    }

    #[test]
    fn what_a_mark_rests_on_is_a_row_for_every_allele_and_well_that_carries_it() {
        let seen = seen();
        let reported: HashSet<(String, String)> = seen
            .iter()
            .filter(|row| row.count >= 5)
            .map(|row| (row.donor.clone(), row.allele.clone()))
            .collect();
        let table = Spill::of(&seen).evidence(&reported).unwrap();
        assert_eq!(table.names(), EVIDENCE_COLUMNS);
        let of = |name: &str| table.written(name).unwrap();
        // Eight alleles that D08 and D09 carry, and one that nobody does.
        assert_eq!(table.nrows(), 17);
        assert!(of("donor").iter().all(|donor| donor == "D20"));
        let first = |rows: &[&str], times: usize| -> Vec<String> {
            let all = rows.iter().cycle().take(rows.len() * times);
            all.map(|cell| cell.to_string()).collect()
        };
        let with_last = |mut cells: Vec<String>, last: &str| {
            cells.push(last.to_string());
            cells
        };
        // The likeliest well first: D09 has three alleles more, which are
        // not here.
        let others = with_last(first(&["D08", "D09"], 8), "");
        assert_eq!(of("other_donor"), others);
        assert_eq!(
            of("is_spill_from"),
            with_last(first(&["true", "false"], 8), "")
        );
        assert_eq!(
            of("other_foreign_alleles"),
            with_last(first(&["8", "11"], 8), "")
        );
        assert_eq!(
            of("other_foreign_alleles_found"),
            with_last(first(&["8", "8"], 8), "")
        );
        assert_eq!(of("other_count"), with_last(first(&["80", "100"], 8), ""));
        let ratios = of("other_log10_ratio");
        let ratio = |row: usize| ratios[row].parse::<f64>().unwrap();
        assert!(ratio(0) > 4.0 && ratio(0) > ratio(1), "{ratios:?}");
        assert_eq!(ratios[16], "");
        assert_eq!(of("count")[..9].concat(), "10".repeat(8) + "4");
        assert_eq!(of("reported")[7..10], ["true", "false", "false"]);
        assert_eq!(of("reported")[16], "true");
        // 37 other wells tell of the eight alleles, 39 of the last one, and
        // none has few reads of them.
        assert_eq!(of("few_reads_elsewhere")[0], "0.0132");
        assert_eq!(of("few_reads_elsewhere")[16], "0.0125");
        // Of the 2,063 reads of D20, 10; of the 2,640 of D08, 80.
        assert_eq!(of("reads_share")[0], "0.004847");
        assert_eq!(of("other_reads_share")[0], "0.030303");
        assert_eq!(of("share_times")[0], "6.25");
    }
}
