//! The evidence columns: how much of every reported sequence a donor
//! holds, and what the rest of the plate says about it.
//!
//! The evidence is computed on everything a run saw, before the
//! abundance cuts ([`crate::evidence`]): the sequences that are cut are
//! what the artifacts of the plate look like. A command hands over one
//! [`Observation`] per sequence and donor and names the columns it can
//! stand for.

use std::collections::HashMap;

use super::counts::VariantColumns;
use crate::error::Result;
use crate::evidence::observations::Donor;
use crate::evidence::plate::MIN_PLATE_DONORS;
use crate::evidence::{self, Kind, Observation};
use crate::frame::{Column, Frame};
use crate::seq::unique_name;
use crate::{info, warn};

/// Names of the evidence columns, in table order.
pub const COLUMNS: [&str; 13] = [
    "copies",
    "evidence",
    "relation",
    "chimera_start",
    "chimera_end",
    "chimera_join",
    "chimera_expected_count",
    "chimera_log_odds",
    "carriers_not_chimera",
    "donors_seen",
    "carriers",
    "segregates",
    "usual_parent_ratio",
];

/// The columns that do not rest on artifacts: for a table that holds
/// database sequences only, so that the plate shows no artifacts to learn
/// from. How many copies a donor holds, and how the sequence is spread
/// over the donors, can still be said.
pub const WITHOUT_ARTIFACTS: [&str; 4] = ["copies", "donors_seen", "carriers", "segregates"];

fn text(frame: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(frame
        .column(name)?
        .iter()
        .map(|v| {
            if v.is_missing() {
                String::new()
            } else {
                v.julia_string()
            }
        })
        .collect())
}

/// Three significant digits: the estimates are not more precise.
fn rounded(x: f64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let scale = 10f64.powi(2 - x.abs().log10().floor() as i32);
    (x * scale).round() / scale
}

fn relation(o: &Observation) -> &'static str {
    match Kind::of(o) {
        Kind::NoParent => "top of gene",
        kind => kind.label(),
    }
}

/// One observation per sequence and donor from a table that already
/// counts reads per sequence (`count`, `ratio`, and `full_count`,
/// `full_ratio` where there are flank versions). `columns` names donor,
/// gene, nearest database allele and sequence; `distance` the column with
/// the differences from that allele (none: every row is a database
/// sequence).
pub fn observations_of(
    table: &Frame,
    columns: &VariantColumns<'_>,
    distance: Option<&str>,
) -> Result<(Vec<Observation>, Vec<Donor>)> {
    let (wells, cases, genes, names, sequences) = (
        text(table, columns.well)?,
        text(table, columns.case)?,
        text(table, columns.gene)?,
        text(table, columns.name)?,
        text(table, columns.sequence)?,
    );
    let numbers = |name: &str| -> Result<Option<Vec<Option<f64>>>> {
        match table.column(name) {
            Ok(column) => Ok(Some(column.iter().map(|v| v.as_f64()).collect())),
            Err(_) => Ok(None),
        }
    };
    let count = numbers("count")?.unwrap_or_default();
    let ratio = numbers("ratio")?.unwrap_or_default();
    let full_count = numbers("full_count")?;
    let full_ratio = numbers("full_ratio")?;
    let distances = match distance {
        Some(name) => numbers(name)?,
        None => None,
    };
    let at = |values: &[Option<f64>], row: usize| values.get(row).copied().flatten().unwrap_or(0.0);

    let mut donor_of: HashMap<(&str, &str), usize> = HashMap::new();
    let mut donors: Vec<Donor> = Vec::new();
    let mut index: HashMap<(usize, &str), usize> = HashMap::new();
    let mut observations: Vec<Observation> = Vec::new();
    for row in 0..table.nrows() {
        let sequence = sequences[row].as_str();
        if sequence.is_empty() {
            continue;
        }
        let donor = *donor_of
            .entry((wells[row].as_str(), cases[row].as_str()))
            .or_insert_with(|| {
                donors.push((wells[row].clone(), cases[row].clone()));
                donors.len() - 1
            });
        let reads = at(&count, row).max(0.0) as u64;
        let full = full_count
            .as_ref()
            .map_or(reads, |full| at(full, row).max(0.0) as u64);
        let full_share = full_ratio
            .as_ref()
            .map_or_else(|| at(&ratio, row), |full| at(full, row));
        let differences = distances.as_ref().map_or(0, |d| at(d, row).max(0.0) as u64);
        let i = *index.entry((donor, sequence)).or_insert_with(|| {
            observations.push(Observation {
                donor,
                gene: genes[row].clone(),
                nearest: names[row].clone(),
                sequence: sequence.to_string(),
                count: 0,
                best_full_count: 0,
                best_full_ratio: 0.0,
                ratio: 0.0,
                db_distance: differences,
                evidence: Default::default(),
            });
            observations.len() - 1
        });
        let o = &mut observations[i];
        // `count` repeats on the flank versions of a sequence.
        if reads > o.count {
            o.count = reads;
            o.gene.clone_from(&genes[row]);
            o.nearest.clone_from(&names[row]);
        }
        o.best_full_count = o.best_full_count.max(full);
        o.best_full_ratio = o.best_full_ratio.max(full_share);
        o.ratio = o.ratio.max(at(&ratio, row));
        o.db_distance = o.db_distance.min(differences);
    }
    Ok((observations, donors))
}

/// The name of a sequence that is not among the reported rows: that of
/// its database allele, or of the nearest one with the mark of a new
/// sequence, as the commands name what they report.
fn name_of(o: &Observation) -> String {
    if o.is_database_allele() {
        o.nearest.clone()
    } else {
        unique_name(&o.nearest, &o.sequence)
    }
}

/// Add evidence columns to the reported rows.
///
/// `observations` are all sequences of the run, one per sequence and
/// donor, before any abundance cut; `donors` gives well and case of the
/// donor numbers in them. Rows of `reported` are matched by well, case
/// and the sequence in `sequence_column`. `which` are the columns to add,
/// out of [`COLUMNS`]. `name_column` holds the names of the reported
/// sequences, by which the two sequences of a chimera are called.
pub fn add_evidence_columns(
    reported: &mut Frame,
    mut observations: Vec<Observation>,
    donors: &[Donor],
    sequence_column: &str,
    name_column: Option<&str>,
    which: &[&str],
) -> Result<()> {
    let models = evidence::assess(&mut observations, donors.len());
    if which.contains(&"chimera_log_odds") {
        let joined = observations
            .iter()
            .filter(|o| o.evidence.join.is_some())
            .count();
        if joined > 0 {
            let joins = &models.joins;
            info!(
                "{joined} times a sequence in a donor could be two sequences joined (not all of them are reported). A join gives {:.1} % of the reads its two sequences allow ({})",
                100.0 * joins.rate,
                if joins.learned_from > 0 {
                    format!("learned from {} sequences of this plate", joins.learned_from)
                } else {
                    format!(
                        "the usual value: fewer than {} sequences to learn it from",
                        evidence::joins::MIN_SEQUENCES
                    )
                }
            );
        }
    }
    // Segregation is a statement about a cohort.
    let cohort = donors.len() >= MIN_PLATE_DONORS;
    if !cohort {
        warn!(
            "Only {} donor(s) in this run: `segregates` is left empty, and the evidence \
             columns rest on little, because the rates behind them are learned from the \
             donors analysed together.",
            donors.len()
        );
    }

    let mut seen_in: HashMap<&str, usize> = HashMap::new();
    let mut by_key: HashMap<(&str, &str, &str), &Observation> = HashMap::new();
    for o in &observations {
        *seen_in.entry(o.sequence.as_str()).or_insert(0) += 1;
        let (well, case) = &donors[o.donor];
        by_key.insert((well.as_str(), case.as_str(), o.sequence.as_str()), o);
    }

    let (wells, cases, sequences) = (
        text(reported, "well")?,
        text(reported, "case")?,
        text(reported, sequence_column)?,
    );
    let rows: Vec<Option<&Observation>> = (0..reported.nrows())
        .map(|row| {
            by_key
                .get(&(
                    wells[row].as_str(),
                    cases[row].as_str(),
                    sequences[row].as_str(),
                ))
                .copied()
        })
        .collect();
    // The names the table gives its sequences; a sequence it does not
    // report is named as the commands would name it.
    let reported_names: HashMap<&str, String> = match name_column {
        Some(column) => sequences
            .iter()
            .map(String::as_str)
            .zip(text(reported, column)?)
            .filter(|(_, name)| !name.is_empty())
            .collect(),
        None => HashMap::new(),
    };
    let named = |index: usize| -> String {
        let o = &observations[index];
        reported_names
            .get(o.sequence.as_str())
            .cloned()
            .unwrap_or_else(|| name_of(o))
    };
    let texts = |value: &dyn Fn(&Observation) -> Option<String>| {
        Column::Str(rows.iter().map(|o| o.and_then(value)).collect())
    };
    let floats = |value: &dyn Fn(&Observation) -> Option<f64>| {
        Column::Float(
            rows.iter()
                .map(|o| o.and_then(value).map(rounded))
                .collect(),
        )
    };
    let ints = |value: &dyn Fn(&Observation) -> i64| {
        Column::Int(rows.iter().map(|o| o.map(value)).collect())
    };

    for name in COLUMNS.iter().filter(|name| which.contains(name)) {
        let column = match *name {
            "copies" => floats(&|o| o.evidence.dosage),
            "evidence" => floats(&|o| o.evidence.score),
            "relation" => Column::Str(
                rows.iter()
                    .map(|o| o.map(|o| relation(o).to_string()))
                    .collect(),
            ),
            "chimera_start" => texts(&|o| o.evidence.join.map(|join| named(join.head))),
            "chimera_end" => texts(&|o| o.evidence.join.map(|join| named(join.tail))),
            "chimera_join" => texts(&|o| {
                o.evidence
                    .join
                    .map(|join| format!("{}-{}", join.last_of_head, join.first_of_tail))
            }),
            "chimera_expected_count" => floats(&|o| o.evidence.join_expected),
            "chimera_log_odds" => floats(&|o| o.evidence.join_log_odds),
            "carriers_not_chimera" => Column::Int(
                rows.iter()
                    .map(|o| {
                        o.filter(|o| o.evidence.join.is_some())
                            .map(|o| o.evidence.carriers_not_joined as i64)
                    })
                    .collect(),
            ),
            "donors_seen" => ints(&|o| seen_in[o.sequence.as_str()] as i64),
            "carriers" => ints(&|o| o.evidence.carriers as i64),
            "segregates" => Column::Bool(
                rows.iter()
                    .map(|o| o.filter(|_| cohort).map(|o| !o.evidence.ubiquitous))
                    .collect(),
            ),
            "usual_parent_ratio" => floats(&|o| o.evidence.recurrent_ratio.filter(|r| *r > 0.0)),
            other => unreachable!("{other} is not an evidence column"),
        };
        reported.set_column(name, column)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::observations::WORKING;

    /// Twelve donors with 200 reads of the allele of gene A; donor 1 also
    /// has 100 reads of a variant, donor 2 three reads of it.
    fn clusters() -> Frame {
        clusters_of(12)
    }

    fn clusters_of(donors: i64) -> Frame {
        let mut wells = Vec::new();
        let mut sequences = Vec::new();
        let mut counts = Vec::new();
        let mut distances = Vec::new();
        for well in 1..=donors {
            wells.push(well);
            sequences.push("ACGTACGT");
            counts.push(200);
            distances.push(0);
            if well <= 2 {
                wells.push(well);
                sequences.push("ACGTACGA");
                counts.push(if well == 1 { 100 } else { 3 });
                distances.push(1);
            }
        }
        let n = wells.len();
        Frame::from_columns([
            ("well", Column::from_ints(wells)),
            ("case", Column::from_strings(vec!["D"; n])),
            ("sseqid", Column::from_strings(vec!["A*01"; n])),
            ("full_count", Column::from_ints(counts.clone())),
            (
                "full_ratio",
                Column::from_floats(counts.iter().map(|c| *c as f64 / 200.0)),
            ),
            (
                "ratio",
                Column::from_floats(counts.iter().map(|c| *c as f64 / 200.0)),
            ),
            ("aln_qseq", Column::from_strings(sequences)),
            ("aln_mismatch", Column::from_ints(distances)),
        ])
        .unwrap()
    }

    #[test]
    fn reported_rows_get_the_evidence_of_their_sequence_in_their_donor() {
        let all = clusters();
        // Reported: the allele and the variant in donor 1.
        let mut reported = all.filter(&first_two(&all));
        add(&mut reported, &all, &COLUMNS);
        for name in COLUMNS {
            assert!(reported.column(name).is_ok(), "{name}");
        }
        let floats = |name: &str| reported.column(name).unwrap().to_f64().unwrap();
        // 200 reads are two copies; the variant holds one.
        assert_eq!(floats("copies"), [Some(2.0), Some(1.0)]);
        assert_eq!(reported.ints("donors_seen").unwrap(), [Some(12), Some(2)]);
        assert_eq!(reported.ints("carriers").unwrap(), [Some(12), Some(1)]);
        let relation: Vec<String> = text(&reported, "relation").unwrap();
        assert_eq!(relation, ["top of gene", "1 difference"]);
        assert_eq!(
            *reported.column("segregates").unwrap(),
            Column::Bool(vec![Some(false), Some(true)])
        );
        // No artifacts were seen on this tiny plate, so their tail is the
        // default one and the evidence modest.
        assert!(floats("evidence")[1].unwrap() > 0.5);
    }

    /// Evidence for `reported`, learned from the clusters `all`.
    fn add(reported: &mut Frame, all: &Frame, which: &[&str]) {
        let (observations, donors) =
            evidence::observations::from_clusters_with_donors(all, &WORKING).unwrap();
        let names = reported.has_column("allele_name").then_some("allele_name");
        add_evidence_columns(reported, observations, &donors, "aln_qseq", names, which).unwrap();
    }

    #[test]
    fn a_chimera_is_given_with_its_two_sequences_and_where_they_join() {
        // Twelve donors with A*01. The first also has A*02, which differs
        // from it at bases 2 and 9, and a sequence with base 2 of A*01
        // and base 9 of A*02.
        let (first, second, joined) = ("ACGTACGTAC", "ATGTACGTTC", "ACGTACGTTC");
        let mut rows: Vec<(i64, &str, &str, i64, i64)> =
            (1..=12).map(|well| (well, "A*01", first, 200, 0)).collect();
        rows.push((1, "A*02", second, 150, 0));
        rows.push((1, "A*01", joined, 20, 1));
        let all = Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|r| r.0))),
            ("case", Column::from_strings(vec!["D"; rows.len()])),
            ("sseqid", Column::from_strings(rows.iter().map(|r| r.1))),
            ("full_count", Column::from_ints(rows.iter().map(|r| r.3))),
            (
                "full_ratio",
                Column::from_floats(rows.iter().map(|r| r.3 as f64 / 200.0)),
            ),
            (
                "ratio",
                Column::from_floats(rows.iter().map(|r| r.3 as f64 / 200.0)),
            ),
            ("aln_qseq", Column::from_strings(rows.iter().map(|r| r.2))),
            ("aln_mismatch", Column::from_ints(rows.iter().map(|r| r.4))),
        ])
        .unwrap();
        // Reported: A*01 of the first donor and the joined sequence, by
        // the names of the table. A*02 is not among the reported rows.
        let mask: Vec<bool> = rows.iter().map(|r| r.0 == 1 && r.2 != second).collect();
        let mut reported = all.filter(&mask);
        reported
            .set_column("allele_name", Column::from_strings(["A*01", "A*01_S0001"]))
            .unwrap();
        add(&mut reported, &all, &COLUMNS);
        let of = |name: &str| text(&reported, name).unwrap();
        assert_eq!(of("relation"), ["top of gene", "chimera"]);
        // It starts like A*01, by the name of the table, and ends like
        // A*02, named as the database names it.
        assert_eq!(of("chimera_start"), ["", "A*01"]);
        assert_eq!(of("chimera_end"), ["", "A*02"]);
        // Bases 1 to 2 fit A*01 alone, bases 9 to 10 A*02 alone.
        assert_eq!(of("chimera_join"), ["", "2-9"]);
        // The join can lie at 7 of 10 bases; 200 and 150 reads allow
        // 0.7 x 200 x 150 / 350 = 60 joins, and a tenth of that is
        // expected where the plate has too few joins to learn from.
        assert_eq!(of("chimera_expected_count"), ["", "6.0"]);
        // 20 reads are near what a join gives and far from the 200 of a
        // copy: the reads are those of a join.
        let odds: f64 = of("chimera_log_odds")[1].parse().unwrap();
        assert!(odds > 2.0, "{odds}");
        assert_eq!(of("chimera_log_odds")[0], "");
        // No donor holds it as an allele.
        assert_eq!(of("carriers_not_chimera"), ["", "0"]);
    }

    #[test]
    fn a_table_of_database_sequences_gets_the_columns_that_need_no_artifacts() {
        let all = clusters();
        let mut reported = all.filter(&first_two(&all));
        add(&mut reported, &all, &WITHOUT_ARTIFACTS);
        for name in COLUMNS {
            assert_eq!(
                reported.has_column(name),
                WITHOUT_ARTIFACTS.contains(&name),
                "{name}"
            );
        }
        assert_eq!(reported.ints("carriers").unwrap(), [Some(12), Some(1)]);
    }

    fn first_two(frame: &Frame) -> Vec<bool> {
        (0..frame.nrows()).map(|row| row < 2).collect()
    }

    #[test]
    fn segregation_is_left_open_for_a_handful_of_donors() {
        let all = clusters_of(6);
        let mut reported = all.filter(&first_two(&all));
        add(&mut reported, &all, &COLUMNS);
        assert_eq!(
            *reported.column("segregates").unwrap(),
            Column::Bool(vec![None, None])
        );
        // The other columns are still given.
        assert_eq!(reported.ints("carriers").unwrap(), [Some(6), Some(1)]);
    }

    #[test]
    fn three_significant_digits() {
        assert_eq!(rounded(1.23456), 1.23);
        assert_eq!(rounded(0.0123456), 0.0123);
        assert_eq!(rounded(1234.56), 1230.0);
        assert_eq!(rounded(0.0), 0.0);
    }
}
