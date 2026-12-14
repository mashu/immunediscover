//! The evidence columns: how much of every reported sequence a well
//! holds, and what the rest of the plate says about it.
//!
//! The evidence is computed on everything a run saw, before the
//! abundance cuts ([`crate::evidence`]): the sequences that are cut are
//! what the artifacts of the plate look like. A command hands over one
//! [`Observation`] per sequence and well and names the columns it can
//! stand for.
//!
//! A sample is measured per well (`copies`, `evidence`, `relation`,
//! `usual_parent_ratio`); donors are counted per case (`donors_seen`,
//! `carriers`, `segregates`): two wells that hold the same case are one
//! donor.

use std::collections::HashMap;

use super::counts::VariantColumns;
use crate::error::Result;
use crate::evidence::amplification::MIN_GENE_READS;
use crate::evidence::observations::{ClusterColumns, Donor};
use crate::evidence::plate::{measured_donors, MIN_PLATE_DONORS};
use crate::evidence::{self, Kind, Observation, Wells};
use crate::frame::{Column, Frame};
use crate::warn;

/// How a written cluster table names the nearest database allele, the
/// sequence and its distance from that allele.
pub const WRITTEN: ClusterColumns<'static> = ClusterColumns {
    nearest: super::NEAREST_ALLELE,
    sequence: super::SEQUENCE,
    distance: super::DB_DISTANCE,
};

/// Names of the evidence columns, in table order.
pub const COLUMNS: [&str; 7] = [
    "copies",
    "evidence",
    "relation",
    "donors_seen",
    "carriers",
    "segregates",
    "usual_parent_ratio",
];

/// The columns that do not rest on artifacts: for a table that holds
/// database sequences only, so that the plate shows no artifacts to learn
/// from. How many copies a well holds, and how the sequence is spread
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
                v.text()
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

/// One observation per sequence and well from a table that already
/// counts reads per sequence (`count`, `ratio`, and `full_count`,
/// `full_ratio` where there are flank versions). `columns` names well,
/// donor, gene, nearest database allele and sequence; `distance` the
/// column with the differences from that allele (none: every row is a
/// database sequence). Returns the observations and how every well is
/// keyed, in the order of the well numbers of the observations.
///
/// A sequence has one name, and so one gene, on the whole plate. A table
/// that lists it under several (an older table, or one put together from
/// several runs) gives it the name under which it has the most reads on
/// the plate, the first by name among equals.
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

    let mut well_of: HashMap<(&str, &str), usize> = HashMap::new();
    let mut donors: Vec<Donor> = Vec::new();
    let mut index: HashMap<(usize, &str), usize> = HashMap::new();
    let mut observations: Vec<Observation> = Vec::new();
    // Per observation: the reads under every name (gene and allele).
    let mut reads_by_name: Vec<HashMap<(&str, &str), u64>> = Vec::new();
    for row in 0..table.nrows() {
        let sequence = sequences[row].as_str();
        if sequence.is_empty() {
            continue;
        }
        let well = *well_of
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
        let i = *index.entry((well, sequence)).or_insert_with(|| {
            observations.push(Observation {
                well,
                gene: String::new(),
                nearest: String::new(),
                sequence: sequence.to_string(),
                count: 0,
                best_full_count: 0,
                best_full_ratio: 0.0,
                ratio: 0.0,
                db_distance: differences,
                evidence: Default::default(),
            });
            reads_by_name.push(HashMap::new());
            observations.len() - 1
        });
        let o = &mut observations[i];
        // `count` repeats on the flank versions of a sequence.
        o.count = o.count.max(reads);
        let under_name = reads_by_name[i]
            .entry((genes[row].as_str(), names[row].as_str()))
            .or_insert(0);
        *under_name = (*under_name).max(reads);
        o.best_full_count = o.best_full_count.max(full);
        o.best_full_ratio = o.best_full_ratio.max(full_share);
        o.ratio = o.ratio.max(at(&ratio, row));
        o.db_distance = o.db_distance.min(differences);
    }
    let mut on_plate: HashMap<&str, HashMap<(&str, &str), u64>> = HashMap::new();
    for (o, by_name) in observations.iter().zip(&reads_by_name) {
        let of_sequence = on_plate.entry(o.sequence.as_str()).or_default();
        for (name, reads) in by_name {
            *of_sequence.entry(*name).or_insert(0) += reads;
        }
    }
    let named: Vec<(String, String)> = observations
        .iter()
        .map(|o| {
            let ((gene, name), _) = on_plate[o.sequence.as_str()]
                .iter()
                .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                .expect("every observation has at least one row");
            (gene.to_string(), name.to_string())
        })
        .collect();
    for (o, (gene, name)) in observations.iter_mut().zip(named) {
        o.gene = gene;
        o.nearest = name;
    }
    Ok((observations, donors))
}

/// Add evidence columns to the reported rows.
///
/// `observations` are all sequences of the run, one per sequence and
/// well, before any abundance cut; `donors` gives well and case of the
/// well numbers in them. Wells with the same case hold the same donor.
/// Rows of `reported` are matched by well, case and the sequence in
/// `sequence_column`. `which` are the columns to add, out of [`COLUMNS`].
pub fn add_evidence_columns(
    reported: &mut Frame,
    mut observations: Vec<Observation>,
    donors: &[Donor],
    sequence_column: &str,
    which: &[&str],
) -> Result<()> {
    let wells = Wells::of(donors);
    evidence::assess(&mut observations, &wells);
    // Wells in which no gene has the reads to say what one copy gives.
    let mut measured = vec![false; wells.len()];
    for o in &observations {
        measured[o.well] |= o.evidence.dosage.is_some();
    }
    let shallow = measured.iter().filter(|measured| !**measured).count();
    if shallow > 0 {
        warn!(
            "{shallow} of {} wells have too few reads to say what one copy of a gene gives there \
             (fewer than {MIN_GENE_READS} reads of every gene). Their rows have no `copies` and \
             no `evidence`. A donor with only such wells is not counted in `carriers`, and is \
             not one of the donors that `segregates` is decided on.",
            wells.len()
        );
    }
    // Segregation is a statement about a cohort: about the donors that
    // can be told to carry a sequence or not.
    let told = measured_donors(&observations, &wells);
    let cohort = told >= MIN_PLATE_DONORS;
    if !cohort {
        if told == wells.donors() {
            warn!(
                "Only {} donor(s) in this run: `segregates` is left empty, and the evidence \
                 columns rest on little, because the rates behind them are learned from the \
                 donors analysed together.",
                wells.donors()
            );
        } else {
            warn!(
                "Only {told} of the {} donors of this run have a well with reads enough to say \
                 what one copy of a gene gives: `segregates` is left empty, and the evidence \
                 columns rest on little, because the rates behind them are learned from the \
                 donors analysed together.",
                wells.donors()
            );
        }
    }

    let mut by_key: HashMap<(&str, &str, &str), &Observation> = HashMap::new();
    for o in &observations {
        let (well, case) = &donors[o.well];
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
            "donors_seen" => ints(&|o| o.evidence.donors_seen as i64),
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

    /// A well per donor.
    fn clusters_of(donors: i64) -> Frame {
        clusters_in(donors, |well| format!("D{well}"))
    }

    /// `wells` wells; `case` names the donor of each.
    fn clusters_in(wells_on_plate: i64, case: impl Fn(i64) -> String) -> Frame {
        let donors = wells_on_plate;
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
            (
                "case",
                Column::from_strings(wells.iter().map(|well| case(*well))),
            ),
            ("well", Column::from_ints(wells)),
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
        add_evidence_columns(reported, observations, &donors, "aln_qseq", which).unwrap();
    }

    #[test]
    fn a_join_of_two_more_abundant_sequences_is_told_by_its_relation() {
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
            (
                "case",
                Column::from_strings(rows.iter().map(|r| format!("D{}", r.0))),
            ),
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
        assert_eq!(of("relation"), ["top of gene", "join of two"]);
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
    fn two_wells_of_one_donor_are_one_donor() {
        // Wells 1 and 2 hold the same donor, the only one with the
        // variant: 100 reads in the first well, three in the second.
        let all = clusters_in(12, |well| format!("D{}", well.max(2)));
        let mut reported = all.filter(&(0..all.nrows()).map(|row| row < 4).collect::<Vec<_>>());
        add(&mut reported, &all, &COLUMNS);
        let floats = |name: &str| reported.column(name).unwrap().to_f64().unwrap();
        // Measured per well: two copies of the allele in either, one copy
        // of the variant in the first and next to none in the second.
        assert_eq!(
            floats("copies"),
            [Some(2.0), Some(1.0), Some(2.0), Some(0.03)]
        );
        // Counted per donor: eleven donors, one of them with the variant.
        assert_eq!(
            reported.ints("donors_seen").unwrap(),
            [Some(11), Some(1), Some(11), Some(1)]
        );
        assert_eq!(
            reported.ints("carriers").unwrap(),
            [Some(11), Some(1), Some(11), Some(1)]
        );
        assert_eq!(
            *reported.column("segregates").unwrap(),
            Column::Bool(vec![Some(false), Some(true), Some(false), Some(true)])
        );
    }

    #[test]
    fn a_sequence_listed_under_two_names_is_one_sequence_of_one_gene() {
        // An older table: the same sequence under a name of gene A in
        // most wells and under one of gene B in the others. Whatever the
        // order of the rows, it is one sequence, of the gene under which
        // it has the most reads.
        let rows: Vec<(i64, &str, &str)> = (1..=12)
            .map(|well| {
                if well % 4 == 0 {
                    (well, "B", "B*01")
                } else {
                    (well, "A", "A*01")
                }
            })
            .collect();
        let table = |rows: &[(i64, &str, &str)]| {
            Frame::from_columns([
                ("well", Column::from_ints(rows.iter().map(|r| r.0))),
                (
                    "case",
                    Column::from_strings(rows.iter().map(|r| format!("D{}", r.0))),
                ),
                ("gene", Column::from_strings(rows.iter().map(|r| r.1))),
                (
                    "allele_name",
                    Column::from_strings(rows.iter().map(|r| r.2)),
                ),
                ("sequence", Column::from_strings(vec!["ACGT"; rows.len()])),
                ("count", Column::from_ints(vec![100; rows.len()])),
                ("ratio", Column::from_floats(vec![1.0; rows.len()])),
            ])
            .unwrap()
        };
        let columns = VariantColumns {
            well: "well",
            case: "case",
            gene: "gene",
            name: "allele_name",
            sequence: "sequence",
        };
        let mut turned = rows.clone();
        turned.reverse();
        for rows in [rows, turned] {
            let (observations, donors) = observations_of(&table(&rows), &columns, None).unwrap();
            assert_eq!((observations.len(), donors.len()), (12, 12));
            assert!(observations
                .iter()
                .all(|o| o.gene == "A" && o.nearest == "A*01"));
        }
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
