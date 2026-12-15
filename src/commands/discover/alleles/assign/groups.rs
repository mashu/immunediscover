//! The assigned reads of a donor that show the same matched part, put
//! together into one row.

use std::collections::HashMap;

use super::matches::Assigned;
use super::text_cells;
use crate::columns::read_quality::ReadErrors;
use crate::error::Result;
use crate::frame::{Column, Frame};

/// Reads of a portion with the same values in these columns are one
/// group: the same part of a read, matched to the same sequence of the
/// search database.
pub(super) const GROUPED_BY: [&str; 4] = ["well", "case", "sseqid", "qseq"];

/// Groups with the same values in these columns are one row of the
/// result: one sequence with its flanks in one donor.
pub(super) const ONE_ROW: [&str; 3] = ["well", "case", "qseq"];

/// Group the assigned reads of a portion by identical segment: one row
/// per group with its number of reads (`full_count`), and for every
/// group the expected errors of its reads, in the order of the reads.
pub(super) fn groups_of(
    expected_errors: Option<&[Option<f64>]>,
    assigned: Assigned,
) -> Result<(Frame, Vec<Vec<Option<f64>>>)> {
    let groups = assigned.rows.group_by(&GROUPED_BY)?;
    let errors: Vec<Vec<Option<f64>>> = groups
        .iter()
        .map(|rows| {
            rows.iter()
                .map(|&row| expected_errors.and_then(|e| e[assigned.read_rows[row]]))
                .collect()
        })
        .collect();
    let sizes: Vec<i64> = groups.iter().map(|rows| rows.len() as i64).collect();
    let mut table = assigned.rows.take(&groups.first_rows());
    table.push_column("full_count", Column::from_ints(sizes))?;
    Ok((table, errors))
}

/// Put the groups of the portions together: a part of a read found in
/// several portions, or matched to several sequences of the search
/// database, is one row. `errors` holds the expected errors of the reads
/// of every group.
pub(super) fn one_row_per_part(stacked: &Frame, errors: Vec<Vec<Option<f64>>>) -> Result<Frame> {
    let counted: Vec<i64> = stacked
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let subjects = text_cells(stacked, "sseqid")?;
    let rows_of = stacked.group_by(&ONE_ROW)?;
    let mut sizes: Vec<i64> = Vec::new();
    let mut representatives: Vec<usize> = Vec::new();
    // How well the reads of every row were read, if the table says.
    let mut read_errors = ReadErrors::default();
    for (cluster, rows) in rows_of.iter().enumerate() {
        let mut reads_of: HashMap<&str, i64> = HashMap::new();
        for &row in rows {
            *reads_of.entry(subjects[row].as_str()).or_default() += counted[row];
            for &value in &errors[row] {
                read_errors.add(cluster, value);
            }
        }
        let (&subject, _) = reads_of
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .expect("groups are non-empty");
        // The row that stands for the group: one matched to that sequence.
        let representative = rows
            .iter()
            .copied()
            .find(|&row| subjects[row] == subject)
            .expect("the sequence was taken from these rows");
        representatives.push(representative);
        sizes.push(rows.iter().map(|&row| counted[row]).sum());
    }
    drop(errors);
    let mut clusters = stacked.take(&representatives);
    clusters.set_column("full_count", Column::from_ints(sizes))?;
    read_errors.push_columns(&mut clusters)?;
    clusters.sorted_asc(&ONE_ROW)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::discover::alleles::MATCHED_FROM;

    #[test]
    fn a_part_matched_to_several_sequences_is_one_row() {
        let stacked = Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1, 2])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D1", "D2"])),
            (
                "sseqid",
                Column::from_strings(["B*01.f1", "A*01.f1", "A*01.f1", "A*01.f2", "B*01.f1"]),
            ),
            (
                "qseq",
                Column::from_strings(["ACGT", "ACGT", "TTTT", "ACGT", "ACGT"]),
            ),
            (MATCHED_FROM, Column::from_ints([7, 2, 0, 4, 7])),
            ("full_count", Column::from_ints([3, 3, 5, 1, 4])),
        ])
        .unwrap();
        let errors = vec![vec![]; 5];
        let rows = one_row_per_part(&stacked, errors).unwrap();
        let cell = |column: &str| -> Vec<String> { text_cells(&rows, column).unwrap() };
        assert_eq!(cell("qseq"), ["ACGT", "TTTT", "ACGT"]);
        // Three reads were matched to B*01.f1 and three to A*01.f1: the
        // sequence with most reads, and of equals the first by name.
        assert_eq!(cell("sseqid"), ["A*01.f1", "A*01.f1", "B*01.f1"]);
        assert_eq!(
            rows.ints("full_count").unwrap(),
            [Some(7), Some(5), Some(4)]
        );
        // Where the match starts goes with the sequence it was matched to.
        assert_eq!(
            rows.ints(MATCHED_FROM).unwrap(),
            [Some(2), Some(0), Some(7)]
        );
    }
}
