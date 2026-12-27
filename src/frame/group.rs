//! Grouping the rows of a table.
//!
//! Two rows belong to one group when they are equal in every grouping
//! column ([`super::value::Key`]). The groups come in the order of their
//! first row, and the rows of a group in the order of the table: whatever
//! the table holds and however large it is, so that what a command writes
//! group by group can be told from the table it read.

use std::collections::HashMap;

use super::table::Frame;
use super::value::Key;
use crate::error::Result;

/// Partition of a frame's rows into groups.
#[derive(Debug, Clone, PartialEq)]
pub struct Groups {
    rows: Vec<Vec<usize>>,
    nrows: usize,
}

impl Groups {
    pub fn len(&self) -> usize {
        self.rows.len()
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// The rows of every group: the groups in the order of their first
    /// row, the rows of a group in the order of the table.
    pub fn iter(&self) -> impl Iterator<Item = &[usize]> + '_ {
        self.rows.iter().map(Vec::as_slice)
    }

    /// One value per group, given to every row of the group: the values
    /// in the order of the rows of the table.
    pub fn broadcast<T: Clone>(&self, mut per_group: impl FnMut(&[usize]) -> T) -> Vec<T> {
        // Every row is in one group, so every place is filled; until it
        // is, it holds nothing.
        let mut out: Vec<Option<T>> = vec![None; self.nrows];
        for rows in &self.rows {
            let value = per_group(rows);
            for &row in rows {
                out[row] = Some(value.clone());
            }
        }
        out.into_iter().flatten().collect()
    }

    /// One value per row, worked out group by group: the values in the
    /// order of the rows of the table.
    pub fn map_rows<T: Clone + Default>(
        &self,
        mut per_group: impl FnMut(&[usize]) -> Vec<T>,
    ) -> Vec<T> {
        let mut out = vec![T::default(); self.nrows];
        for rows in &self.rows {
            let values = per_group(rows);
            debug_assert_eq!(values.len(), rows.len());
            for (&row, value) in rows.iter().zip(values) {
                out[row] = value;
            }
        }
        out
    }

    /// First row of every group (the group's representative).
    pub fn first_rows(&self) -> Vec<usize> {
        self.rows.iter().map(|rows| rows[0]).collect()
    }
}

impl Frame {
    /// The groups of rows that are equal in the columns `names`.
    pub fn group_by<S: AsRef<str>>(&self, names: &[S]) -> Result<Groups> {
        let indices = self.indices_of(names)?;
        let nrows = self.nrows();
        let mut group_of: HashMap<Vec<Key<'_>>, usize> = HashMap::new();
        let mut rows: Vec<Vec<usize>> = Vec::new();
        for row in 0..nrows {
            let group = *group_of
                .entry(self.row_key(row, &indices))
                .or_insert(rows.len());
            match rows.get_mut(group) {
                Some(of_group) => of_group.push(row),
                None => rows.push(vec![row]),
            }
        }
        Ok(Groups { rows, nrows })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn order(frame: &Frame, cols: &[&str]) -> Vec<usize> {
        frame.group_by(cols).unwrap().first_rows()
    }

    /// The first rows of the groups, by another way than the one of
    /// [`Frame::group_by`]: a row starts a group when no row before it is
    /// equal to it in every cell.
    fn first_of_their_kind(rows: &[Vec<&str>]) -> Vec<usize> {
        (0..rows.len())
            .filter(|&row| !rows[..row].contains(&rows[row]))
            .collect()
    }

    #[test]
    fn groups_come_in_the_order_of_their_first_row() {
        let f =
            Frame::from_columns([("s", Column::from_strings(["b", "a", "b", "c", "a"]))]).unwrap();
        assert_eq!(order(&f, &["s"]), vec![0, 1, 3]);
        let groups = f.group_by(&["s"]).unwrap();
        let rows: Vec<&[usize]> = groups.iter().collect();
        assert_eq!(rows, [&[0, 2][..], &[1, 4][..], &[3][..]]);
    }

    #[test]
    fn numbers_group_in_the_order_of_their_first_row_as_text_does() {
        // Small whole numbers close together, whole numbers far apart,
        // numbers with a fraction, truth values and empty cells: none of
        // them is put in the order of its values.
        let f = Frame::from_columns([("n", Column::from_ints([3, 1, 3, 2, 1]))]).unwrap();
        assert_eq!(order(&f, &["n"]), vec![0, 1, 3]);
        let f = Frame::from_columns([("n", Column::from_ints([100, 1, 50, 1]))]).unwrap();
        assert_eq!(order(&f, &["n"]), vec![0, 1, 2]);
        let f = Frame::from_columns([("f", Column::from_floats([2.0, 1.0, 2.0, 1.5]))]).unwrap();
        assert_eq!(order(&f, &["f"]), vec![0, 1, 3]);
        let f = Frame::from_columns([("b", Column::from_bools([true, false, true]))]).unwrap();
        assert_eq!(order(&f, &["b"]), vec![0, 1]);
        let f =
            Frame::from_columns([("n", Column::Int(vec![Some(3), None, Some(1), None]))]).unwrap();
        assert_eq!(order(&f, &["n"]), vec![0, 1, 2]);
    }

    #[test]
    fn several_columns_group_by_the_first_row_of_every_combination() {
        let s = ["b", "a", "b", "c", "a", "c", "b"];
        let t = ["y", "x", "x", "y", "y", "x", "y"];
        let f = Frame::from_columns([
            ("s", Column::from_strings(s)),
            ("t", Column::from_strings(t)),
        ])
        .unwrap();
        let rows: Vec<Vec<&str>> = s.iter().zip(&t).map(|(s, t)| vec![*s, *t]).collect();
        assert_eq!(order(&f, &["s", "t"]), first_of_their_kind(&rows));
        assert_eq!(order(&f, &["s", "t"]), vec![0, 1, 2, 3, 4, 5]);
    }

    #[test]
    fn the_order_of_the_groups_does_not_depend_on_the_size_of_the_table() {
        // The same four rows, followed by more and more rows that repeat
        // them: the groups stay in the order of the first four rows,
        // however few values the columns hold for their length.
        let start = [("d2", "B"), ("d1", "B"), ("d2", "A"), ("d1", "A")];
        for repeats in [0usize, 1, 5, 60, 700] {
            let rows: Vec<(&str, &str)> = start
                .iter()
                .copied()
                .chain((0..repeats * 4).map(|i| start[(i * 3 + 1) % 4]))
                .collect();
            let f = Frame::from_columns([
                ("donor", Column::from_strings(rows.iter().map(|r| r.0))),
                ("gene", Column::from_strings(rows.iter().map(|r| r.1))),
            ])
            .unwrap();
            assert_eq!(order(&f, &["donor", "gene"]), vec![0, 1, 2, 3], "{repeats}");
        }
    }

    #[test]
    fn every_row_is_in_one_group() {
        let f = Frame::from_columns([("s", Column::from_strings(["b", "a", "b"]))]).unwrap();
        let groups = f.group_by(&["s"]).unwrap();
        let mut rows: Vec<usize> = groups.iter().flatten().copied().collect();
        rows.sort_unstable();
        assert_eq!(rows, vec![0, 1, 2]);
        // A table without rows has no group.
        let empty = Frame::from_columns([("s", Column::Str(Vec::new()))]).unwrap();
        assert!(empty.group_by(&["s"]).unwrap().is_empty());
    }

    #[test]
    fn broadcast_spreads_group_value() {
        let f = Frame::from_columns([("s", Column::from_strings(["b", "a", "b"]))]).unwrap();
        let sizes = f.group_by(&["s"]).unwrap().broadcast(|rows| rows.len());
        assert_eq!(sizes, vec![2, 1, 2]);
    }
}
