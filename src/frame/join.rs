//! Equi-joins. The rows of the left table keep their order, each with
//! every row of the right table that fits it (those in the order of the
//! right table); the rows that only the right table has follow.

use std::collections::HashMap;

use super::table::Frame;
use super::value::Key;
use crate::error::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoinKind {
    Left,
    Outer,
}

impl JoinKind {
    pub fn label(self) -> &'static str {
        match self {
            JoinKind::Left => "left",
            JoinKind::Outer => "outer",
        }
    }
}

/// Join `left` and `right` on their key columns: the first of `left_on`
/// with the first of `right_on`, and so on.
///
/// The key columns keep the names of the left table. Another column of
/// the right table whose name the result has already is given the name
/// followed by `_1` (or `_2`, ...: the first that is free).
///
/// A row without a key could be joined to no row, so a table with an
/// empty key cell is refused; the message names the file and the line.
pub fn join(
    left: &Frame,
    right: &Frame,
    left_on: &[String],
    right_on: &[String],
    kind: JoinKind,
) -> Result<Frame> {
    if left_on.len() != right_on.len() || left_on.is_empty() {
        return Err(Error::invalid(
            "A join needs key columns, and as many of the right table as of the left table",
        ));
    }
    let left_keys = left.indices_of(left_on)?;
    let right_keys = right.indices_of(right_on)?;
    require_keys(left, &left_keys)?;
    require_keys(right, &right_keys)?;
    for (&l, &r) in left_keys.iter().zip(&right_keys) {
        if left.column_at(l).is_numeric() != right.column_at(r).is_numeric() {
            return Err(Error::invalid(format!(
                "The key column '{}' holds {} in the left table, and '{}' holds {} in the right table: a number and a text are never equal, so no row would find its partner",
                left.names()[l],
                kind_of(left.column_at(l).is_numeric()),
                right.names()[r],
                kind_of(right.column_at(r).is_numeric()),
            )));
        }
    }

    // The rows of the right table under every key, in their order.
    let mut partners: HashMap<Vec<Key<'_>>, Vec<usize>> = HashMap::with_capacity(right.nrows());
    for row in 0..right.nrows() {
        partners
            .entry(right.row_key(row, &right_keys))
            .or_default()
            .push(row);
    }
    // The rows of the left table in their order: each with every row of
    // the right table that fits it, or alone.
    let mut left_rows: Vec<Option<usize>> = Vec::with_capacity(left.nrows());
    let mut right_rows: Vec<Option<usize>> = Vec::with_capacity(left.nrows());
    let mut joined = vec![false; right.nrows()];
    for row in 0..left.nrows() {
        match partners.get(&left.row_key(row, &left_keys)) {
            Some(fitting) => {
                for &partner in fitting {
                    left_rows.push(Some(row));
                    right_rows.push(Some(partner));
                    joined[partner] = true;
                }
            }
            None => {
                left_rows.push(Some(row));
                right_rows.push(None);
            }
        }
    }
    // The rows that only the right table has come after them.
    let right_only: Vec<usize> = match kind {
        JoinKind::Outer => (0..right.nrows()).filter(|&row| !joined[row]).collect(),
        JoinKind::Left => Vec::new(),
    };
    let from_left: Vec<usize> = left_rows.iter().flatten().copied().collect();
    left_rows.extend(right_only.iter().map(|_| None));
    right_rows.extend(right_only.iter().map(|&row| Some(row)));

    let mut out = Frame::new();
    for (c, name) in left.names().iter().enumerate() {
        let column = match left_keys.iter().position(|&k| k == c) {
            // The key of a row that only the right table has is the key
            // it has there.
            Some(k) => left
                .column_at(c)
                .take(&from_left)
                .append(right.column_at(right_keys[k]).take(&right_only)),
            None => left.column_at(c).take_optional(&left_rows),
        };
        out.push_column(name.clone(), column)?;
    }
    for (c, name) in right.names().iter().enumerate() {
        if right_keys.contains(&c) {
            continue;
        }
        let free = free_name(&out, name);
        out.push_column(free, right.column_at(c).take_optional(&right_rows))?;
    }
    Ok(out)
}

fn kind_of(numeric: bool) -> &'static str {
    if numeric {
        "numbers"
    } else {
        "text"
    }
}

/// Refuse a table with a row that has no key.
fn require_keys(frame: &Frame, keys: &[usize]) -> Result<()> {
    let lacking = keys
        .iter()
        .filter_map(|&key| {
            let row = frame
                .column_at(key)
                .iter()
                .position(|cell| cell.is_missing())?;
            Some((row, key))
        })
        .min();
    match lacking {
        None => Ok(()),
        Some((row, key)) => Err(Error::invalid(format!(
            "{} has nothing in the column '{}', which is a key of the join. A row without a key can be joined to no row: fill in the cell, or take such rows out first (`table filter`)",
            frame.place_of(row),
            frame.names()[key]
        ))),
    }
}

/// `name`, or `name` followed by `_1`, `_2`, ...: the first that no
/// column of `frame` has.
fn free_name(frame: &Frame, name: &str) -> String {
    let mut free = name.to_string();
    let mut tried = 0usize;
    while frame.has_column(&free) {
        tried += 1;
        free = format!("{name}_{tried}");
    }
    free
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn keys(frame: &Frame, column: &str) -> Vec<String> {
        frame
            .column(column)
            .unwrap()
            .iter()
            .map(|v| v.text())
            .collect()
    }

    fn on() -> Vec<String> {
        vec!["key".to_string()]
    }

    #[test]
    fn the_rows_of_the_left_table_stay_in_their_order() {
        let l = Frame::from_columns([
            ("key", Column::from_strings(["a", "b", "c", "b"])),
            ("val", Column::from_ints([1, 2, 3, 4])),
        ])
        .unwrap();
        let r = Frame::from_columns([
            ("key", Column::from_strings(["c", "b", "d"])),
            ("score", Column::from_ints([10, 20, 30])),
        ])
        .unwrap();
        let out = join(&l, &r, &on(), &on(), JoinKind::Left).unwrap();
        assert_eq!(keys(&out, "key"), ["a", "b", "c", "b"]);
        assert_eq!(keys(&out, "score"), ["", "20", "10", "20"]);
        let outer = join(&l, &r, &on(), &on(), JoinKind::Outer).unwrap();
        // What only the right table has comes after them.
        assert_eq!(keys(&outer, "key"), ["a", "b", "c", "b", "d"]);
        assert_eq!(keys(&outer, "val"), ["1", "2", "3", "4", ""]);
    }

    #[test]
    fn several_partners_follow_in_the_order_of_the_right_table_under_unique_names() {
        let l = Frame::from_columns([
            ("key", Column::from_strings(["a", "b"])),
            ("val", Column::from_ints([1, 2])),
        ])
        .unwrap();
        let r = Frame::from_columns([
            ("key", Column::from_strings(["c", "b", "d", "b", "a"])),
            ("val", Column::from_ints([10, 20, 30, 40, 50])),
        ])
        .unwrap();
        let out = join(&l, &r, &on(), &on(), JoinKind::Outer).unwrap();
        assert_eq!(out.names(), ["key", "val", "val_1"]);
        assert_eq!(keys(&out, "key"), ["a", "b", "b", "c", "d"]);
        assert_eq!(keys(&out, "val_1"), ["50", "20", "40", "10", "30"]);
    }

    #[test]
    fn the_result_does_not_depend_on_the_order_of_the_rows_of_either_table() {
        // Every pair of rows with the same key, by going through all
        // pairs: what a join is, said without a table of keys.
        let left_keys = ["b", "a", "c", "b", "a", "e"];
        let right_keys = ["a", "d", "b", "a", "c", "c"];
        let mut expected: Vec<(String, String)> = Vec::new();
        for (l, left) in left_keys.iter().enumerate() {
            let before = expected.len();
            for (r, right) in right_keys.iter().enumerate() {
                if left == right {
                    expected.push((l.to_string(), r.to_string()));
                }
            }
            if expected.len() == before {
                expected.push((l.to_string(), String::new()));
            }
        }
        let table = |keys: &[&str], column: &str| {
            Frame::from_columns([
                ("key", Column::from_strings(keys.iter().copied())),
                (column, Column::from_ints(0..keys.len() as i64)),
            ])
            .unwrap()
        };
        let (l, r) = (table(&left_keys, "left"), table(&right_keys, "right"));
        let out = join(&l, &r, &on(), &on(), JoinKind::Left).unwrap();
        let pairs: Vec<(String, String)> = keys(&out, "left")
            .into_iter()
            .zip(keys(&out, "right"))
            .collect();
        assert_eq!(pairs, expected);
        // Sorted tables are joined like any other: the same pairs.
        let (ls, rs) = (
            l.sorted_asc(&["key"]).unwrap(),
            r.sorted_asc(&["key"]).unwrap(),
        );
        let sorted = join(&ls, &rs, &on(), &on(), JoinKind::Left).unwrap();
        let mut of_sorted: Vec<(String, String)> = keys(&sorted, "left")
            .into_iter()
            .zip(keys(&sorted, "right"))
            .collect();
        of_sorted.sort();
        let mut of_unsorted = pairs.clone();
        of_unsorted.sort();
        assert_eq!(of_sorted, of_unsorted);
        // And in a sorted left table the rows keep their order too:
        // two rows `a` with two partners each, two rows `b` with one,
        // one row `c` with two, and `e` alone.
        assert_eq!(
            keys(&sorted, "key"),
            ["a", "a", "a", "a", "b", "b", "c", "c", "e"]
        );
    }

    #[test]
    fn a_row_without_a_key_is_refused_with_its_place() {
        let mut l = Frame::from_columns([
            ("key", Column::Str(vec![Some("a".into()), None])),
            ("other", Column::Str(vec![None, Some("x".into())])),
        ])
        .unwrap();
        l.set_origin_with_lines("donors.tsv", 2, Vec::new());
        let r = Frame::from_columns([("key", Column::from_strings(["a"]))]).unwrap();
        let refused = join(&l, &r, &on(), &on(), JoinKind::Left)
            .unwrap_err()
            .to_string();
        assert!(
            refused.starts_with("donors.tsv: line 3 has nothing in the column 'key'"),
            "{refused}"
        );
        assert!(refused.contains("fill in the cell"), "{refused}");
        // An empty cell in a column that is no key is no fault.
        let l = l.select(&["other", "key"]).unwrap().take(&[0]);
        assert!(join(&l, &r, &on(), &on(), JoinKind::Left).is_ok());
    }

    #[test]
    fn a_number_and_a_text_as_keys_are_refused() {
        let l = Frame::from_columns([("key", Column::from_ints([1]))]).unwrap();
        let r = Frame::from_columns([("key", Column::from_strings(["1"]))]).unwrap();
        let refused = join(&l, &r, &on(), &on(), JoinKind::Left)
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("holds numbers in the left table"),
            "{refused}"
        );
    }
}
