//! The versions of the bases next to a sequence, and the reads that a
//! sequencing error put into a version of their own.
//!
//! The reads that show a sequence are sorted by what stands next to it:
//! every version of the neighbouring bases is a row, and `full_count` is
//! the number of its reads. `--min-full-count` asks that one version has
//! reads enough, so that a sequence is reported with a surrounding that
//! its reads agree on.
//!
//! Reads agree on a surrounding also when one of them was read wrongly
//! in it. Such a read would stand as a version of its own, with one
//! read, and the sequence would lose it at this threshold: with flanks
//! of 40 bases and one wrong base in a hundred, a third of the reads of
//! a sequence. A sequence with reads enough would not be reported, for
//! no other reason than errors beside it.
//!
//! So a version that is one base away from a more abundant version of
//! the same sequence in the same donor, and that is a single read or at
//! most a small share of that version ([`MAX_SHARE`]), is counted with
//! it ([`count_with_their_version`]). A second true surrounding of the
//! sequence has many times that share and stays a version of its own.
//! Nothing but `full_count` changes by this: the reads of a sequence
//! (`count`) are the same reads before and after.
//!
//! [`satellites`] is the procedure itself. `discover alleles
//! --absorb-errors` uses it with a wider rule, for reads that differ in
//! the sequence too.

use crate::error::Result;
use crate::frame::{Column, Frame};

/// The largest version that is counted with another, as a share of the
/// version it goes to. A single read always is.
pub const MAX_SHARE: f64 = 0.01;

/// The one difference between a sequence and a read one edit away.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Difference {
    /// Position in the sequence, from 1. An inserted base stands before
    /// this position.
    pub position: usize,
    /// `A>G` for a substitution, `-A` for a base the read lacks, `+A`
    /// for a base the read has in addition.
    pub change: String,
}

/// The difference between `centre` and `other` if they are exactly one
/// substitution, insertion or deletion apart.
pub fn one_difference(centre: &[u8], other: &[u8]) -> Option<Difference> {
    let first = centre.iter().zip(other).position(|(a, b)| a != b);
    let base = |b: u8| (b as char).to_ascii_uppercase();
    match (centre.len() as i64 - other.len() as i64, first) {
        (0, Some(at)) => (centre[at + 1..] == other[at + 1..]).then(|| Difference {
            position: at + 1,
            change: format!("{}>{}", base(centre[at]), base(other[at])),
        }),
        // The read lacks a base.
        (1, at) => {
            let at = at.unwrap_or(other.len());
            (centre[at + 1..] == other[at..]).then(|| Difference {
                position: at + 1,
                change: format!("-{}", base(centre[at])),
            })
        }
        // The read has a base in addition.
        (-1, at) => {
            let at = at.unwrap_or(centre.len());
            (centre[at..] == other[at + 1..]).then(|| Difference {
                position: at + 1,
                change: format!("+{}", base(other[at])),
            })
        }
        _ => None,
    }
}

/// What a more abundant group is to a smaller one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Judged<T> {
    /// More than one difference apart: the two have nothing to do with
    /// each other.
    Apart,
    /// One difference apart, but the smaller group stands for something
    /// itself and is not counted with this one.
    Spared,
    /// One difference apart: the reads of the smaller group are reads of
    /// this one, read wrongly in this way.
    Taken(T),
}

/// What becomes of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Fate<T> {
    /// It stays as it is.
    Stays,
    /// It would have been counted with another group, but stands for
    /// something itself.
    Spared,
    /// Its reads are counted with this group, from which it differs so.
    Taken(usize, T),
}

/// For groups of reads that belong together (the versions of one
/// sequence in a donor, or the sequences of one gene in a donor): which
/// more abundant group every group is counted with.
///
/// A group is given to a more abundant one that `judge(large, small)`
/// takes it for, when it is a single read or at most `max_share` of the
/// reads of that group. Of several groups to go to, the most abundant
/// takes it. A group that was taken in takes in no others, so nothing
/// more than one difference away is ever counted with a group.
///
/// Groups with the same reads are gone through in the order of `texts`,
/// so that the outcome does not depend on the order of the groups.
pub fn satellites<T>(
    reads: &[i64],
    texts: &[&str],
    max_share: f64,
    mut judge: impl FnMut(usize, usize) -> Judged<T>,
) -> Vec<Fate<T>> {
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by(|&a, &b| reads[b].cmp(&reads[a]).then(texts[a].cmp(texts[b])));
    let mut fates: Vec<Fate<T>> = (0..reads.len()).map(|_| Fate::Stays).collect();
    for (rank, &small) in order.iter().enumerate() {
        for &large in &order[..rank] {
            if reads[large] <= reads[small] {
                break;
            }
            // A hair more, so that a share that is met exactly counts as met.
            let allowed = (max_share * reads[large] as f64 + 1e-9).max(1.0);
            if reads[small] as f64 > allowed {
                // Every group further down has fewer reads still.
                break;
            }
            if matches!(fates[large], Fate::Taken(..)) {
                continue;
            }
            match judge(large, small) {
                Judged::Apart => {}
                // A smaller group may still take it.
                Judged::Spared => fates[small] = Fate::Spared,
                Judged::Taken(how) => {
                    fates[small] = Fate::Taken(large, how);
                    break;
                }
            }
        }
    }
    fates
}

/// What [`count_with_their_version`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Counted {
    /// Versions that were counted with another.
    pub versions: usize,
    /// Their reads.
    pub reads: i64,
}

/// Count every version of the neighbouring bases that is one base away
/// from a more abundant version of the same sequence with that version
/// (see the module): its reads are added to `full_count` there, and its
/// row is removed.
///
/// `same_sequence` are the columns that say whose versions the rows are
/// (the donor's well and the sequence); `texts` orders versions with the
/// same reads; `one_apart(large, small)` says whether two rows of one
/// sequence differ in one base next to it.
///
/// Ratios that rest on `full_count` are worked out by the caller, after
/// this.
pub fn count_with_their_version(
    frame: &mut Frame,
    same_sequence: &[&str],
    texts: &[String],
    one_apart: impl Fn(usize, usize) -> bool,
) -> Result<Counted> {
    let reads: Vec<i64> = frame
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let mut full_count = reads.clone();
    let mut keep = vec![true; reads.len()];
    let mut counted = Counted::default();
    for rows in frame.group_by(same_sequence)?.iter() {
        if rows.len() < 2 {
            continue;
        }
        let of_rows: Vec<i64> = rows.iter().map(|&row| reads[row]).collect();
        let texts_of: Vec<&str> = rows.iter().map(|&row| texts[row].as_str()).collect();
        let fates = satellites(&of_rows, &texts_of, MAX_SHARE, |large, small| {
            if one_apart(rows[large], rows[small]) {
                Judged::Taken(())
            } else {
                Judged::Apart
            }
        });
        for (small, fate) in fates.into_iter().enumerate() {
            if let Fate::Taken(large, ()) = fate {
                full_count[rows[large]] += reads[rows[small]];
                keep[rows[small]] = false;
                counted.versions += 1;
                counted.reads += reads[rows[small]];
            }
        }
    }
    if counted.versions > 0 {
        frame.set_column("full_count", Column::from_ints(full_count))?;
        *frame = frame.filter(&keep);
    }
    Ok(counted)
}

/// Whether two versions of the bases next to a sequence, each given by
/// its parts (the columns of a table), differ in exactly one base: every
/// part as long as its counterpart, and one base in all of them another.
/// A part that the read does not reach is shorter, and makes a version
/// that is no misreading of the other.
pub fn one_base_apart(a: &[&str], b: &[&str]) -> bool {
    if a.len() != b.len() || a.iter().zip(b).any(|(x, y)| x.len() != y.len()) {
        return false;
    }
    let mut different = 0;
    for (x, y) in a.iter().zip(b) {
        different += x.bytes().zip(y.bytes()).filter(|(p, q)| p != q).count();
        if different > 1 {
            return false;
        }
    }
    different == 1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn difference(centre: &str, other: &str) -> Option<(usize, String)> {
        one_difference(centre.as_bytes(), other.as_bytes()).map(|d| (d.position, d.change))
    }

    #[test]
    fn one_difference_is_named_with_its_place() {
        assert_eq!(difference("GATTACA", "GATCACA"), Some((4, "T>C".into())));
        assert_eq!(difference("GATTACA", "GATTACT"), Some((7, "A>T".into())));
        // A base the read lacks, a base it has in addition; also at the end.
        assert_eq!(difference("GATTACA", "GATACA"), Some((4, "-T".into())));
        assert_eq!(difference("GATTACA", "GATTAC"), Some((7, "-A".into())));
        assert_eq!(difference("GATTACA", "GATTGACA"), Some((5, "+G".into())));
        assert_eq!(difference("GATTACA", "GATTACAC"), Some((8, "+C".into())));
        // The same, two differences, or lengths two apart: none.
        assert_eq!(difference("GATTACA", "GATTACA"), None);
        assert_eq!(difference("GATTACA", "GACTACT"), None);
        assert_eq!(difference("GATTACA", "GTTACT"), None);
        assert_eq!(difference("GATTACA", "GATTA"), None);
    }

    #[test]
    fn versions_differ_in_one_base_of_parts_that_are_equally_long() {
        assert!(one_base_apart(&["ACGT", "CACAGTG"], &["ACGA", "CACAGTG"]));
        assert!(one_base_apart(&["ACGT", "CACAGTG"], &["ACGT", "CACTGTG"]));
        // The same, two bases, or a part the read does not reach.
        assert!(!one_base_apart(&["ACGT", "CACAGTG"], &["ACGT", "CACAGTG"]));
        assert!(!one_base_apart(&["ACGT", "CACAGTG"], &["ACGA", "CACTGTG"]));
        assert!(!one_base_apart(&["ACGT", "CACAGTG"], &["ACGT", "CACAGT"]));
        assert!(!one_base_apart(&["ACGT", "CACAGTG"], &["ACGT"]));
    }

    /// Versions of one sequence in two donors: flanks and reads.
    fn versions(rows: &[(&str, &str, i64)]) -> (Frame, Vec<String>) {
        let frame = Frame::from_columns([
            ("case", Column::from_strings(rows.iter().map(|r| r.0))),
            ("flank", Column::from_strings(rows.iter().map(|r| r.1))),
            ("full_count", Column::from_ints(rows.iter().map(|r| r.2))),
        ])
        .unwrap();
        (frame, rows.iter().map(|r| r.1.to_string()).collect())
    }

    fn counted(rows: &[(&str, &str, i64)]) -> (Vec<(String, String, i64)>, Counted) {
        let (mut frame, texts) = versions(rows);
        let flanks = texts.clone();
        let done = count_with_their_version(&mut frame, &["case"], &texts, |a, b| {
            one_base_apart(&[flanks[a].as_str()], &[flanks[b].as_str()])
        })
        .unwrap();
        let text = |name: &str| -> Vec<String> {
            let column = frame.strs(name).unwrap();
            column.iter().map(|c| c.clone().unwrap()).collect()
        };
        let reads = frame.ints("full_count").unwrap();
        let rows = text("case")
            .into_iter()
            .zip(text("flank"))
            .zip(reads)
            .map(|((case, flank), reads)| (case, flank, reads.unwrap()))
            .collect();
        (rows, done)
    }

    fn row(case: &str, flank: &str, reads: i64) -> (String, String, i64) {
        (case.to_string(), flank.to_string(), reads)
    }

    #[test]
    fn single_reads_one_base_from_a_version_are_counted_with_it() {
        // Four reads agree; three more have one wrong base each, at
        // three places. Seven reads show the sequence in this surrounding.
        let (rows, done) = counted(&[
            ("D1", "ACGTACGT", 4),
            ("D1", "ACGTACGA", 1),
            ("D1", "TCGTACGT", 1),
            ("D1", "ACGAACGT", 1),
        ]);
        assert_eq!(rows, [row("D1", "ACGTACGT", 7)]);
        assert_eq!(
            done,
            Counted {
                versions: 3,
                reads: 3
            }
        );
    }

    #[test]
    fn a_second_surrounding_stays_a_version_of_its_own() {
        // Two reads of ten are no misreading, and two bases away is no
        // single error. Another donor is another matter altogether.
        let (rows, done) = counted(&[
            ("D1", "ACGTACGT", 10),
            ("D1", "ACGTACGA", 2),
            ("D1", "TCGTACGA", 1),
            ("D2", "ACGTACGA", 1),
        ]);
        assert_eq!(
            rows,
            [
                row("D1", "ACGTACGT", 10),
                row("D1", "ACGTACGA", 3),
                row("D2", "ACGTACGA", 1),
            ]
        );
        assert_eq!(
            done,
            Counted {
                versions: 1,
                reads: 1
            }
        );
        // Among many reads a small share is counted too: 3 of 400.
        let (rows, _) = counted(&[("D1", "ACGTACGT", 400), ("D1", "ACGTACGA", 3)]);
        assert_eq!(rows, [row("D1", "ACGTACGT", 403)]);
        let (rows, _) = counted(&[("D1", "ACGTACGT", 400), ("D1", "ACGTACGA", 5)]);
        assert_eq!(rows.len(), 2);
    }

    #[test]
    fn what_is_counted_does_not_depend_on_the_order_of_the_rows() {
        // Two versions with two reads each, and single reads one base
        // from the one, the other, or both.
        let rows = [
            ("D1", "ACGTACGT", 2),
            ("D1", "ACGTACGA", 2),
            ("D1", "ACGTACGC", 1),
            ("D1", "TCGTACGT", 1),
            ("D1", "TCGTACGA", 1),
        ];
        let (expected, _) = counted(&rows);
        let total: i64 = expected.iter().map(|r| r.2).sum();
        assert_eq!(total, 7);
        for order in [[4, 3, 2, 1, 0], [2, 4, 0, 3, 1], [1, 0, 4, 2, 3]] {
            let shuffled: Vec<(&str, &str, i64)> = order.iter().map(|&i| rows[i]).collect();
            let (mut found, _) = counted(&shuffled);
            let mut wanted = expected.clone();
            found.sort();
            wanted.sort();
            assert_eq!(found, wanted, "{order:?}");
        }
    }
}
