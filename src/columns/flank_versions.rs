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
//! A base that was not read (an `N`, or any letter that is no base)
//! speaks for no surrounding of its own either. A version that holds
//! such letters and agrees, wherever it was read, with a version of
//! bases alone is counted with that version, however many its reads
//! are: a cycle that failed puts the same `N` into a third of the reads
//! of a run, and they are no second surrounding ([`Relation::Unread`]).
//!
//! [`satellites`] is the procedure itself. `discover alleles
//! --absorb-errors` uses it with a wider rule, for reads that differ in
//! the sequence too.

use crate::distance::agree;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::seq::dna::is_base;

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
    /// Versions one base from another that were counted with it.
    pub versions: usize,
    /// Their reads.
    pub reads: i64,
    /// Versions with bases that were not read that were counted with
    /// the version they agree with.
    pub unread_versions: usize,
    /// Their reads.
    pub unread_reads: i64,
}

impl Counted {
    /// Whether any version was counted with another.
    pub fn any(&self) -> bool {
        self.versions + self.unread_versions > 0
    }
}

/// What a second version of the bases next to a sequence is to a first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relation {
    /// The two have nothing to do with each other.
    Apart,
    /// One base is another.
    OneBase,
    /// The second was not read at some bases (a letter that is no base
    /// stands there) and agrees with the first, which holds bases alone,
    /// at every base it was read at.
    Unread,
}

/// Count every version of the neighbouring bases with the version its
/// reads come from (see the module), in two steps: a version that was
/// not read at some bases with the most abundant version of bases alone
/// that it agrees with, whatever its share; then a version one base away
/// from a more abundant one with that, when it is a single read or at
/// most [`MAX_SHARE`] of it. The reads are added to `full_count` there,
/// and the row of the version is removed.
///
/// `same_sequence` are the columns that say whose versions the rows are
/// (the donor's well and the sequence); `texts` orders versions with the
/// same reads; `relation(first, second)` says what the row `second` is
/// to the row `first` of the same sequence.
///
/// Ratios that rest on `full_count` are worked out by the caller, after
/// this.
pub fn count_with_their_version(
    frame: &mut Frame,
    same_sequence: &[&str],
    texts: &[String],
    relation: impl Fn(usize, usize) -> Relation,
) -> Result<Counted> {
    let reads: Vec<i64> = frame
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();
    let recounted = recount(
        &reads,
        frame.group_by(same_sequence)?.iter(),
        texts,
        relation,
    );
    if recounted.counted.any() {
        frame.set_column("full_count", Column::from_ints(recounted.full_count))?;
        *frame = frame.filter(&recounted.keep);
    }
    Ok(recounted.counted)
}

/// What [`recount`] leaves of the versions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Recounted {
    /// The reads of every version, with those it took in.
    pub full_count: Vec<i64>,
    /// Whether a version stays: `false` for one counted with another.
    pub keep: Vec<bool>,
    pub counted: Counted,
}

/// The rule of [`count_with_their_version`] on rows of any kind: `reads`
/// are their `full_count`, `groups` the rows that are versions of one
/// sequence in one well, `texts` and `relation` as there.
pub fn recount<'g>(
    reads: &[i64],
    groups: impl IntoIterator<Item = &'g [usize]>,
    texts: &[String],
    relation: impl Fn(usize, usize) -> Relation,
) -> Recounted {
    let mut full_count = reads.to_vec();
    let mut keep = vec![true; reads.len()];
    let mut counted = Counted::default();
    for rows in groups {
        if rows.len() < 2 {
            continue;
        }
        // The most abundant first; of versions with the same reads, in
        // the order of their bases.
        let mut order: Vec<usize> = rows.to_vec();
        order.sort_by(|&a, &b| reads[b].cmp(&reads[a]).then(texts[a].cmp(&texts[b])));
        // A version of bases alone takes in the versions that were not
        // read at some bases; it is never taken in here itself.
        for &unread in &order {
            let whole = order
                .iter()
                .find(|&&whole| whole != unread && relation(whole, unread) == Relation::Unread);
            if let Some(&whole) = whole {
                full_count[whole] += reads[unread];
                keep[unread] = false;
                counted.unread_versions += 1;
                counted.unread_reads += reads[unread];
            }
        }
        // What is left, with the reads it has now.
        let left: Vec<usize> = rows.iter().copied().filter(|&row| keep[row]).collect();
        let of_rows: Vec<i64> = left.iter().map(|&row| full_count[row]).collect();
        let texts_of: Vec<&str> = left.iter().map(|&row| texts[row].as_str()).collect();
        let fates = satellites(&of_rows, &texts_of, MAX_SHARE, |large, small| {
            if relation(left[large], left[small]) == Relation::OneBase {
                Judged::Taken(())
            } else {
                Judged::Apart
            }
        });
        for (small, fate) in fates.into_iter().enumerate() {
            if let Fate::Taken(large, ()) = fate {
                full_count[left[large]] += of_rows[small];
                keep[left[small]] = false;
                counted.versions += 1;
                counted.reads += of_rows[small];
            }
        }
    }
    Recounted {
        full_count,
        keep,
        counted,
    }
}

/// What the version `second` of the bases next to a sequence is to the
/// version `first`, each given by its parts (the columns of a table).
/// Every part must be as long as its counterpart: a part that the read
/// does not reach is shorter, and makes a version that is no misreading
/// of the other.
///
/// The two are compared base by base ([`agree`]). A base that was not
/// read agrees with none and differs from none: it makes the second an
/// unread version of a first that was read at every base and has the
/// bases of the second wherever that was read; and it is never the one
/// base that was read differently.
pub fn relation_of(first: &[&str], second: &[&str]) -> Relation {
    if first.len() != second.len() || first.iter().zip(second).any(|(x, y)| x.len() != y.len()) {
        return Relation::Apart;
    }
    // Places where the two are not the same base; of these, the places
    // where both hold a base; and whether the second holds a letter that
    // is no base while the first holds bases alone.
    let (mut apart, mut read_differently) = (0usize, 0usize);
    let (mut unread, mut whole) = (false, true);
    for (x, y) in first.iter().zip(second) {
        for (p, q) in x.bytes().zip(y.bytes()) {
            whole &= is_base(p);
            unread |= !is_base(q);
            if !agree(p, q) {
                apart += 1;
                read_differently += usize::from(is_base(p) && is_base(q));
            }
        }
    }
    if unread && whole && read_differently == 0 {
        Relation::Unread
    } else if apart == 1 && read_differently == 1 {
        Relation::OneBase
    } else {
        Relation::Apart
    }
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
        let of = |a: [&str; 2], b: [&str; 2]| relation_of(&a, &b);
        let one = Relation::OneBase;
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGA", "CACAGTG"]), one);
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CACTGTG"]), one);
        // The same, two bases, or a part the read does not reach.
        let apart = Relation::Apart;
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CACAGTG"]), apart);
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGA", "CACTGTG"]), apart);
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CACAGT"]), apart);
        assert_eq!(relation_of(&["ACGT", "CACAGTG"], &["ACGT"]), apart);
    }

    #[test]
    fn a_version_that_was_not_read_at_a_base_agrees_with_the_version_it_fits() {
        let of = |a: [&str; 2], b: [&str; 2]| relation_of(&a, &b);
        let unread = Relation::Unread;
        // One base or several that were not read, in any part.
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CACNGTG"]), unread);
        assert_eq!(of(["ACGT", "CACAGTG"], ["NCGT", "CACNGNG"]), unread);
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CAC-GTG"]), unread);
        // It fits two versions that differ where it was not read.
        assert_eq!(of(["ACGT", "CACTGTG"], ["ACGT", "CACNGTG"]), unread);
        // A base that was read differently: one base apart when that is
        // all, and nothing to do with each other otherwise.
        assert_eq!(
            of(["ACGT", "CACAGTG"], ["ACGA", "CACNGTG"]),
            Relation::Apart
        );
        // The first must hold bases alone. A base against one that was
        // not read is no base read differently, and two versions that
        // were not read at a base say nothing of each other: not when
        // they are the same letters, and not when one base beside the
        // unread one differs.
        assert_eq!(
            of(["ACGT", "CACNGTG"], ["ACGT", "CACAGTG"]),
            Relation::Apart
        );
        assert_eq!(
            of(["ACGT", "CACNGTG"], ["ACGT", "CACNGTG"]),
            Relation::Apart
        );
        assert_eq!(
            of(["ACGT", "CACNGTG"], ["ACGA", "CACNGTG"]),
            Relation::Apart
        );
        assert_eq!(
            of(["ACNT", "CACAGTG"], ["ACGT", "CACNGTG"]),
            Relation::Apart
        );
        // Another length is another matter.
        assert_eq!(of(["ACGT", "CACAGTG"], ["ACGT", "CACNGT"]), Relation::Apart);
    }

    /// Versions of one sequence in two donors: flanks and reads.
    fn versions(rows: &[(&str, &str, i64)]) -> (Frame, Vec<String>) {
        let frame = Frame::from_columns([
            ("donor", Column::from_strings(rows.iter().map(|r| r.0))),
            ("flank", Column::from_strings(rows.iter().map(|r| r.1))),
            ("full_count", Column::from_ints(rows.iter().map(|r| r.2))),
        ])
        .unwrap();
        (frame, rows.iter().map(|r| r.1.to_string()).collect())
    }

    fn counted(rows: &[(&str, &str, i64)]) -> (Vec<(String, String, i64)>, Counted) {
        let (mut frame, texts) = versions(rows);
        let flanks = texts.clone();
        let done = count_with_their_version(&mut frame, &["donor"], &texts, |a, b| {
            relation_of(&[flanks[a].as_str()], &[flanks[b].as_str()])
        })
        .unwrap();
        let text = |name: &str| -> Vec<String> {
            let column = frame.strs(name).unwrap();
            column.iter().map(|c| c.clone().unwrap()).collect()
        };
        let reads = frame.ints("full_count").unwrap();
        let rows = text("donor")
            .into_iter()
            .zip(text("flank"))
            .zip(reads)
            .map(|((donor, flank), reads)| (donor, flank, reads.unwrap()))
            .collect();
        (rows, done)
    }

    fn row(donor: &str, flank: &str, reads: i64) -> (String, String, i64) {
        (donor.to_string(), flank.to_string(), reads)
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
                reads: 3,
                ..Counted::default()
            }
        );
    }

    /// A cycle that failed: the same base was not read in a third of
    /// the reads. (They stood as a version of their own, with an `N` in
    /// it, and the surrounding of the sequence had a third fewer reads.)
    #[test]
    fn reads_with_a_base_that_was_not_read_are_counted_with_the_version_they_fit() {
        let (rows, done) = counted(&[("D1", "ACGTACGT", 28), ("D1", "ACGNACGT", 12)]);
        assert_eq!(rows, [row("D1", "ACGTACGT", 40)]);
        assert_eq!(
            done,
            Counted {
                unread_versions: 1,
                unread_reads: 12,
                ..Counted::default()
            }
        );
        // More reads than the version they fit, and several such
        // versions: bases that were not read are no surrounding.
        let (rows, _) = counted(&[
            ("D1", "ACGTACGT", 5),
            ("D1", "ACGNACGT", 30),
            ("D1", "NCGTACGN", 2),
        ]);
        assert_eq!(rows, [row("D1", "ACGTACGT", 37)]);
        // Of two versions it fits, the one with more reads takes it; a
        // version it does not fit, or one of another donor, does not.
        let (rows, _) = counted(&[
            ("D1", "ACGTACGT", 20),
            ("D1", "ACGAACGT", 30),
            ("D1", "ACGNACGT", 10),
            ("D1", "TTTTACGT", 50),
            ("D2", "ACGNACGT", 10),
        ]);
        assert_eq!(
            rows,
            [
                row("D1", "ACGTACGT", 20),
                row("D1", "ACGAACGT", 40),
                row("D1", "TTTTACGT", 50),
                row("D2", "ACGNACGT", 10),
            ]
        );
        // Then the single reads one base away are counted, against the
        // reads a version has by now: 1 of 100 is the share allowed.
        let (rows, done) = counted(&[
            ("D1", "ACGTACGT", 60),
            ("D1", "ACGNACGT", 140),
            ("D1", "ACGTACGA", 2),
        ]);
        assert_eq!(rows, [row("D1", "ACGTACGT", 202)]);
        assert_eq!(
            done,
            Counted {
                versions: 1,
                reads: 2,
                unread_versions: 1,
                unread_reads: 140,
            }
        );
        // A version that fits none of bases alone stays as it is.
        let (rows, done) = counted(&[("D1", "ACGNACGT", 9), ("D1", "ACGNACGA", 4)]);
        assert_eq!(rows.len(), 2);
        assert!(!done.any());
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
                reads: 1,
                ..Counted::default()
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
