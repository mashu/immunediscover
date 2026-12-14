//! Quick answers about how far a read is from a subject.
//!
//! A full alignment ([`super::gotoh`]) is the expensive step of a search.
//! Most subjects can be judged without it: a subject that lies in the
//! read with at most one mismatch needs no alignment at all, and a subject
//! that cannot be turned into any part of the read with a given number of
//! changes cannot be the best match. The functions here answer these
//! questions in a small fraction of the time of an alignment.

use super::gotoh::is_same_base;

/// Number of positions at which `subject` and an equally long piece of
/// the read differ, or `None` if there are more than `limit`. Bases are
/// compared as in an alignment: ambiguous bases never match.
pub fn mismatches(subject: &[u8], read: &[u8], limit: usize) -> Option<usize> {
    debug_assert_eq!(subject.len(), read.len());
    let mut total = 0;
    for (a, b) in subject.chunks(32).zip(read.chunks(32)) {
        total += a
            .iter()
            .zip(b)
            .filter(|&(&x, &y)| !is_same_base(x, y))
            .count();
        if total > limit {
            return None;
        }
    }
    Some(total)
}

/// `share` of `length` as a whole number, rounded down. The share is
/// taken to nine decimal places first: 0.8 cannot be written exactly as a
/// binary number, and `1.0 - 0.8` is a little less than one in five,
/// which would make 19 of 100 bases.
pub fn share_of(share: f64, length: usize) -> usize {
    const PARTS: u128 = 1_000_000_000;
    let parts = (share.clamp(0.0, 1.0) * PARTS as f64).round() as u128;
    (parts * length as u128 / PARTS) as usize
}

/// Memory reused between calls of [`differences`].
#[derive(Debug, Default)]
pub struct Reach {
    now: Vec<i32>,
    next: Vec<i32>,
}

/// A diagonal that has not been reached.
const NOWHERE: i32 = i32::MIN / 2;

/// How a subject may reach beyond an end of the read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beyond {
    /// Most bases of the subject that may lie beyond the read.
    pub most: usize,
    /// Most differences per base of the subject that lies inside the
    /// read: with half of the subject beyond the read, half as many
    /// differences are allowed.
    pub per_base: f64,
    /// Differences allowed on top of that.
    pub extra: usize,
}

impl Beyond {
    /// Most differences with `inside` bases of the subject in the read.
    pub fn allowed(&self, inside: usize) -> usize {
        share_of(self.per_base, inside) + self.extra
    }
}

/// The least number of differences (mismatches, inserted and deleted
/// bases) with which the whole of `subject` can be aligned inside
/// `read`, starting on one of the diagonals `first..=last` (read position
/// minus subject position). `None` if more than `limit` are needed.
///
/// The method follows every diagonal as far as the two sequences agree
/// and counts how many differences it takes to get further (Landau and
/// Vishkin). Its cost grows with the number of differences, not with the
/// length of the sequences.
///
/// Bases are compared as written. The caller writes every base of the
/// read that is not A, C, G or T as a letter no subject holds, so that
/// such a base agrees with nothing, as in an alignment.
pub fn differences(
    subject: &[u8],
    read: &[u8],
    first: isize,
    last: isize,
    limit: usize,
    reach: &mut Reach,
) -> Option<usize> {
    count(subject, read, first, last, limit, None, reach)
}

/// As [`differences`], where up to `beyond.most` bases of the subject may
/// be left out where it reaches over the start or the end of the read,
/// and the differences must be few for the part that lies inside the
/// read (`beyond.allowed`).
///
/// The answer is never larger than the differences of an alignment that
/// keeps these limits, and `None` only if there is no such alignment. It
/// can be smaller: how much of the subject lies before the read is known
/// here only within the number of differences.
pub fn differences_reaching_beyond(
    subject: &[u8],
    read: &[u8],
    first: isize,
    last: isize,
    limit: usize,
    beyond: &Beyond,
    reach: &mut Reach,
) -> Option<usize> {
    count(subject, read, first, last, limit, Some(beyond), reach)
}

fn count(
    subject: &[u8],
    read: &[u8],
    first: isize,
    last: isize,
    limit: usize,
    beyond: Option<&Beyond>,
    reach: &mut Reach,
) -> Option<usize> {
    let m = subject.len() as i32;
    let n = read.len() as isize;
    if m == 0 || first > last {
        return None;
    }
    // How far subject and read agree from subject position `i` on
    // diagonal `d`.
    let slide = |mut i: i32, d: isize| -> i32 {
        let mut j = i as isize + d;
        while i < m && j < n && subject[i as usize] == read[j as usize] {
            i += 1;
            j += 1;
        }
        i
    };
    // At least one base of the subject lies inside the read.
    let hang = beyond.map_or(0, |b| b.most.min(subject.len() - 1)) as i32;
    // Done when the subject is used up, or when the read is and no more
    // of the subject is left than may lie beyond its end; with bases
    // beyond the read only if the differences are few enough for what
    // lies inside.
    let done = |i: i32, d: isize, edits: isize| {
        let whole = i == m;
        if !whole && !(i as isize + d == n && m - i <= hang) {
            return false;
        }
        let Some(beyond) = beyond else {
            return true;
        };
        // A way that ends on diagonal `d` with `edits` differences began
        // on a diagonal no higher than `d + edits`: so many bases of the
        // subject lie before the read, at least.
        let before = (-(d + edits).min(last)).max(0) as i32;
        let after = m - i;
        before + after <= hang && edits as usize <= beyond.allowed((i - before).max(0) as usize)
    };
    let limit = limit.min(subject.len() + read.len()) as isize;
    // Diagonals `first - limit ..= last + limit`, with one unreachable
    // neighbour on either side.
    let offset = first - limit - 1;
    let width = (last - first + 2 * limit + 3) as usize;
    reach.now.clear();
    reach.now.resize(width, NOWHERE);
    reach.next.clear();
    reach.next.resize(width, NOWHERE);
    let slot = |d: isize| (d - offset) as usize;

    for d in first.max(-(hang as isize))..=last.min(n) {
        // On a diagonal below 0 the first `-d` subject bases lie before
        // the start of the read.
        let i = slide((-d).max(0) as i32, d);
        if done(i, d, 0) {
            return Some(0);
        }
        reach.now[slot(d)] = i;
    }
    for edits in 1..=limit {
        for d in first - edits..=last + edits {
            let at = slot(d);
            let same = reach.now[at];
            let left = reach.now[at - 1];
            let right = reach.now[at + 1];
            let mut i = NOWHERE;
            // A mismatch: one base of each.
            if same >= 0 && (same as isize + d) < n {
                i = same + 1;
            }
            // A base only in the read: from the diagonal below.
            if left >= 0 && (left as isize + d - 1) < n {
                i = i.max(left);
            }
            // A base only in the subject: from the diagonal above.
            if right >= 0 {
                i = i.max(right + 1);
            }
            if i < 0 || i as isize + d < 0 {
                reach.next[at] = NOWHERE;
                continue;
            }
            let i = slide(i.min(m), d);
            if done(i, d, edits) {
                return Some(edits as usize);
            }
            reach.next[at] = i;
        }
        std::mem::swap(&mut reach.now, &mut reach.next);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::gotoh::{align, Band, Ends, Scoring, Workspace};

    struct Dice(u64);

    impl Dice {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, limit: usize) -> usize {
            (self.next() % limit as u64) as usize
        }

        fn sequence(&mut self, length: usize) -> Vec<u8> {
            (0..length).map(|_| b"ACGT"[self.below(4)]).collect()
        }
    }

    /// Fewest differences by the plain dynamic programme with the whole
    /// subject inside the read: the read is free at both ends.
    fn reference(subject: &[u8], read: &[u8]) -> usize {
        let n = read.len();
        let mut row: Vec<usize> = vec![0; n + 1];
        for (i, &a) in subject.iter().enumerate() {
            let mut next = vec![i + 1; n + 1];
            for (j, &b) in read.iter().enumerate() {
                next[j + 1] = (row[j] + usize::from(a != b))
                    .min(row[j + 1] + 1)
                    .min(next[j] + 1);
            }
            row = next;
        }
        *row.iter().min().unwrap()
    }

    /// Fewest differences of an alignment that keeps `beyond`, by the
    /// plain dynamic programme, once for every number of subject bases
    /// before the read. With `strict` false the limits are looser, as
    /// far as the count cannot tell: `beyond.most` bases may lie beyond
    /// either end, and the differences need not be few for the part
    /// inside the read.
    fn reference_beyond(
        subject: &[u8],
        read: &[u8],
        beyond: &Beyond,
        strict: bool,
    ) -> Option<usize> {
        let (m, n) = (subject.len(), read.len());
        let most = beyond.most.min(m - 1);
        let mut least: Option<usize> = None;
        let mut offer = |count: usize, inside: usize| {
            if (!strict || count <= beyond.allowed(inside)) && least.is_none_or(|held| count < held)
            {
                least = Some(count);
            }
        };
        for before in 0..=most {
            // Subject bases `before..` are laid on the read; with bases
            // before the read the alignment starts at its first base.
            let mut row: Vec<usize> = (0..=n).map(|j| if before == 0 { 0 } else { j }).collect();
            for (i, &base) in subject.iter().enumerate().skip(before) {
                let mut next = vec![i + 1 - before; n + 1];
                for j in 0..n {
                    next[j + 1] = (row[j] + usize::from(base != read[j]))
                        .min(row[j + 1] + 1)
                        .min(next[j] + 1);
                }
                row = next;
                // The read is used up and the rest of the subject lies
                // beyond it.
                let after = m - (i + 1);
                if after > 0 && after <= most && (!strict || before + after <= most) {
                    offer(row[n], i + 1 - before);
                }
            }
            offer(*row.iter().min().unwrap(), m - before);
        }
        least
    }

    #[test]
    fn mismatches_are_counted_up_to_the_limit() {
        assert_eq!(mismatches(b"GATTACA", b"GATTACA", 0), Some(0));
        assert_eq!(mismatches(b"GATTACA", b"GACTACA", 1), Some(1));
        assert_eq!(mismatches(b"GATTACA", b"GACTACC", 1), None);
        // An ambiguous base is a mismatch even against itself.
        assert_eq!(mismatches(b"GANTACA", b"GANTACA", 3), Some(1));
        let long = vec![b'A'; 100];
        let mut other = long.clone();
        other[99] = b'C';
        assert_eq!(mismatches(&long, &other, 1), Some(1));
    }

    #[test]
    fn differences_agree_with_the_plain_dynamic_programme() {
        let mut dice = Dice(0x0BAD_C0DE_1234_5678);
        let mut reach = Reach::default();
        for round in 0..400 {
            let length = 20 + dice.below(60);
            let subject = dice.sequence(length);
            let mut core = subject.clone();
            for _ in 0..dice.below(7) {
                let at = dice.below(core.len());
                match dice.below(3) {
                    0 => core[at] = b"ACGT"[dice.below(4)],
                    1 => core.insert(at, b"ACGT"[dice.below(4)]),
                    _ => {
                        core.remove(at);
                    }
                }
            }
            let before = dice.below(25);
            let mut read = dice.sequence(before);
            read.extend(core);
            let after = dice.below(25);
            read.extend(dice.sequence(after));
            // Some reads are cut at either end, inside the subject.
            if round % 3 == 0 {
                let cut = before + dice.below(12);
                read.drain(..cut.min(read.len() - 1));
            }
            if round % 4 == 0 {
                let keep = read.len() - dice.below(read.len().min(30));
                read.truncate(keep.max(1));
            }
            // Every start diagonal is allowed: the answer is the true one.
            let all = (-(subject.len() as isize), read.len() as isize);
            let expected = reference(&subject, &read);
            for limit in [0, 2, 5, 40] {
                let found = differences(&subject, &read, all.0, all.1, limit, &mut reach);
                let wanted = (expected <= limit).then_some(expected);
                assert_eq!(found, wanted, "round {round}, limit {limit}");
            }
            // With few start diagonals the answer can only be larger.
            let near = before as isize;
            let few = differences(&subject, &read, near - 2, near + 2, 40, &mut reach);
            assert!(few.is_none_or(|found| found >= expected));

            // With bases beyond the read the answer lies between the
            // fewest differences of the looser limits and those of the
            // limits themselves: no alignment that keeps them is missed.
            for most in [0, 3, 15] {
                for (per_base, extra) in [(1.0, 40), (0.1, 0), (0.2, 0), (0.1, 2), (0.34, 1)] {
                    let rule = Beyond {
                        most,
                        per_base,
                        extra,
                    };
                    let loose = reference_beyond(&subject, &read, &rule, false);
                    let kept = reference_beyond(&subject, &read, &rule, true);
                    for limit in [2, 5, 40] {
                        let found = differences_reaching_beyond(
                            &subject, &read, all.0, all.1, limit, &rule, &mut reach,
                        );
                        let context = format!(
                            "round {round}, limit {limit}, most {most}, {per_base} + {extra}"
                        );
                        match found {
                            None => assert!(kept.is_none_or(|kept| kept > limit), "{context}"),
                            Some(found) => {
                                assert!(found <= limit, "{context}");
                                assert!(loose.is_some_and(|loose| loose <= found), "{context}");
                                assert!(kept.is_none_or(|kept| found <= kept), "{context}");
                            }
                        }
                    }
                }
                // Nothing beyond the read: the count of the whole subject.
                if most == 0 {
                    let rule = Beyond {
                        most,
                        per_base: 1.0,
                        extra: 0,
                    };
                    let found = differences_reaching_beyond(
                        &subject, &read, all.0, all.1, 40, &rule, &mut reach,
                    );
                    assert_eq!(found, (expected <= 40).then_some(expected), "round {round}");
                }
            }
        }
    }

    #[test]
    fn a_subject_mostly_beyond_the_read_may_differ_little() {
        let mut dice = Dice(0x1357_9BDF_0246_8ACE);
        let mut reach = Reach::default();
        let subject = dice.sequence(200);
        // The read ends 40 bases into the subject, and 12 of those 40
        // bases are different.
        let mut read = dice.sequence(60);
        let mut part = subject[..40].to_vec();
        for at in (2..40).step_by(3).take(12) {
            part[at] = if part[at] == b'A' { b'C' } else { b'A' };
        }
        read.extend_from_slice(&part);
        let all = (-200, 100);
        let whole = share_of(0.3, 200);
        assert_eq!(whole, 60);
        // By the length of the subject 60 differences would do; for the
        // 40 bases inside the read 12 are allowed and 12 are needed.
        let rule = |per_base: f64| Beyond {
            most: 180,
            per_base,
            extra: 0,
        };
        let count = |rule: &Beyond, reach: &mut Reach| {
            differences_reaching_beyond(&subject, &read, all.0, all.1, whole, rule, reach)
        };
        assert_eq!(count(&rule(0.3), &mut reach), Some(12));
        assert_eq!(count(&rule(0.25), &mut reach), None);
        // Differences allowed on top, as for the first subject of a group.
        let lenient = Beyond {
            extra: 2,
            ..rule(0.25)
        };
        assert_eq!(count(&lenient, &mut reach), Some(12));
    }

    #[test]
    fn shares_are_not_cut_short_by_rounding() {
        // (1 - 0.9) * 20 is 1.9999999999999996 to the computer.
        assert_eq!(share_of(1.0 - 0.9, 20), 2);
        assert_eq!(share_of(1.0 - 0.9, 300), 30);
        assert_eq!(share_of(1.0 - 0.9, 19), 1);
        assert_eq!(share_of(1.0 - 0.7, 10), 3);
        assert_eq!(share_of(0.5, 31), 15);
        assert_eq!(share_of(0.0, 31), 0);
        assert_eq!(share_of(1.0, 31), 31);
        assert_eq!(share_of(1.0 - 0.8, 100), 20);
        assert_eq!(share_of(1.0 - 0.79, 100), 21);
        assert_eq!(share_of(1.0 - 0.8, 99), 19);
        assert_eq!(share_of(1.0 - 0.8, 296), 59);
        assert_eq!(share_of(1.0 - 0.999, 100), 0);
        assert_eq!(share_of(1.0 - 0.999, 1000), 1);
        // Whatever the share, nothing is lost to the way numbers are held.
        for hundredths in 0..=100usize {
            for length in [1usize, 7, 60, 100, 296, 300, 320, 1000] {
                let identity = hundredths as f64 / 100.0;
                let expected = (100 - hundredths) * length / 100;
                assert_eq!(share_of(1.0 - identity, length), expected);
            }
        }
    }

    #[test]
    fn no_alignment_has_fewer_differences() {
        let mut dice = Dice(0x7777_1111_3333_9999);
        let mut reach = Reach::default();
        let mut workspace = Workspace::default();
        let scoring = Scoring::default();
        for _ in 0..200 {
            let subject = dice.sequence(60);
            let mut core = subject.clone();
            for _ in 0..dice.below(5) {
                let at = dice.below(core.len());
                core[at] = b"ACGT"[dice.below(4)];
            }
            if dice.below(2) == 0 {
                core.remove(30);
            }
            let mut read = dice.sequence(20);
            read.extend(core);
            read.extend(dice.sequence(20));
            let band = Band {
                diagonal: 20,
                half_width: 6,
            };
            let ends = Ends::SubjectInsideRead;
            let path = align(&subject, &read, &scoring, band, ends, &mut workspace).unwrap();
            let least = differences(&subject, &read, 14, 26, 60, &mut reach).unwrap();
            assert!(least <= path.differences());
        }
    }
}
