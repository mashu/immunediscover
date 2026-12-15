//! What it costs at least to lay a subject on a read, without the layout.
//!
//! A full alignment ([`super::gotoh`]) is the expensive step of a search.
//! Which subject is nearest to a read is decided without it: the least
//! cost of every candidate is worked out here, exactly, in a small
//! fraction of the time of an alignment, and only the nearest subject is
//! aligned.
//!
//! A layout pairs the bases of the subject with bases of the read, from
//! one end of the subject to the other. A pair of different bases, a base
//! of the read without a partner and a base of the subject without a
//! partner are differences, and each costs the same. Where the read ends
//! inside the subject, the bases of the subject beyond it are left out,
//! and each costs less than a difference. A pair with a base that was
//! not read costs nothing ([`crate::distance::same_base`]). A layout
//! begins with a base of the subject: a base of the read is never left
//! without a partner before it.

use crate::distance::differ;

/// `share` of `length` as a whole number, rounded down. The share is
/// taken to nine decimal places first: 0.8 cannot be written exactly as a
/// binary number, and `1.0 - 0.8` is a little less than one in five,
/// which would make 19 of 100 bases.
pub fn share_of(share: f64, length: usize) -> usize {
    const PARTS: u128 = 1_000_000_000;
    let parts = (share.clamp(0.0, 1.0) * PARTS as f64).round() as u128;
    (parts * length as u128 / PARTS) as usize
}

/// What the parts of a layout cost.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Costs {
    /// A mismatch, an inserted or a deleted base (positive).
    pub difference: i64,
    /// A base of the subject beyond an end of the read (positive).
    pub beyond: i64,
}

impl Costs {
    /// Every difference costs one, for counting them.
    pub const DIFFERENCES: Costs = Costs {
        difference: 1,
        beyond: 1,
    };
}

/// The most a layout may cost to be looked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Most {
    /// Before its end: for its differences and for the bases of the
    /// subject before the start of the read.
    pub before_end: i64,
    /// In all: with the bases of the subject beyond the end of the read.
    pub in_all: i64,
}

impl Most {
    /// One limit for the whole cost.
    pub fn in_all(most: i64) -> Most {
        Most {
            before_end: most,
            in_all: most,
        }
    }
}

/// The layout that costs least, as far as it is known without aligning.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Least {
    /// Its cost.
    pub cost: i64,
    /// The diagonal (read position minus subject position) on which it
    /// ends. Of several layouts with the least cost, the one that ends on
    /// the lowest diagonal is meant: the one whose end comes first in the
    /// read, and with the subject's end inside the read rather than
    /// beyond it.
    pub diagonal: isize,
    /// Bases of the subject it leaves beyond the end of the read.
    pub beyond_end: usize,
    /// The highest diagonal on which a layout of that cost ends.
    pub last_diagonal: isize,
}

/// A diagonal that has not been reached.
const NOWHERE: isize = isize::MIN / 2;

/// How far the layouts of one cost have got: for every diagonal the
/// number of subject bases that are laid.
#[derive(Debug)]
struct Level {
    /// The cost this level belongs to; negative if it holds nothing.
    cost: i64,
    /// The diagonals `lowest..=highest` are held.
    lowest: isize,
    furthest: Vec<isize>,
}

impl Default for Level {
    fn default() -> Self {
        Level {
            cost: -1,
            lowest: 0,
            furthest: Vec::new(),
        }
    }
}

impl Level {
    fn at(&self, diagonal: isize) -> isize {
        let slot = diagonal - self.lowest;
        if slot < 0 {
            return NOWHERE;
        }
        self.furthest.get(slot as usize).copied().unwrap_or(NOWHERE)
    }

    fn highest(&self) -> isize {
        self.lowest + self.furthest.len() as isize - 1
    }
}

/// Memory reused between calls of [`least_cost`].
#[derive(Debug, Default)]
pub struct Reach {
    levels: Vec<Level>,
    /// For every diagonal, how far a cheaper layout has got.
    cheaper: Vec<isize>,
}

fn greatest_common_divisor(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// The least cost of a layout of `subject` on `read` that starts on one
/// of the diagonals `starts.0..=starts.1` (read position minus subject
/// position; a subject that starts `s` bases before the read starts on
/// diagonal `-s`). `None` if every such layout costs more than `most`
/// allows, before its end or in all.
///
/// With `overhang` the read may start or end inside the subject, and the
/// bases of the subject beyond it cost `costs.beyond` each; at least one
/// base of the subject lies inside the read. Without it the whole
/// subject is laid inside the read.
///
/// The method follows every diagonal as far as the two sequences agree
/// and notes, cost by cost, how far the layouts of that cost have got
/// (Landau and Vishkin; Marco-Sola and others for costs that are not all
/// equal). A layout that has got further on a diagonal at the same cost
/// or a lower one can do whatever one behind it can, so the furthest
/// point per diagonal is all that is kept. The costs are taken without
/// what the bases of the subject before the read cost, so that a layout
/// with few differences is found early wherever it starts. The work
/// grows with the differences of the answer, not with the lengths of the
/// sequences.
pub fn least_cost(
    subject: &[u8],
    read: &[u8],
    starts: (isize, isize),
    costs: Costs,
    overhang: bool,
    most: Most,
    reach: &mut Reach,
) -> Option<Least> {
    let (m, n) = (subject.len() as isize, read.len() as isize);
    if m == 0 || most.in_all < 0 || most.before_end < 0 {
        return None;
    }
    if costs.difference <= 0 || costs.beyond <= 0 {
        return None;
    }
    // Costs are counted in the largest unit that divides both: fewer
    // levels lie between two that are reached.
    let unit = greatest_common_divisor(costs.difference, costs.beyond);
    let (difference, beyond) = (costs.difference / unit, costs.beyond / unit);
    // No layout costs more than every base of both sequences as a
    // difference and the subject beyond the read on top.
    let dearest =
        (difference.saturating_mul((m + n) as i64)).saturating_add(beyond.saturating_mul(m as i64));
    let most_before_end = (most.before_end / unit).min(dearest);
    let most = (most.in_all / unit).min(dearest);
    // Subject bases that have no room inside the read on diagonal `k`:
    // they are deleted, or left beyond the read where that is allowed.
    let no_room = if overhang {
        beyond.min(difference)
    } else {
        difference
    };

    let first = starts.0.max(if overhang { 1 - m } else { 0 });
    let last = starts.1.min(n);
    if first > last {
        return None;
    }
    let slide = |mut i: isize, k: isize| -> isize {
        while i < m && i + k < n && !differ(subject[i as usize], read[(i + k) as usize]) {
            i += 1;
        }
        i
    };

    // How far a layout of a lower cost has got on every diagonal, from
    // `-m` (the subject wholly before the read) to `n`. A layout that
    // gets no further than a cheaper one on the same diagonal can do
    // nothing that one cannot do for less: it is dropped.
    reach.cheaper.clear();
    reach.cheaper.resize((m + n + 1) as usize, NOWHERE);

    // The layouts are taken in the order of what they cost besides the
    // bases of the subject before the read: a subject that starts `s`
    // bases before the read pays for them at its start, on diagonal
    // `-s`, and from there it is counted from nothing, like one that
    // starts inside the read. A layout with few differences is so found
    // early wherever it starts, and the count ends where no layout left
    // can cost less than one that was found. A base in a gap moves a
    // layout to the next diagonal, and there a base more or less of the
    // subject lies before the read: what the step adds to the order is a
    // difference with that base taken off or added on. It adds something
    // as long as a base before the read costs no more than a difference,
    // as it does with every score that may be set; else the bases before
    // the read are counted with the rest.
    let ahead_of = if overhang && beyond <= difference {
        beyond
    } else {
        0
    };
    // What a layout on diagonal `k` has paid for the subject before the
    // read, besides its place in the order.
    let paid = |k: isize| ahead_of * (-k).max(0) as i64;
    // A step that adds nothing to the order: a base of the subject only,
    // on a diagonal below the read's start, when a base before the read
    // costs as much as a difference.
    let free_step = ahead_of > 0 && ahead_of == difference;
    // The latest start: with the bases before the read counted with the
    // rest, a subject that starts `s` bases before the read starts when
    // the order reaches their cost.
    let last_start = if overhang && ahead_of == 0 && first < 0 {
        beyond.saturating_mul((-first).min(m - 1) as i64)
    } else {
        0
    };

    // A level is computed from the ones a difference, with a base before
    // the read taken off or added on, below it.
    let ring = (difference + ahead_of) as usize + 1;
    if reach.levels.len() < ring {
        reach.levels.resize_with(ring, Level::default);
    }
    for level in &mut reach.levels[..ring] {
        level.cost = -1;
    }

    // (cost, lowest end diagonal, bases beyond the end there, highest
    // end diagonal)
    let mut best: Option<(i64, isize, isize, isize)> = None;
    // The place in the order.
    let mut order = 0i64;
    loop {
        let bound = best.map_or(most, |(least, ..)| least.min(most));
        // No layout costs less than its place in the order.
        if order > bound.min(most_before_end) {
            break;
        }
        let held = |distance: i64| {
            (order >= distance)
                .then(|| ((order - distance) as usize) % ring)
                .filter(|&slot| reach.levels[slot].cost == order - distance)
        };
        // A pair of different bases, and a base in a gap where no base
        // before the read is gained or lost.
        let level_below = held(difference);
        // A base only in the read that leaves a base of the subject less
        // before it.
        let gaining = if ahead_of > 0 {
            held(difference + ahead_of)
        } else {
            level_below
        };
        // A base only in the subject that leaves a base more before the
        // read; on the level itself where that adds nothing.
        let losing = if ahead_of == 0 {
            level_below
        } else if free_step {
            None
        } else {
            held(difference - ahead_of)
        };
        let entered: Option<(isize, isize)> = if order == 0 {
            let from = if ahead_of > 0 { first } else { first.max(0) };
            (from <= last).then_some((from, last))
        } else if overhang && ahead_of == 0 && order % beyond == 0 {
            // `order / beyond` bases of the subject before the read.
            let before = (order / beyond) as isize;
            (before < m && -before >= first && -before <= last).then_some((-before, -before))
        } else {
            None
        };
        let sources = [level_below, gaining, losing];
        if sources.iter().all(Option::is_none) && entered.is_none() {
            // Every later level comes from the ones held now, or from a
            // start that is still to come.
            let alive = (1..ring as i64).any(|distance| held(distance).is_some());
            if !alive && order >= last_start {
                break;
            }
            order += 1;
            continue;
        }
        let mut lowest = isize::MAX;
        let mut highest = isize::MIN;
        for slot in sources.into_iter().flatten() {
            lowest = lowest.min(reach.levels[slot].lowest - 1);
            highest = highest.max(reach.levels[slot].highest() + 1);
        }
        if let Some((from, to)) = entered {
            lowest = lowest.min(from);
            highest = highest.max(to);
        }
        if free_step {
            // Bases only in the subject, one after the other, down to the
            // diagonal on which the subject ends where the read starts.
            lowest = lowest.min(-m);
        }
        let here = (order as usize) % ring;
        let mut level = std::mem::take(&mut reach.levels[here]);
        level.furthest.clear();
        level
            .furthest
            .resize((highest - lowest + 1) as usize, NOWHERE);
        level.lowest = lowest;
        let mut reached = false;
        // From the highest diagonal down: a free step comes from the
        // diagonal above on the same level.
        for k in (lowest..=highest).rev() {
            // What a layout here has cost so far.
            let cost = order + paid(k);
            if cost > most_before_end {
                continue;
            }
            // A layout on this diagonal costs at least this much in the end.
            let least_in_the_end = cost + no_room * (m - n + k).max(0) as i64;
            if least_in_the_end > bound {
                continue;
            }
            let mut i = NOWHERE;
            // A pair of different bases.
            if let Some(slot) = level_below {
                let same = reach.levels[slot].at(k);
                if same >= 0 && same < m && same + k < n {
                    i = same + 1;
                }
            }
            // A base only in the read: from the diagonal below. Never
            // before the first base of the subject.
            let from_below = if k <= 0 { gaining } else { level_below };
            if let Some(slot) = from_below {
                let left = reach.levels[slot].at(k - 1);
                if left >= 1 && left < m && left + k - 1 < n {
                    i = i.max(left);
                }
            }
            // A base only in the subject: from the diagonal above.
            let right = if k >= 0 {
                level_below.map(|slot| reach.levels[slot].at(k + 1))
            } else if free_step {
                Some(level.at(k + 1))
            } else {
                losing.map(|slot| reach.levels[slot].at(k + 1))
            };
            if let Some(right) = right {
                if right >= 0 && right < m {
                    i = i.max(right + 1);
                }
            }
            if let Some((from, to)) = entered {
                if (from..=to).contains(&k) {
                    i = i.max((-k).max(0));
                }
            }
            if i < 0 || i + k < 0 || i + k > n {
                continue;
            }
            // A reachable diagonal lies within `-m..=n`.
            let Some(cheaper) = usize::try_from(k + m)
                .ok()
                .and_then(|slot| reach.cheaper.get_mut(slot))
            else {
                continue;
            };
            if i <= *cheaper {
                continue;
            }
            let i = slide(i, k);
            *cheaper = i;
            level.furthest[(k - lowest) as usize] = i;
            reached = true;
            let ended = if i == m {
                Some((cost, 0))
            } else if overhang && i + k == n && i >= 1 {
                Some((cost + beyond * (m - i) as i64, m - i))
            } else {
                None
            };
            if let Some((total, beyond_end)) = ended {
                if total <= most {
                    best = match best {
                        Some((least, lowest, beyond, highest)) if total == least => {
                            if k < lowest {
                                Some((least, k, beyond_end, highest.max(k)))
                            } else {
                                Some((least, lowest, beyond, highest.max(k)))
                            }
                        }
                        Some(held) if held.0 < total => Some(held),
                        _ => Some((total, k, beyond_end, k)),
                    };
                }
            }
        }
        // Only the diagonals that were reached are kept.
        if let Some(first) = level.furthest.iter().position(|&i| i != NOWHERE) {
            let last = level
                .furthest
                .iter()
                .rposition(|&i| i != NOWHERE)
                .unwrap_or(first);
            level.furthest.truncate(last + 1);
            level.furthest.drain(..first);
            level.lowest += first as isize;
        }
        level.cost = if reached { order } else { -1 };
        reach.levels[here] = level;
        order += 1;
    }
    best.map(|(total, diagonal, beyond_end, last_diagonal)| Least {
        cost: total * unit,
        diagonal,
        beyond_end: beyond_end as usize,
        last_diagonal,
    })
}

/// The fewest differences with which the whole of a sequence lies in a
/// text, and where.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Count {
    pub differences: usize,
    /// The lowest diagonal on which a layout with so few differences
    /// ends.
    pub diagonal: isize,
}

/// The least number of differences (mismatches, inserted and deleted
/// bases) with which the whole of `subject` can be laid inside `read`,
/// starting on one of the diagonals `first..=last`. `None` if more than
/// `limit` are needed.
pub fn differences(
    subject: &[u8],
    read: &[u8],
    first: isize,
    last: isize,
    limit: usize,
    reach: &mut Reach,
) -> Option<Count> {
    let most = Most::in_all(i64::try_from(limit).unwrap_or(i64::MAX));
    least_cost(
        subject,
        read,
        (first, last),
        Costs::DIFFERENCES,
        false,
        most,
        reach,
    )
    .map(|least| Count {
        differences: least.cost as usize,
        diagonal: least.diagonal,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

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

    /// Where a layout can end, by the plain programme over every cell:
    /// (cost before the end, cost in all, end diagonal, bases beyond the
    /// end of the read), each with the least cost of a layout that ends
    /// there.
    pub(crate) fn plain_ends(
        subject: &[u8],
        read: &[u8],
        starts: (isize, isize),
        costs: Costs,
        overhang: bool,
    ) -> Vec<(i64, i64, isize, usize)> {
        const NEVER: i64 = i64::MAX / 4;
        let (m, n) = (subject.len(), read.len());
        let allowed = |diagonal: isize| (starts.0..=starts.1).contains(&diagonal);
        let mut cell = vec![vec![NEVER; n + 1]; m + 1];
        for (j, start) in cell[0].iter_mut().enumerate() {
            if allowed(j as isize) {
                *start = 0;
            }
        }
        for i in 1..=m {
            // The subject starts before the read, or its first bases are
            // missing from the read.
            let mut least = cell[i - 1][0] + costs.difference;
            if overhang && i < m && allowed(-(i as isize)) {
                least = least.min(costs.beyond * i as i64);
            }
            cell[i][0] = least.min(NEVER);
            for j in 1..=n {
                let unlike = differ(subject[i - 1], read[j - 1]);
                let pair = cell[i - 1][j - 1] + costs.difference * i64::from(unlike);
                let only_subject = cell[i - 1][j] + costs.difference;
                let only_read = cell[i][j - 1] + costs.difference;
                cell[i][j] = pair.min(only_subject).min(only_read).min(NEVER);
            }
        }
        let mut ends: Vec<(i64, i64, isize, usize)> = (0..=n)
            .map(|j| (cell[m][j], cell[m][j], j as isize - m as isize, 0))
            .collect();
        if overhang {
            ends.extend((1..m).map(|i| {
                let beyond = m - i;
                (
                    cell[i][n],
                    cell[i][n] + costs.beyond * beyond as i64,
                    n as isize - i as isize,
                    beyond,
                )
            }));
        }
        ends.retain(|end| end.0 < NEVER);
        ends
    }

    /// The least cost within `most`, the lowest diagonal it ends on and
    /// the bases beyond the end of the read, from the ends there are.
    pub(crate) fn plain(
        subject: &[u8],
        read: &[u8],
        starts: (isize, isize),
        costs: Costs,
        overhang: bool,
        most: Most,
    ) -> Option<(i64, isize, usize)> {
        plain_ends(subject, read, starts, costs, overhang)
            .into_iter()
            .filter(|&(before_end, in_all, _, _)| {
                before_end <= most.before_end && in_all <= most.in_all
            })
            .map(|(_, in_all, diagonal, beyond)| (in_all, diagonal, beyond))
            .min()
    }

    /// A read that holds a changed copy of the subject, sometimes cut
    /// inside it, sometimes with bases that were not read.
    fn related(dice: &mut Dice, subject: &[u8]) -> Vec<u8> {
        let mut core = subject.to_vec();
        for _ in 0..dice.below(7) {
            let at = dice.below(core.len());
            match dice.below(4) {
                0 => core[at] = b"ACGT"[dice.below(4)],
                1 => core.insert(at, b"ACGT"[dice.below(4)]),
                2 => core[at] = b'N',
                _ => {
                    if core.len() > 1 {
                        core.remove(at);
                    }
                }
            }
        }
        let before = dice.below(25);
        let mut read = dice.sequence(before);
        read.extend(core);
        let after = dice.below(25);
        read.extend(dice.sequence(after));
        match dice.below(4) {
            0 => {
                let cut = (before + dice.below(30)).min(read.len() - 1);
                read.drain(..cut);
            }
            1 => {
                let keep = read.len() - dice.below(read.len().min(40));
                read.truncate(keep.max(1));
            }
            _ => {}
        }
        read
    }

    #[test]
    fn the_least_cost_is_the_one_of_the_plain_programme() {
        let mut dice = Dice(0x0BAD_C0DE_1234_5678);
        let mut reach = Reach::default();
        let all_costs = [
            Costs {
                difference: 5,
                beyond: 2,
            },
            Costs::DIFFERENCES,
            Costs {
                difference: 6,
                beyond: 4,
            },
            Costs {
                difference: 7,
                beyond: 1,
            },
            // No score makes a base beyond the read cost more than a
            // difference, but the count does not rely on it.
            Costs {
                difference: 2,
                beyond: 3,
            },
        ];
        for round in 0..1500 {
            let length = 1 + dice.below(70);
            let mut subject = dice.sequence(length);
            if round % 7 == 0 {
                let at = dice.below(length);
                subject[at] = b'N';
            }
            let read = if round % 5 == 0 {
                let length = 1 + dice.below(60);
                dice.sequence(length)
            } else {
                related(&mut dice, &subject)
            };
            let (m, n) = (subject.len() as isize, read.len() as isize);
            // Every start, or a few of them.
            let starts = match round % 3 {
                0 => (-m, n),
                1 => {
                    let low = dice.below(40) as isize - 15;
                    (low, low + dice.below(12) as isize)
                }
                _ => (dice.below(30) as isize - 40, n),
            };
            // Every pair of costs meets every kind of read and of starts.
            let costs = all_costs[(round / 5) % all_costs.len()];
            for overhang in [false, true] {
                for (before_end, in_all) in [
                    (0, 0),
                    (4, 4),
                    (11, 11),
                    (30, 30),
                    (10_000, 10_000),
                    (0, 30),
                    (5, 21),
                    (10, 10_000),
                    (24, 60),
                ] {
                    let most = Most { before_end, in_all };
                    let found =
                        least_cost(&subject, &read, starts, costs, overhang, most, &mut reach);
                    // With the highest diagonal a layout of that cost ends on.
                    let wanted = plain(&subject, &read, starts, costs, overhang, most).map(
                        |(cost, diagonal, beyond)| {
                            let last = plain_ends(&subject, &read, starts, costs, overhang)
                                .into_iter()
                                .filter(|&(before_end, in_all, _, _)| {
                                    before_end <= most.before_end && in_all == cost
                                })
                                .map(|(_, _, diagonal, _)| diagonal)
                                .max()
                                .unwrap_or(diagonal);
                            (cost, diagonal, beyond, last)
                        },
                    );
                    assert_eq!(
                        found.map(|least| (
                            least.cost,
                            least.diagonal,
                            least.beyond_end,
                            least.last_diagonal
                        )),
                        wanted,
                        "round {round}: {} on {}, starts {starts:?}, {costs:?}, overhang {overhang}, {most:?}",
                        String::from_utf8_lossy(&subject),
                        String::from_utf8_lossy(&read),
                    );
                }
            }
        }
    }

    #[test]
    fn a_stretch_missing_near_either_end_costs_what_it_holds() {
        // The read lacks fifteen bases of the subject, twelve bases after
        // its start or twelve before its end: fifteen differences either
        // way (or fewer, where the bases around the gap happen to allow
        // it), as long as the layout may start where the first twelve
        // bases lie.
        let mut dice = Dice(0x5EED_A1A1_0000_0001);
        let subject = dice.sequence(300);
        let mut reach = Reach::default();
        for (from, to) in [(12, 27), (273, 288)] {
            let mut held = subject.clone();
            held.drain(from..to);
            let mut read = dice.sequence(40);
            read.extend(&held);
            read.extend(dice.sequence(50));
            let found = differences(&subject, &read, 25, 55, 40, &mut reach).unwrap();
            let plainly = plain(
                &subject,
                &read,
                (25, 55),
                Costs::DIFFERENCES,
                false,
                Most::in_all(40),
            );
            assert_eq!(Some((found.differences as i64, found.diagonal, 0)), plainly);
            assert!(found.differences <= 15, "{}", found.differences);
            // A layout that may not start on the diagonal of the first
            // twelve bases pays for the shift.
            if from == 12 {
                let late = differences(&subject, &read, 20, 30, 40, &mut reach).unwrap();
                assert!(late.differences > found.differences, "{}", late.differences);
            }
        }
    }

    #[test]
    fn a_base_that_was_not_read_costs_nothing() {
        let mut reach = Reach::default();
        let mut count = |subject: &[u8], read: &[u8]| {
            differences(subject, read, 0, read.len() as isize, 9, &mut reach)
                .map(|count| count.differences)
        };
        assert_eq!(count(b"GATTACAGATTACA", b"CCGATTACAGATTACACC"), Some(0));
        assert_eq!(count(b"GATTACAGATTACA", b"CCGATTNCAGATTACACC"), Some(0));
        assert_eq!(count(b"GATTNCAGATTACA", b"CCGATTACAGATTACACC"), Some(0));
        assert_eq!(count(b"GATTNCAGATTACA", b"CCGATTNCAGATTACACC"), Some(0));
        // Any other letter is a difference, and so is a base in a gap.
        assert_eq!(count(b"GATTACAGATTACA", b"CCGATTRCAGATTACACC"), Some(1));
        assert_eq!(count(b"GATTNCAGATTACA", b"CCGATTCAGATTACACC"), Some(1));
        // Case does not matter.
        assert_eq!(count(b"GATTACAGATTACA", b"ccgattacagattacacc"), Some(0));
    }

    #[test]
    fn bases_beyond_the_read_cost_less_than_differences() {
        let costs = Costs {
            difference: 5,
            beyond: 2,
        };
        let mut reach = Reach::default();
        let subject = b"ACGGTCATTGCAGGCTTAACGTTAGC";
        let mut least = |read: &[u8], overhang: bool| {
            let all = (-(subject.len() as isize), read.len() as isize);
            let most = Most::in_all(1000);
            least_cost(subject, read, all, costs, overhang, most, &mut reach)
        };
        // The read ends three bases before the subject does.
        let found = least(b"TTTTTACGGTCATTGCAGGCTTAACGTT", true).unwrap();
        assert_eq!((found.cost, found.beyond_end), (6, 3));
        // The same read with the whole subject inside it: three bases
        // of the subject have no partner.
        let found = least(b"TTTTTACGGTCATTGCAGGCTTAACGTT", false).unwrap();
        assert_eq!((found.cost, found.beyond_end), (15, 0));
        // The read starts four bases into the subject.
        let found = least(b"TCATTGCAGGCTTAACGTTAGCAAAA", true).unwrap();
        assert_eq!((found.cost, found.beyond_end, found.diagonal), (8, 0, -4));
        // Both: the read is a part of the subject.
        let found = least(b"TCATTGCAGGCTTAACG", true).unwrap();
        assert_eq!((found.cost, found.beyond_end), (2 * (4 + 5), 5));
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
}
