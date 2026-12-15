//! The nearest subject of one read.
//!
//! Every subject that may match is judged in the same way ([`Search::judge`]):
//! what it costs at least to lay it on the read is counted, the layout
//! that costs so little is held to the settings, and the subject is
//! offered as the nearest. The order in which subjects are judged cannot
//! change the answer: the nearest subject so far only spares work on
//! subjects that are further away than it.

use super::database::{Database, Letters};
use super::{Hit, Settings, MIN_SHARED};
use crate::align::edits::{
    least_cost, least_cost_of_groups, share_of, Costs, Group, Least, Most, Reach,
};
use crate::align::gotoh::{align, Band, Ends, Path, Workspace};
use crate::align::seeds::{least_shared, start_window, Votes};
use crate::seq::dna::reverse_complement_into;

/// Counters and buffers of one thread.
#[derive(Debug, Default)]
pub struct Scratch {
    workspace: Workspace,
    reach: Reach,
    votes: Votes,
    /// The families that share words with the read: (words, family,
    /// orientation of the read).
    order: Vec<(usize, usize, usize)>,
    forward: Vec<u8>,
    reverse: Vec<u8>,
    /// The most a match of a subject of every length may cost, for the
    /// settings `cost_of_match_for`: `None` where no match is possible.
    cost_of_match: Vec<Option<Option<i64>>>,
    cost_of_match_for: Option<(usize, u64, u64, Costs, bool)>,
}

/// How near a subject is to a read: the smaller `cost / length`, the
/// nearer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Nearness {
    /// Differences and bases beyond the read, weighted ([`Costs`]).
    cost: i64,
    /// Length of the subject.
    length: i64,
}

impl Nearness {
    /// Whether `self` is nearer than `other`; of equally near subjects
    /// the longer is nearer. Shares are compared exactly, so that the
    /// answer never depends on rounding.
    fn nearer_than(&self, other: &Nearness) -> bool {
        (self.cost * other.length)
            .cmp(&(other.cost * self.length))
            .then(other.length.cmp(&self.length))
            .is_lt()
    }

    /// The largest cost at which a subject of `length` is as near.
    fn budget_for(&self, length: usize) -> i64 {
        self.cost * length as i64 / self.length
    }
}

/// What a subject may cost and how it may differ to be a match, and to
/// be as near as the nearest subject so far.
#[derive(Debug, Clone, Copy)]
struct Limits {
    /// Whether the read may end inside the subject.
    overhang: bool,
    /// Most differences: what the identity asked for and chance allow
    /// for the whole subject.
    differences: usize,
    /// Most bases of the subject beyond the read.
    beyond: usize,
    /// Most cost: of the nearest subject so far, or of a match, which
    /// pays for its bases beyond the read and the differences allowed
    /// for the rest.
    cost: i64,
}

/// Where a subject is laid on a read from: around the diagonals on which
/// it shares words with the read, or, for a short subject, everywhere.
#[derive(Debug, Clone, Copy)]
enum Starts {
    /// The lowest and the highest diagonal of the shared words.
    Words(isize, isize),
    /// Every diagonal on which the subject and the read overlap.
    Everywhere(isize, isize),
}

impl Starts {
    /// The diagonals on which a layout with up to `differences`
    /// differences starts that holds one of the shared words
    /// ([`start_window`]).
    fn window(self, differences: usize) -> (isize, isize) {
        match self {
            Starts::Words(lowest, highest) => start_window(lowest, highest, differences),
            Starts::Everywhere(first, last) => (first, last),
        }
    }
}

/// The layout of a subject that costs least, as far as it is known
/// without an alignment, and the diagonals it was looked for on.
#[derive(Debug, Clone, Copy)]
struct Laid {
    least: Least,
    /// The diagonals on which it may start.
    window: (isize, isize),
}

/// The nearest subject found so far.
#[derive(Debug)]
struct Nearest {
    nearness: Nearness,
    subject: usize,
    minus_strand: bool,
    laid: Laid,
    /// The alignment, where it was needed to judge the subject.
    path: Option<Path>,
}

/// Keep a subject in `nearest` if it is nearer than what is there. Of
/// equally near subjects the earlier one, then the read as written,
/// stays.
fn offer(nearest: &mut Option<Nearest>, offered: Nearest) {
    let wins = match nearest {
        None => true,
        Some(held) => {
            offered.nearness.nearer_than(&held.nearness)
                || (!held.nearness.nearer_than(&offered.nearness)
                    && (offered.subject, offered.minus_strand) < (held.subject, held.minus_strand))
        }
    };
    if wins {
        *nearest = Some(offered);
    }
}

/// The layout that costs least of those that may be a match, and
/// whether it costs least of all.
#[derive(Debug, Clone, Copy)]
struct Found {
    least: Least,
    /// Whether no layout from the window costs less, whether it may be a
    /// match or not.
    surely_least: bool,
}

/// The least cost of laying `subject` on `read` from one of the diagonals
/// `window`, with the lowest diagonal on which a layout of that cost
/// ends, of the layouts that may keep `limits` with up to `spare`
/// differences more than they allow. `None` if none may.
///
/// A layout that starts inside the read keeps the limits only with no
/// more differences than they allow for the whole subject. One that
/// starts `b` bases before the read keeps them only with no more than
/// are allowed for the rest of the subject: `before` is the most it may
/// cost before its end, over every `b` that may be a match, and `None`
/// if no such layout may.
///
/// The layouts that are left out are no match. When one of them may
/// cost less than the layout that is found, [`Found::surely_least`] is
/// false.
#[allow(clippy::too_many_arguments)]
fn least(
    subject: &[u8],
    read: &[u8],
    window: (isize, isize),
    limits: &Limits,
    spare: usize,
    before: Option<i64>,
    costs: Costs,
    reach: &mut Reach,
) -> Option<Found> {
    let spare = costs.difference * spare as i64;
    let in_all = limits.cost + spare;
    // A layout that starts inside the read costs its differences before
    // its end, and no layout within the limits has more than these.
    let for_differences = (costs.difference * limits.differences as i64 + spare).min(in_all);
    let inside = Group {
        starts: (window.0.max(0), window.1),
        before_end: for_differences,
    };
    // Every layout that was left out costs more than this.
    let mut left_out_above = for_differences;
    // A subject that starts before the read: its bases there cost too.
    let from_before = if limits.overhang && window.0 < 0 {
        match before {
            Some(before) => {
                left_out_above = left_out_above.min(before);
                Some(Group {
                    starts: (window.0, window.1.min(-1)),
                    before_end: before.min(in_all),
                })
            }
            None => {
                // None of them may be a match, and any may cost less.
                left_out_above = -1;
                None
            }
        }
    } else {
        None
    };
    // The two are counted side by side: the cheapest layout of either
    // ends the count of both.
    let overhang = limits.overhang;
    let found = match from_before {
        Some(from_before) => {
            let groups = [inside, from_before];
            least_cost_of_groups(subject, read, &groups, in_all, costs, overhang, reach)
        }
        None => least_cost_of_groups(subject, read, &[inside], in_all, costs, overhang, reach),
    }?;
    Some(Found {
        least: found,
        surely_least: found.cost <= left_out_above,
    })
}

/// The fewest words a subject of `length` bases shares with a read on
/// which it can be laid within `limits`, when `letters` letters of the
/// two are none of the four bases.
///
/// A difference spoils ten words and a base beyond the read one, so the
/// fewest words are left by the layout that spends the cost on as many
/// of them as it buys: all on differences, all on bases beyond the read
/// and the rest on differences, or the one more or less difference
/// around the point where both run out together.
fn fewest_shared(length: usize, letters: usize, limits: &Limits, costs: Costs) -> usize {
    let most_differences = (limits.differences as i64).min(limits.cost / costs.difference);
    let both_run_out = (limits.cost - costs.beyond * limits.beyond as i64) / costs.difference;
    [0, most_differences, both_run_out, both_run_out + 1]
        .into_iter()
        .filter(|differences| (0..=most_differences).contains(differences))
        .map(|differences| {
            let left = limits.cost - costs.difference * differences;
            let beyond = (limits.beyond as i64).min(left / costs.beyond);
            least_shared(length, beyond as usize, differences as usize + letters)
        })
        .min()
        .unwrap_or(0)
}

/// One read while its nearest subject is looked for.
struct Search<'a> {
    database: &'a Database,
    settings: &'a Settings,
    costs: Costs,
    /// The read as written, and turned.
    strands: [&'a [u8]; 2],
    /// The letters of the read that are no bases.
    letters: Letters,
    scratch: &'a mut Scratch,
    nearest: Option<Nearest>,
}

impl Search<'_> {
    /// The nearest subject with its alignment, if any subject matches.
    fn hit(mut self) -> Option<Hit> {
        let database = self.database;
        // Short subjects: from every place of both orientations.
        for &subject in &database.short {
            let length = database.subject(subject).sequence.len() as isize;
            for strand in 0..2 {
                let everywhere = Starts::Everywhere(-length, self.strands[strand].len() as isize);
                self.judge(subject, strand, everywhere);
            }
        }
        // The others: where they share words with the read. Those that
        // share most come first: the nearest subject is likely among
        // them, and leaves little room for the rest.
        let mut votes = std::mem::take(&mut self.scratch.votes);
        let mut order = std::mem::take(&mut self.scratch.order);
        votes.start(&database.index, 2);
        for (strand, read) in self.strands.iter().enumerate() {
            votes.collect(&database.index, read, strand);
        }
        order.clear();
        order.extend(votes.voted().filter_map(|(family, strand)| {
            let together = votes.of_family(family, strand)?;
            Some((together.words, family, strand))
        }));
        order.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        for &(_, family, strand) in &order {
            self.judge_family(&votes, family, strand);
        }
        self.scratch.votes = votes;
        self.scratch.order = order;

        let nearest = self.nearest.take()?;
        let strand = usize::from(nearest.minus_strand);
        let path = match nearest.path {
            Some(path) => path,
            None => self.aligned(nearest.subject, strand, &nearest.laid)?,
        };
        debug_assert_eq!(
            self.settings.scoring.cost_of(
                &path.ops,
                database.subject(nearest.subject).sequence.len()
                    - (path.subject_end - path.subject_start)
            ),
            nearest.nearness.cost
        );
        Some(Hit {
            subject: nearest.subject,
            minus_strand: nearest.minus_strand,
            read_length: self.strands[strand].len(),
            path,
        })
    }

    /// What a subject of `length` bases may cost and differ; `None` if
    /// chance finds so few bases even unchanged.
    /// The most a match of a subject of `length` bases with up to
    /// `beyond` bases beyond the read may cost: a match with `b` bases
    /// beyond the read has no more differences than are allowed for the
    /// bases that are left, and it costs no more than the most of that
    /// over every `b`. `None` if no match is possible.
    fn cost_of_match(&mut self, length: usize, beyond: usize) -> Option<i64> {
        if let Some(Some(known)) = self.scratch.cost_of_match.get(length) {
            return *known;
        }
        let costs = self.costs;
        let most = (0..=beyond)
            .filter_map(|b| {
                let differences = self.most_differences(length - b)?;
                Some(costs.difference * differences as i64 + costs.beyond * b as i64)
            })
            .max();
        let known = &mut self.scratch.cost_of_match;
        if known.len() <= length {
            known.resize(length + 1, None);
        }
        known[length] = Some(most);
        most
    }

    fn limits(&mut self, length: usize) -> Option<Limits> {
        let settings = self.settings;
        let by_chance = self.database.chance.of(length)?;
        let differences = share_of(1.0 - settings.min_identity, length).min(by_chance);
        let overhang = settings.ends == Ends::ReadMayEndInside;
        let beyond = if overhang {
            share_of(1.0 - settings.min_coverage, length)
        } else {
            0
        };
        let within = self.cost_of_match(length, beyond)?;
        let cost = match &self.nearest {
            Some(held) => held.nearness.budget_for(length).min(within),
            None => within,
        };
        Some(Limits {
            overhang,
            differences,
            beyond,
            cost,
        })
    }

    /// The most differences a match may have where `compared` bases of
    /// the subject were compared: what the identity asks for, and what
    /// chance does not explain. `None` if chance finds so few bases even
    /// unchanged.
    fn most_differences(&self, compared: usize) -> Option<usize> {
        let by_chance = self.database.chance.of(compared)?;
        Some(share_of(1.0 - self.settings.min_identity, compared).min(by_chance))
    }

    /// Whether a layout of a subject of `length` bases with `differences`
    /// differences, `beyond` bases beyond the read and `unread` pairs
    /// with a base that was not read is a match: enough of the subject
    /// lies inside the read, and the bases that were compared differ as
    /// little as is asked for and as chance does not explain.
    fn is_match(&self, length: usize, differences: usize, beyond: usize, unread: usize) -> bool {
        let settings = self.settings;
        let most_beyond = if settings.ends == Ends::ReadMayEndInside {
            share_of(1.0 - settings.min_coverage, length)
        } else {
            0
        };
        if beyond > most_beyond {
            return false;
        }
        let compared = length.saturating_sub(beyond).saturating_sub(unread);
        self.most_differences(compared)
            .is_some_and(|most| differences <= most)
    }

    /// The most a layout of a subject of `length` bases on the read that
    /// starts before the read, laid from `window`, may cost before its
    /// end and still be a match with up to `spare` differences more than
    /// allowed: one that starts `b` bases before the read pays for them
    /// and has no more differences than are allowed for the rest of the
    /// subject. `None` if no such layout may be a match.
    fn most_before(
        &self,
        length: usize,
        limits: &Limits,
        window: (isize, isize),
        spare: usize,
    ) -> Option<i64> {
        let costs = self.costs;
        let bases = limits
            .beyond
            .min(length.saturating_sub(1))
            .min(window.0.min(0).unsigned_abs());
        (1..=bases)
            .filter_map(|before| {
                let differences = self.most_differences(length - before)?;
                Some(
                    costs.beyond * before as i64
                        + costs.difference * differences.saturating_add(spare) as i64,
                )
            })
            .max()
    }

    /// Whether every layout of a subject of `length` bases that costs
    /// `cost` is a match, or none is, whatever the cost is made of: its
    /// differences, its bases beyond the read, and none or up to `unread`
    /// pairs with a base that was not read. `None` if that depends on
    /// the layout.
    fn verdict_of_cost(&self, length: usize, cost: i64, unread: usize) -> Option<bool> {
        let costs = self.costs;
        let most_beyond = match self.settings.ends {
            Ends::ReadMayEndInside => length.saturating_sub(1),
            Ends::SubjectInsideRead => 0,
        };
        let mut verdict = None;
        for beyond in 0..=most_beyond {
            let rest = cost - costs.beyond * beyond as i64;
            if rest < 0 {
                break;
            }
            if rest % costs.difference != 0 {
                continue;
            }
            let differences = usize::try_from(rest / costs.difference).unwrap_or(usize::MAX);
            // Fewer pairs with such a base leave more bases compared:
            // what matches with all of them matches with none.
            let most_unread = unread.min(length - beyond);
            for unread in [0, most_unread] {
                let matches = self.is_match(length, differences, beyond, unread);
                if *verdict.get_or_insert(matches) != matches {
                    return None;
                }
            }
        }
        verdict
    }

    /// Judge the members of one family of subjects against one
    /// orientation of the read.
    fn judge_family(&mut self, votes: &Votes, family: usize, strand: usize) {
        let database = self.database;
        let members = &database.index.families()[family];
        let read = self.strands[strand];
        let Some(together) = votes.of_family(family, strand) else {
            return;
        };
        if together.words < MIN_SHARED {
            return;
        }
        let Some(limits) = self.limits(members.length) else {
            return;
        };
        // No member shares more words with the read than all together.
        let letters = database.family_letters[family] + self.letters.no_base;
        if together.words < fewest_shared(members.length, letters, &limits, self.costs) {
            return;
        }
        if members.members.len() > 1 {
            // The first member tells for all: a layout of a member is a
            // layout of the first one with a mismatch more wherever the
            // two differ, `radius` at most, and it starts where the words
            // of the family allow. If the first member has no layout
            // within the limits and these mismatches, no member has one
            // within the limits.
            let first = &database.subject(members.members[0]).sequence;
            let reach = limits.differences.saturating_add(members.radius);
            let window = start_window(together.lowest, together.highest, reach);
            let before = self.most_before(members.length, &limits, window, members.radius);
            let reach = &mut self.scratch.reach;
            let found = least(
                first,
                read,
                window,
                &limits,
                members.radius,
                before,
                self.costs,
                reach,
            );
            if found.is_none() {
                return;
            }
        }
        for &subject in &members.members {
            let sequence = &database.subject(subject).sequence;
            let Some(shared) = votes.of_member(family, strand, sequence, read) else {
                continue;
            };
            if shared.words < MIN_SHARED {
                continue;
            }
            // The nearest subject so far may have changed.
            let Some(limits) = self.limits(members.length) else {
                return;
            };
            let letters = database.letters[subject].no_base + self.letters.no_base;
            if shared.words < fewest_shared(members.length, letters, &limits, self.costs) {
                continue;
            }
            let starts = Starts::Words(shared.lowest, shared.highest);
            self.judge(subject, strand, starts);
        }
    }

    /// Judge one subject against one orientation of the read, laid on it
    /// from `starts`, and keep it if it matches and is the nearest so far.
    ///
    /// A match has no more differences than the limits allow, so it
    /// starts no further from a shared word than so many diagonals: the
    /// layouts that may be a match are looked for there. A layout that
    /// costs less than the one found is no match, but it is the one that
    /// is judged: it is looked for as far as a layout of that cost can
    /// stray.
    fn judge(&mut self, subject: usize, strand: usize, starts: Starts) {
        let database = self.database;
        let sequence = &database.subject(subject).sequence;
        let read = self.strands[strand];
        let length = sequence.len();
        let Some(limits) = self.limits(length) else {
            return;
        };
        let window = starts.window(limits.differences);
        let before = self.most_before(length, &limits, window, 0);
        let costs = self.costs;
        let reach = &mut self.scratch.reach;
        let Some(found) = least(sequence, read, window, &limits, 0, before, costs, reach) else {
            return;
        };
        // The layout that costs least is the one that is judged. Mostly
        // every layout of that cost is a match or none is, and the cost
        // tells; else the alignment shows which layout it is.
        let unread = database.letters[subject].unread + self.letters.unread;
        let mut verdict = self.verdict_of_cost(length, found.least.cost, unread);
        let (found, window) = if found.surely_least {
            (found.least, window)
        } else {
            // What was left out is no match: if what was found is none
            // either, neither is the layout that costs least.
            if verdict == Some(false) {
                return;
            }
            // Else every layout, as far as the cost that was found.
            let cost = found.least.cost;
            let reach = usize::try_from(cost / costs.difference).unwrap_or(0);
            let window = starts.window(reach.max(limits.differences));
            let most = Most::in_all(cost);
            let reach = &mut self.scratch.reach;
            let overhang = limits.overhang;
            let least = least_cost(sequence, read, window, costs, overhang, most, reach)
                .unwrap_or(found.least);
            if least.cost != cost {
                verdict = self.verdict_of_cost(length, least.cost, unread);
            }
            (least, window)
        };
        let laid = Laid {
            least: found,
            window,
        };
        let mut path = None;
        let matches = match verdict {
            Some(matches) => matches,
            None => {
                let Some(aligned) = self.aligned(subject, strand, &laid) else {
                    return;
                };
                let beyond = length - (aligned.subject_end - aligned.subject_start);
                let matches =
                    self.is_match(length, aligned.differences(), beyond, aligned.unread());
                path = Some(aligned);
                matches
            }
        };
        if matches {
            let nearness = Nearness {
                cost: found.cost,
                length: length as i64,
            };
            let offered = Nearest {
                nearness,
                subject,
                minus_strand: strand == 1,
                laid,
                path,
            };
            offer(&mut self.nearest, offered);
        }
    }

    /// The diagonals on which every layout of a subject of `length` bases
    /// on a read of `read` bases lies that costs `cost` and ends on one
    /// of the diagonals `ends`.
    ///
    /// Every base in a gap moves a layout one diagonal on, so a layout
    /// strays no further from the diagonal it ends on than it has bases
    /// in gaps, `g`, each a difference. It also pays for the bases of the
    /// subject beyond the read: one that ends on diagonal `t` leaves
    /// `length - read + t` of them beyond the read's end, where that is
    /// more than none, and one that starts `g` diagonals or less from
    /// `t` leaves at least `-t - g` of them before the read's start. A
    /// layout that ends on `t` therefore has no more bases in gaps than
    /// the most `g` for which all of that is within `cost`.
    fn cells(&self, length: usize, read: usize, cost: i64, ends: (isize, isize)) -> (isize, isize) {
        let costs = self.costs;
        let overhang = self.settings.ends == Ends::ReadMayEndInside;
        let length = length as isize;
        let read = read as isize;
        let beyond = |bases: isize| {
            if overhang {
                costs.beyond.saturating_mul(bases.max(0) as i64)
            } else {
                0
            }
        };
        let mut cells: Option<(isize, isize)> = None;
        for end in ends.0..=ends.1 {
            let rest = cost.saturating_sub(beyond(length - read + end));
            let before = beyond(-end);
            if rest < before {
                continue;
            }
            // `g` bases in gaps cost `difference` each and leave the bases
            // before the read at `-end - g`: while `g` is below `-end` each
            // costs a base before the read less.
            let below_start = if overhang { (-end).max(0) } else { 0 };
            let gaps = if costs.difference.saturating_mul(below_start as i64) <= rest {
                rest / costs.difference
            } else {
                (rest - before) / (costs.difference - costs.beyond)
            };
            let gaps = isize::try_from(gaps).unwrap_or(isize::MAX);
            let (low, high) = (end.saturating_sub(gaps), end.saturating_add(gaps));
            cells = Some(cells.map_or((low, high), |(lowest, highest)| {
                (lowest.min(low), highest.max(high))
            }));
        }
        // A layout of this cost ends on `ends.0`, so that diagonal is
        // always found.
        cells.unwrap_or(ends)
    }

    /// The alignment of the layout `laid` of a subject on one orientation
    /// of the read: of the layouts that cost least and start on one of
    /// the diagonals that were counted, the one the rules of
    /// [`crate::align::gotoh`] single out.
    fn aligned(&mut self, subject: usize, strand: usize, laid: &Laid) -> Option<Path> {
        let sequence = &self.database.subject(subject).sequence;
        let read = self.strands[strand];
        let settings = self.settings;
        let cost = laid.least.cost;
        let unread = self.database.letters[subject].unread + self.letters.unread;
        if cost == 0 && unread == 0 {
            // Without a difference and a pair with a base that was not
            // read, every such layout has the same score: the first that
            // ends is taken, on the diagonal it starts on.
            return Path::on_diagonal(sequence, read, laid.least.diagonal, &settings.scoring);
        }
        let ends = (laid.least.diagonal, laid.least.last_diagonal);
        let cells = self.cells(sequence.len(), read.len(), cost, ends);
        let band = Band {
            starts: (laid.window.0.max(cells.0), laid.window.1.min(cells.1)),
            cells,
        };
        let workspace = &mut self.scratch.workspace;
        align(
            sequence,
            read,
            &settings.scoring,
            band,
            settings.ends,
            workspace,
        )
    }
}

impl Database {
    /// The nearest subject of one read with its alignment, if any subject
    /// is within `settings`.
    pub fn best_hit(&self, read: &str, settings: &Settings, scratch: &mut Scratch) -> Option<Hit> {
        let mut forward = std::mem::take(&mut scratch.forward);
        forward.clear();
        forward.extend(read.trim().bytes().map(|base| base.to_ascii_uppercase()));
        let hit = if forward.is_empty() {
            None
        } else if let Some(hit) = self.unchanged_subject(&forward, &settings.scoring) {
            Some(hit)
        } else {
            let mut reverse = std::mem::take(&mut scratch.reverse);
            reverse_complement_into(&forward, &mut reverse);
            let costs = Costs {
                difference: settings.scoring.difference_cost(),
                beyond: settings.scoring.beyond_cost(),
            };
            // What a match may cost depends on the database and the
            // settings: it is remembered for as long as they stay.
            let made_for = (
                self as *const Database as usize,
                settings.min_identity.to_bits(),
                settings.min_coverage.to_bits(),
                costs,
                settings.ends == Ends::ReadMayEndInside,
            );
            if scratch.cost_of_match_for != Some(made_for) {
                scratch.cost_of_match.clear();
                scratch.cost_of_match_for = Some(made_for);
            }
            let search = Search {
                database: self,
                settings,
                costs,
                strands: [&forward, &reverse],
                letters: Letters::of(&forward),
                scratch: &mut *scratch,
                nearest: None,
            };
            let hit = search.hit();
            scratch.reverse = reverse;
            hit
        };
        scratch.forward = forward;
        hit
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn of_equally_near_subjects_the_longer_is_nearer() {
        let near = |cost, length| Nearness { cost, length };
        assert!(near(5, 300).nearer_than(&near(5, 299)));
        assert!(near(5, 300).nearer_than(&near(6, 300)));
        // One difference in a hundred bases is as near as three in three
        // hundred: the longer subject is nearer.
        assert!(near(15, 300).nearer_than(&near(5, 100)));
        assert!(!near(5, 100).nearer_than(&near(15, 300)));
        assert!(!near(5, 300).nearer_than(&near(5, 300)));
        assert!(near(0, 20).nearer_than(&near(1, 3000)));
        // As near as fifteen in three hundred: five in a hundred, seven
        // in a hundred and fifty.
        assert_eq!(near(15, 300).budget_for(100), 5);
        assert_eq!(near(15, 300).budget_for(150), 7);
        assert_eq!(near(0, 300).budget_for(150), 0);
    }

    #[test]
    fn the_fewest_shared_words_are_those_of_the_layout_that_spoils_most() {
        // Whatever the costs and the limits, the fewest words are the
        // fewest over every number of differences and bases beyond the
        // read that the cost pays for.
        let mut state = 0x5EED_0000_0000_0077u64;
        let mut below = move |limit: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % limit as u64) as usize
        };
        for _ in 0..3000 {
            let costs = Costs {
                difference: 1 + below(40) as i64,
                beyond: 1 + below(12) as i64,
            };
            let length = 64 + below(400);
            let limits = Limits {
                overhang: true,
                differences: below(60),
                beyond: below(length),
                cost: below(700) as i64,
            };
            let letters = below(3);
            let mut fewest = usize::MAX;
            for differences in 0..=limits.differences {
                for beyond in 0..=limits.beyond {
                    let cost = costs.difference * differences as i64 + costs.beyond * beyond as i64;
                    if cost <= limits.cost {
                        fewest = fewest.min(least_shared(length, beyond, differences + letters));
                    }
                }
            }
            assert_eq!(
                fewest_shared(length, letters, &limits, costs),
                fewest,
                "{costs:?} {limits:?} {length}"
            );
        }
    }
}
