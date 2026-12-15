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
use crate::align::edits::{least_cost, share_of, Costs, Least, Most, Reach};
use crate::align::gotoh::{align, Band, Ends, Path, Workspace};
use crate::align::reverse_complement_into;
use crate::align::seeds::{least_shared, start_window, Votes};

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
    /// Most cost.
    cost: i64,
}

impl Limits {
    /// The most differences a layout within the limits has: as many as
    /// its cost pays for. More than [`Limits::differences`] where bases
    /// beyond the read are allowed: a layout that is no match may still
    /// cost least, and it is the one that is judged.
    fn reach(&self, costs: Costs) -> usize {
        usize::try_from(self.cost / costs.difference).unwrap_or(0)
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

/// The least cost of laying `subject` on `read` from one of the diagonals
/// `window`, with the lowest diagonal on which a layout of that cost
/// ends. `None` if no layout keeps `limits` with up to `spare` differences
/// more than they allow; if one does, the layout that costs least is
/// returned whether it keeps them or not.
fn least(
    subject: &[u8],
    read: &[u8],
    window: (isize, isize),
    limits: &Limits,
    spare: usize,
    costs: Costs,
    reach: &mut Reach,
) -> Option<Least> {
    let spare = costs.difference * spare as i64;
    let in_all = limits.cost + spare;
    // A layout that starts inside the read costs its differences before
    // its end, and no layout within the limits has more than these.
    let for_differences = (costs.difference * limits.differences as i64 + spare).min(in_all);
    let most = Most {
        before_end: for_differences,
        in_all,
    };
    let inside = (window.0.max(0), window.1);
    let from_inside = least_cost(subject, read, inside, costs, limits.overhang, most, reach);
    // A subject that starts before the read: its bases there cost too.
    let from_before = if limits.overhang && window.0 < 0 {
        let bases = limits
            .beyond
            .min(subject.len().saturating_sub(1))
            .min(window.0.unsigned_abs());
        let most = Most {
            before_end: (for_differences + costs.beyond * bases as i64).min(in_all),
            in_all,
        };
        let before = (window.0, window.1.min(-1));
        least_cost(subject, read, before, costs, true, most, reach)
    } else {
        None
    };
    let found = match (from_inside, from_before) {
        (Some(inside), Some(before)) => {
            if (before.cost, before.diagonal) < (inside.cost, inside.diagonal) {
                before
            } else {
                inside
            }
        }
        (inside, before) => inside.or(before)?,
    };
    if found.cost <= for_differences {
        // Every layout that was left out costs more than this before
        // its end.
        return Some(found);
    }
    // A layout that was left out for what it costs before its end may
    // cost less in all: every layout, as far as the cost that was found.
    let most = Most::in_all(found.cost);
    least_cost(subject, read, window, costs, limits.overhang, most, reach)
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
                let everywhere = (-length, self.strands[strand].len() as isize);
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
    fn limits(&self, length: usize) -> Option<Limits> {
        let settings = self.settings;
        let by_chance = self.database.chance.of(length)?;
        let differences = share_of(1.0 - settings.min_identity, length).min(by_chance);
        let overhang = settings.ends == Ends::ReadMayEndInside;
        let beyond = if overhang {
            share_of(1.0 - settings.min_coverage, length)
        } else {
            0
        };
        let within = self.costs.difference * differences as i64 + self.costs.beyond * beyond as i64;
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
        differences <= share_of(1.0 - settings.min_identity, compared)
            && self
                .database
                .chance
                .of(compared)
                .is_some_and(|most| differences <= most)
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
            let reach = limits.reach(self.costs).saturating_add(members.radius);
            let window = start_window(together.lowest, together.highest, reach);
            let reach = &mut self.scratch.reach;
            let found = least(
                first,
                read,
                window,
                &limits,
                members.radius,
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
            let window = start_window(shared.lowest, shared.highest, limits.reach(self.costs));
            self.judge(subject, strand, window);
        }
    }

    /// Judge one subject against one orientation of the read, laid on it
    /// from one of the diagonals `window`, and keep it if it matches and
    /// is the nearest so far.
    fn judge(&mut self, subject: usize, strand: usize, window: (isize, isize)) {
        let database = self.database;
        let sequence = &database.subject(subject).sequence;
        let read = self.strands[strand];
        let length = sequence.len();
        let Some(limits) = self.limits(length) else {
            return;
        };
        let reach = &mut self.scratch.reach;
        let Some(found) = least(sequence, read, window, &limits, 0, self.costs, reach) else {
            return;
        };
        let laid = Laid {
            least: found,
            window,
        };
        // The layout that costs least is the one that is judged. Mostly
        // every layout of that cost is a match or none is, and the cost
        // tells; else the alignment shows which layout it is.
        let unread = database.letters[subject].unread + self.letters.unread;
        let mut path = None;
        let matches = match self.verdict_of_cost(length, found.cost, unread) {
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
        // No layout of this cost has more differences than it pays for,
        // and none strays further than that from where it starts.
        let most = isize::try_from(cost / self.costs.difference).unwrap_or(isize::MAX);
        let band = Band {
            starts: laid.window,
            cells: (
                laid.window.0.saturating_sub(most),
                laid.window.1.saturating_add(most),
            ),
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
            let search = Search {
                database: self,
                settings,
                costs: Costs {
                    difference: settings.scoring.difference_cost(),
                    beyond: settings.scoring.beyond_cost(),
                },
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
