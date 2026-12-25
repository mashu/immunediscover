//! What the ways through the table are weighed by: the rules at the top
//! of [`super`], as numbers that are added up and compared.

use std::cmp::Ordering;
use std::ops::Range;

use super::scoring::Scoring;

/// What a way to a cell of the table has cost so far, by the rules at the
/// top of [`super`]: the smaller value is the better way. The fields are
/// compared in their order: the cost and the score (negated), each with
/// what the rules for the flanks count in its last digits ([`Weights`]),
/// the bases of the subject before the start of the read, the pairs with
/// a base that was not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Value {
    pub(super) cost: i64,
    pub(super) penalty: i64,
    pub(super) before: i64,
    pub(super) unread: i64,
}

/// Value of a cell that cannot be reached; far from overflow.
pub(super) const UNREACHABLE: Value = Value {
    cost: i64::MAX / 4,
    penalty: 0,
    before: 0,
    unread: 0,
};

/// The value of a way that starts here.
pub(super) const START: Value = Value {
    cost: 0,
    penalty: 0,
    before: 0,
    unread: 0,
};

impl Value {
    pub(super) fn is_reached(self) -> bool {
        self.cost < UNREACHABLE.cost
    }

    /// One step more.
    pub(super) fn plus(self, step: Step) -> Value {
        if self.is_reached() {
            Value {
                cost: self.cost + step.cost,
                penalty: self.penalty + step.penalty,
                ..self
            }
        } else {
            UNREACHABLE
        }
    }

    /// One step more, a pair with a base that was not read.
    pub(super) fn plus_unread(self, step: Step) -> Value {
        let mut value = self.plus(step);
        value.unread += 1;
        if self.is_reached() {
            value
        } else {
            UNREACHABLE
        }
    }
}

/// What a step of a layout adds to its cost and to its negated score.
#[derive(Debug, Clone, Copy)]
pub(super) struct Step {
    cost: i64,
    penalty: i64,
}

/// The steps that are possible at a base of the subject.
pub(super) struct Steps {
    /// The base paired with the same base, with another one, and with
    /// one that was not read (in either of the two).
    pub(super) equal: Step,
    pub(super) different: Step,
    pub(super) unread: Step,
    /// The base left out by the read: the first of a gap, and a further
    /// one.
    pub(super) opened_deletion: Step,
    pub(super) extended_deletion: Step,
    /// A base the read has in addition after it: the first of a gap, and
    /// a further one.
    pub(super) opened_insertion: Step,
    pub(super) extended_insertion: Step,
}

/// What the steps weigh, by the rules at the top of [`super`].
///
/// Every cost and every score is multiplied by a unit, and what the rules
/// for the flanks of a core count is added: to the cost the differences
/// in the flanks, to the negated score the bases of the read in them. The
/// unit is more than either can be in any layout, so that they decide
/// only where the cost, or the score, is the same.
pub(super) struct Weights {
    unit: i64,
    difference: i64,
    beyond: i64,
    matched: i64,
    mismatched: i64,
    open_gap: i64,
    extend_gap: i64,
    /// First base of the core (from 0), and the base after its last.
    core: (usize, usize),
}

impl Weights {
    /// `None` if the numbers are too large to be counted with.
    pub(super) fn new(
        scoring: &Scoring,
        core: &Range<usize>,
        m: usize,
        n: usize,
    ) -> Option<Weights> {
        let steps = i64::try_from(m.checked_add(n)?).ok()?;
        // Without flanks there is nothing to count in them.
        let unit = if *core == (0..m) {
            1
        } else {
            steps.checked_add(1)?
        };
        let weights = Weights {
            unit,
            difference: scoring.difference_cost(),
            beyond: scoring.beyond_cost(),
            matched: i64::from(scoring.matched),
            mismatched: i64::from(scoring.mismatched),
            open_gap: i64::from(scoring.gap_open),
            extend_gap: i64::from(scoring.gap_extend),
            core: (core.start, core.end),
        };
        // No layout costs or scores more than every base of both
        // sequences at the largest step, the whole subject beyond the
        // read on top.
        let largest = [
            weights.difference,
            weights.beyond,
            weights.matched,
            -weights.mismatched,
            weights.open_gap + weights.extend_gap,
        ];
        let largest = largest.into_iter().max()?.checked_add(1)?;
        let most = largest
            .checked_mul(unit)?
            .checked_mul(steps)?
            .checked_mul(2)?;
        (most < UNREACHABLE.cost / 2).then_some(weights)
    }

    /// The steps at the `i`th base of the subject (from 1).
    pub(super) fn steps(&self, i: usize) -> Steps {
        let (start, end) = self.core;
        let base_in_flank = i64::from(i <= start || i > end);
        // A base in addition between a flank and the core is the core's.
        let gap_in_flank = i64::from(i < start || i > end);
        // `in_flank`: whether a base of the read falls to a flank.
        let step = |differences: i64, penalty: i64, flank: i64, in_flank: i64| Step {
            cost: differences * (self.difference * self.unit + flank),
            penalty: penalty * self.unit + in_flank,
        };
        let opened = self.open_gap + self.extend_gap;
        Steps {
            equal: step(0, -self.matched, base_in_flank, base_in_flank),
            different: step(1, -self.mismatched, base_in_flank, base_in_flank),
            unread: step(0, 0, base_in_flank, base_in_flank),
            opened_deletion: step(1, opened, base_in_flank, 0),
            extended_deletion: step(1, self.extend_gap, base_in_flank, 0),
            opened_insertion: step(1, opened, gap_in_flank, gap_in_flank),
            extended_insertion: step(1, self.extend_gap, gap_in_flank, gap_in_flank),
        }
    }

    /// `bases` of the subject beyond the read.
    pub(super) fn beyond(&self, bases: usize) -> Step {
        Step {
            cost: self.beyond * self.unit * bases as i64,
            penalty: 0,
        }
    }
}

impl Value {
    /// How two ends compare: by cost and score alone. Where both are the
    /// same, the end met first is kept (the caller goes from the lowest
    /// diagonal up), and with it the bases before the read and the pairs
    /// with a base that was not read of the way to it.
    pub(super) fn cmp_end(&self, other: &Value) -> Ordering {
        (self.cost, self.penalty).cmp(&(other.cost, other.penalty))
    }
}
