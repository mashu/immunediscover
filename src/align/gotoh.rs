//! Alignment of a database sequence inside a read, with affine gaps.
//!
//! The *subject* (an allele, usually with the bases recorded around it) is
//! aligned from its first to its last base. The *read* is longer and only
//! the part that matches takes part: the bases before and after it cost
//! nothing. This is the semi-global alignment of Gotoh's algorithm, the
//! right model for a gene sitting somewhere inside a read.
//!
//! A read may also start or end in the middle of the subject. With
//! [`Ends::ReadMayEndInside`] the part of the subject that hangs over an
//! end of the read is left out, but only there: a subject is never cut
//! short while the read still goes on, so differences near the ends of an
//! allele are reported instead of being clipped away.
//!
//! Of all the ways to lay the subject on the read, one is the alignment.
//! The rules that single it out, in this order:
//!
//! 1. the least cost: a mismatch and a base in a gap cost the same, a pair
//!    with a base that was not read costs nothing, and a base of the
//!    subject beyond an end of the read costs less than a difference
//!    ([`Scoring::difference_cost`], [`Scoring::beyond_cost`]);
//! 2. the best score, so that the bases of a gap lie together and a
//!    mismatch is shown rather than a gap where both cost the same;
//! 3. the end that comes first: the lowest diagonal on which such a layout
//!    ends, which puts the end of the subject inside the read rather than
//!    beyond it;
//! 4. the fewest bases of the subject before the start of the read;
//! 5. the fewest pairs with a base that was not read;
//! 6. the gaps as far to the left as that allows.
//!
//! An alignment therefore never shows more differences than the two
//! sequences need, and what is counted without an alignment
//! ([`super::edits`]) is what the alignment costs.
//!
//! A subject may be a *core* between two flanks, and the question which
//! bases of the read stand in place of the core
//! ([`align_core_between_flanks`]). Where core and flank meet, several
//! layouts often cost the same: a base the read lacks may be the last of
//! the flank or the first of the core. Two rules more then single out the
//! layout: right after the least cost, the fewest differences in the
//! flanks; right after the best score, the fewest bases of the read in the
//! flanks. What differs is the core's wherever it can be, and so is what
//! core and flank both claim, at both ends of the core alike. (The rules
//! after these know a left and a right.)
//!
//! Only the cells of a [`Band`] of diagonals are computed. A read position
//! `j` paired with subject position `i` lies on diagonal `j - i`.

use std::ops::Range;

use crate::distance::same_base;

/// Scores of an alignment. A gap of `n` bases costs
/// `gap_open + n * gap_extend`, as in BLAST.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Scoring {
    /// Score of two equal bases (positive).
    pub matched: i32,
    /// Score of two different bases (negative).
    pub mismatched: i32,
    /// Cost of starting a gap (zero or positive).
    pub gap_open: i32,
    /// Cost of every base of a gap (positive).
    pub gap_extend: i32,
}

impl Default for Scoring {
    /// The scores `blastn` uses by default.
    fn default() -> Self {
        Scoring {
            matched: 2,
            mismatched: -3,
            gap_open: 5,
            gap_extend: 2,
        }
    }
}

impl Scoring {
    /// The largest value of a score. The scores only weigh one layout
    /// against another, which small numbers do as well as large ones; a
    /// limit keeps the score of the longest alignment a number that can
    /// be written ([`super::search::LONGEST_SUBJECT`]).
    pub const LARGEST: i32 = 1000;

    /// Whether the values make sense for an alignment.
    pub fn is_valid(&self) -> bool {
        (1..=Self::LARGEST).contains(&self.matched)
            && (-Self::LARGEST..0).contains(&self.mismatched)
            && (0..=Self::LARGEST).contains(&self.gap_open)
            && (1..=Self::LARGEST).contains(&self.gap_extend)
    }

    /// What a difference (a mismatch, a base in a gap) costs: what a
    /// pair of different bases scores below a pair of equal ones.
    pub fn difference_cost(&self) -> i64 {
        i64::from(self.matched) - i64::from(self.mismatched)
    }

    /// What a base of the subject beyond the end of the read costs: the
    /// score of the pair of equal bases it might have been. With the
    /// usual scores that is two fifths of a difference.
    pub fn beyond_cost(&self) -> i64 {
        i64::from(self.matched)
    }

    /// The score of an alignment with the columns `ops`. A pair with a
    /// base that was not read scores nothing. A score beyond what the
    /// number can hold is cut there.
    pub fn score_of(&self, ops: &[Op]) -> i32 {
        let mut score = 0i64;
        let mut before: Option<Op> = None;
        for &op in ops {
            score += i64::from(match op {
                Op::Match => self.matched,
                Op::Mismatch => self.mismatched,
                Op::Unread => 0,
                Op::Insertion | Op::Deletion if before == Some(op) => -self.gap_extend,
                Op::Insertion | Op::Deletion => -(self.gap_open + self.gap_extend),
            });
            before = Some(op);
        }
        score.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
    }

    /// The cost of an alignment with the columns `ops` that leaves
    /// `beyond` bases of the subject beyond the read.
    pub fn cost_of(&self, ops: &[Op], beyond: usize) -> i64 {
        let differences = ops.iter().filter(|op| op.is_difference()).count();
        self.difference_cost() * differences as i64 + self.beyond_cost() * beyond as i64
    }
}

/// What happens where the read ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ends {
    /// The whole subject must lie inside the read.
    SubjectInsideRead,
    /// The read may start or end inside the subject; the part of the
    /// subject beyond the read is left out.
    ReadMayEndInside,
}

/// The part of the table that is computed, in diagonals (read position
/// minus subject position). A subject that starts `s` bases before the
/// read starts on diagonal `-s`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Band {
    /// The lowest and the highest diagonal on which an alignment may
    /// start.
    pub starts: (isize, isize),
    /// The lowest and the highest diagonal whose cells are computed: an
    /// alignment does not leave them.
    pub cells: (isize, isize),
}

impl Band {
    /// Every cell of the alignment of a subject of `subject_length` with
    /// a read of `read_length`, and every start.
    pub fn whole(subject_length: usize, read_length: usize) -> Band {
        let all = (
            -isize::try_from(subject_length).unwrap_or(isize::MAX),
            isize::try_from(read_length).unwrap_or(isize::MAX),
        );
        Band {
            starts: all,
            cells: all,
        }
    }

    /// The diagonals of every layout that costs at most `cost`.
    ///
    /// A layout moves one diagonal down with every base of the subject
    /// that the read lacks, and starts one diagonal lower with every base
    /// of the subject before the read. Both cost something, so it never
    /// lies lower than there are such bases in `cost`. The same holds
    /// from its other end, where the last bases of the two meet on
    /// diagonal `read_length - subject_length`: no layout lies higher
    /// than as many diagonals above that one.
    fn of_cost(
        cost: i64,
        subject_length: usize,
        read_length: usize,
        scoring: &Scoring,
        ends: Ends,
    ) -> Band {
        let least = match ends {
            Ends::SubjectInsideRead => scoring.difference_cost(),
            Ends::ReadMayEndInside => scoring.difference_cost().min(scoring.beyond_cost()),
        };
        let bases = isize::try_from(cost / least).unwrap_or(isize::MAX);
        let last = read_length as isize - subject_length as isize;
        let cells = (bases.saturating_neg(), last.saturating_add(bases));
        Band {
            starts: cells,
            cells,
        }
    }

    /// Whether the band leaves out no cell of the table.
    fn is_whole(&self, subject_length: usize, read_length: usize) -> bool {
        let whole = Band::whole(subject_length, read_length);
        self.cells.0 <= whole.cells.0 && self.cells.1 >= whole.cells.1
    }
}

/// One column of an alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// The same base in subject and read.
    Match,
    /// Different bases.
    Mismatch,
    /// A pair with a base that was not read (N), in the subject or in
    /// the read: neither the same nor different
    /// ([`crate::distance::same_base`]).
    Unread,
    /// A read base without a partner in the subject.
    Insertion,
    /// A subject base without a partner in the read.
    Deletion,
}

impl Op {
    fn letter(self) -> char {
        match self {
            Op::Match => '=',
            Op::Mismatch => 'X',
            Op::Unread => 'M',
            Op::Insertion => 'I',
            Op::Deletion => 'D',
        }
    }

    /// The column of the pair of `subject` and `read`.
    pub fn of_pair(subject: u8, read: u8) -> Op {
        match same_base(subject, read) {
            Some(true) => Op::Match,
            Some(false) => Op::Mismatch,
            None => Op::Unread,
        }
    }

    /// Whether the column is a difference: a mismatch or a base in a gap.
    pub fn is_difference(self) -> bool {
        matches!(self, Op::Mismatch | Op::Insertion | Op::Deletion)
    }
}

/// An alignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Path {
    /// The score of the columns ([`Scoring::score_of`]).
    pub score: i32,
    /// Aligned part of the subject, `subject_start..subject_end`.
    pub subject_start: usize,
    pub subject_end: usize,
    /// Aligned part of the read, `read_start..read_end`.
    pub read_start: usize,
    pub read_end: usize,
    /// Columns from left to right.
    pub ops: Vec<Op>,
}

impl Path {
    fn count(&self, op: Op) -> usize {
        self.ops.iter().filter(|&&o| o == op).count()
    }

    /// The alignment without a gap on `diagonal`: every base of the
    /// subject that has a base of the read there, paired with it. `None`
    /// if none has.
    pub fn on_diagonal(
        subject: &[u8],
        read: &[u8],
        diagonal: isize,
        scoring: &Scoring,
    ) -> Option<Path> {
        let subject_start = diagonal.checked_neg()?.max(0) as usize;
        let read_start = diagonal.max(0) as usize;
        let ops: Vec<Op> = subject
            .get(subject_start..)?
            .iter()
            .zip(read.get(read_start..)?)
            .map(|(&a, &b)| Op::of_pair(a, b))
            .collect();
        if ops.is_empty() {
            return None;
        }
        Some(Path {
            score: scoring.score_of(&ops),
            subject_start,
            subject_end: subject_start + ops.len(),
            read_start,
            read_end: read_start + ops.len(),
            ops,
        })
    }

    pub fn matches(&self) -> usize {
        self.count(Op::Match)
    }

    pub fn mismatches(&self) -> usize {
        self.count(Op::Mismatch)
    }

    /// Pairs with a base that was not read.
    pub fn unread(&self) -> usize {
        self.count(Op::Unread)
    }

    /// Bases that lie in a gap, in the subject or in the read.
    pub fn gap_bases(&self) -> usize {
        self.count(Op::Insertion) + self.count(Op::Deletion)
    }

    /// Number of separate gaps.
    pub fn gap_openings(&self) -> usize {
        let is_gap = |op: Op| matches!(op, Op::Insertion | Op::Deletion);
        let first = usize::from(self.ops.first().is_some_and(|&op| is_gap(op)));
        first
            + self
                .ops
                .windows(2)
                .filter(|pair| is_gap(pair[1]) && pair[0] != pair[1])
                .count()
    }

    /// Mismatches plus gap bases.
    pub fn differences(&self) -> usize {
        self.mismatches() + self.gap_bases()
    }

    /// Number of alignment columns.
    pub fn columns(&self) -> usize {
        self.ops.len()
    }

    /// The columns that say something: all but the pairs with a base
    /// that was not read.
    pub fn compared(&self) -> usize {
        self.columns() - self.unread()
    }

    /// The columns in CIGAR notation with `=` for a match, `X` for a
    /// mismatch, `I` for a base only in the read, `D` for a base only in
    /// the subject and `M` for a pair with a base that was not read, for
    /// example `120=1X30=2D144=`.
    pub fn cigar(&self) -> String {
        let mut text = String::new();
        let mut ops = self.ops.iter().copied().peekable();
        while let Some(op) = ops.next() {
            let mut run = 1usize;
            while ops.next_if_eq(&op).is_some() {
                run += 1;
            }
            text.push_str(&run.to_string());
            text.push(op.letter());
        }
        text
    }
}

/// What a way to a cell of the table has cost so far, by the rules at the
/// top of this file: the smaller value is the better way. The fields are
/// compared in their order: the cost and the score (negated), each with
/// what the rules for the flanks count in its last digits ([`Weights`]),
/// the bases of the subject before the start of the read, the pairs with
/// a base that was not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Value {
    cost: i64,
    penalty: i64,
    before: i64,
    unread: i64,
}

/// Value of a cell that cannot be reached; far from overflow.
const UNREACHABLE: Value = Value {
    cost: i64::MAX / 4,
    penalty: 0,
    before: 0,
    unread: 0,
};

/// The value of a way that starts here.
const START: Value = Value {
    cost: 0,
    penalty: 0,
    before: 0,
    unread: 0,
};

impl Value {
    fn is_reached(self) -> bool {
        self.cost < UNREACHABLE.cost
    }

    /// One step more.
    fn plus(self, step: Step) -> Value {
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
    fn plus_unread(self, step: Step) -> Value {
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
struct Step {
    cost: i64,
    penalty: i64,
}

/// The steps that are possible at a base of the subject.
struct Steps {
    /// The base paired with the same base, with another one, and with
    /// one that was not read (in either of the two).
    equal: Step,
    different: Step,
    unread: Step,
    /// The base left out by the read: the first of a gap, and a further
    /// one.
    opened_deletion: Step,
    extended_deletion: Step,
    /// A base the read has in addition after it: the first of a gap, and
    /// a further one.
    opened_insertion: Step,
    extended_insertion: Step,
}

/// What the steps weigh, by the rules at the top of this file.
///
/// Every cost and every score is multiplied by a unit, and what the rules
/// for the flanks of a core count is added: to the cost the differences
/// in the flanks, to the negated score the bases of the read in them. The
/// unit is more than either can be in any layout, so that they decide
/// only where the cost, or the score, is the same.
struct Weights {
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
    fn new(scoring: &Scoring, core: &Range<usize>, m: usize, n: usize) -> Option<Weights> {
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
    fn steps(&self, i: usize) -> Steps {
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
    fn beyond(&self, bases: usize) -> Step {
        Step {
            cost: self.beyond * self.unit * bases as i64,
            penalty: 0,
        }
    }
}

/// Memory reused between alignments.
#[derive(Debug, Default)]
pub struct Workspace {
    best: Vec<Value>,
    deletion: Vec<Value>,
    trace: Vec<u8>,
}

/// Where the best value of a cell comes from (two lowest trace bits).
const FROM_PAIR: u8 = 0;
const FROM_INSERTION: u8 = 1;
const FROM_DELETION: u8 = 2;
const FROM_START: u8 = 3;
const SOURCE: u8 = 0b11;
/// The insertion ending here continues one that was already open.
const INSERTION_EXTENDS: u8 = 0b0100;
/// The deletion ending here continues one that was already open.
const DELETION_EXTENDS: u8 = 0b1000;

/// Align `subject` inside `read` within `band`: the alignment that the
/// rules at the top of this file single out among those that start on
/// one of the diagonals `band.starts` and stay on the diagonals
/// `band.cells`.
///
/// `None` if the band holds no alignment at all, or if its table has
/// more cells than can be counted.
pub fn align(
    subject: &[u8],
    read: &[u8],
    scoring: &Scoring,
    band: Band,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let whole = 0..subject.len();
    align_in_band(subject, whole, read, scoring, band, ends, workspace)
}

/// [`align`] for a subject of which the bases `core` stand between two
/// flanks.
fn align_in_band(
    subject: &[u8],
    core: Range<usize>,
    read: &[u8],
    scoring: &Scoring,
    band: Band,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let m = subject.len();
    let n = read.len();
    if m == 0 || n == 0 {
        return None;
    }
    let (rows, columns) = (isize::try_from(m).ok()?, isize::try_from(n).ok()?);
    let overhang = ends == Ends::ReadMayEndInside;
    // Diagonals beyond the corners of the table hold no cell.
    let lowest = band.cells.0.max(-rows);
    let highest = band.cells.1.min(columns);
    if lowest > highest {
        return None;
    }
    let width = (highest - lowest) as usize + 1;
    let cells = (m + 1).checked_mul(width)?;
    let may_start = |diagonal: isize| (band.starts.0..=band.starts.1).contains(&diagonal);
    // Read position of band column `c` in row `i` (may be out of range).
    let read_position = |i: usize, c: usize| i as isize + lowest + c as isize;

    let weights = Weights::new(scoring, &core, m, n)?;

    workspace.best.clear();
    workspace.best.resize(width, UNREACHABLE);
    workspace.deletion.clear();
    workspace.deletion.resize(width, UNREACHABLE);
    workspace.trace.clear();
    workspace.trace.resize(cells, FROM_START);
    let best = &mut workspace.best;
    let deletion = &mut workspace.deletion;
    let trace = &mut workspace.trace;

    // Row 0: before the first base of the subject, at any read position
    // whose diagonal is a start.
    for (c, cell) in best.iter_mut().enumerate() {
        let j = read_position(0, c);
        if (0..=columns).contains(&j) && may_start(j) {
            *cell = START;
        }
    }

    // The ends: (value with the bases beyond the read, row, column).
    let mut hanging: Option<(Value, usize, usize)> = None;
    for i in 1..=m {
        let base = subject[i - 1];
        let steps = weights.steps(i);
        let row = &mut trace[i * width..(i + 1) * width];
        let mut left = UNREACHABLE;
        let mut insertion = UNREACHABLE;
        for c in 0..width {
            let j = read_position(i, c);
            if j < 0 || j > columns {
                best[c] = UNREACHABLE;
                deletion[c] = UNREACHABLE;
                left = UNREACHABLE;
                insertion = UNREACHABLE;
                continue;
            }
            let j = j as usize;
            let mut code = FROM_PAIR;
            // The base of the subject without a partner: after the cell
            // above, which is the next band column of the row before.
            let (above, above_deletion) = if c + 1 < width {
                (best[c + 1], deletion[c + 1])
            } else {
                (UNREACHABLE, UNREACHABLE)
            };
            let open_deletion = above.plus(steps.opened_deletion);
            let extend_deletion = above_deletion.plus(steps.extended_deletion);
            let delete = if extend_deletion < open_deletion {
                code |= DELETION_EXTENDS;
                extend_deletion
            } else {
                open_deletion
            };
            let mut value;
            if j == 0 {
                // No read base yet: the subject starts before the read
                // here, if it may, or its bases so far are missing.
                insertion = UNREACHABLE;
                value = UNREACHABLE;
                if overhang && i < m && may_start(-(i as isize)) {
                    value = Value {
                        before: i as i64,
                        ..START.plus(weights.beyond(i))
                    };
                    code = (code & !SOURCE) | FROM_START;
                }
            } else {
                // `best[c]` still holds the row above: the cell on the
                // diagonal.
                value = match same_base(base, read[j - 1]) {
                    Some(true) => best[c].plus(steps.equal),
                    Some(false) => best[c].plus(steps.different),
                    None => best[c].plus_unread(steps.unread),
                };
                let open_insertion = left.plus(steps.opened_insertion);
                let extend_insertion = insertion.plus(steps.extended_insertion);
                insertion = if extend_insertion < open_insertion {
                    code |= INSERTION_EXTENDS;
                    extend_insertion
                } else {
                    open_insertion
                };
            }
            // A pair is preferred to a gap, a deletion to an insertion.
            if delete < value {
                value = delete;
                code = (code & !SOURCE) | FROM_DELETION;
            }
            if j > 0 && insertion < value {
                value = insertion;
                code = (code & !SOURCE) | FROM_INSERTION;
            }
            best[c] = value;
            deletion[c] = delete;
            row[c] = code;
            left = value;
        }
        if overhang && i < m {
            let c = columns - i as isize - lowest;
            if (0..width as isize).contains(&c) {
                let c = c as usize;
                if best[c].is_reached() {
                    // The rest of the subject lies beyond the read. Later
                    // rows end on lower diagonals: they win ties.
                    let value = best[c].plus(weights.beyond(m - i));
                    if hanging.is_none_or(|(held, _, _)| value.cmp_end(&held).is_le()) {
                        hanging = Some((value, i, c));
                    }
                }
            }
        }
    }

    // The end with the whole subject aligned; the leftmost wins ties,
    // and wins them against the ends beyond the read, which lie on
    // higher diagonals.
    let mut end: Option<(Value, usize, usize)> = None;
    for (c, &value) in best.iter().enumerate() {
        let j = read_position(m, c);
        if (0..=columns).contains(&j)
            && value.is_reached()
            && end.is_none_or(|(least, _, _)| value.cmp_end(&least).is_lt())
        {
            end = Some((value, m, c));
        }
    }
    if let Some(candidate) = hanging {
        if end.is_none_or(|(least, _, _)| candidate.0.cmp_end(&least).is_lt()) {
            end = Some(candidate);
        }
    }
    let (_, end_row, end_column) = end?;

    // Walk back from the end.
    #[derive(PartialEq)]
    enum State {
        Best,
        Insertion,
        Deletion,
    }
    let mut ops: Vec<Op> = Vec::with_capacity(m + 8);
    let (mut i, mut c) = (end_row, end_column);
    let mut state = State::Best;
    let subject_end = end_row;
    let read_end = read_position(end_row, end_column) as usize;
    let (subject_start, read_start) = loop {
        let j = read_position(i, c) as usize;
        let code = trace[i * width + c];
        match state {
            State::Best => match code & SOURCE {
                FROM_START => break (i, j),
                FROM_PAIR => {
                    ops.push(Op::of_pair(subject[i - 1], read[j - 1]));
                    i -= 1;
                }
                FROM_DELETION => state = State::Deletion,
                _ => state = State::Insertion,
            },
            State::Insertion => {
                ops.push(Op::Insertion);
                if code & INSERTION_EXTENDS == 0 {
                    state = State::Best;
                }
                c -= 1;
            }
            State::Deletion => {
                ops.push(Op::Deletion);
                if code & DELETION_EXTENDS == 0 {
                    state = State::Best;
                }
                i -= 1;
                c += 1;
            }
        }
    };
    ops.reverse();
    Some(Path {
        score: scoring.score_of(&ops),
        subject_start,
        subject_end,
        read_start,
        read_end,
        ops,
    })
}

impl Value {
    /// How two ends compare: by cost and score alone. Where both are the
    /// same, the end met first is kept (the caller goes from the lowest
    /// diagonal up), and with it the bases before the read and the pairs
    /// with a base that was not read of the way to it.
    fn cmp_end(&self, other: &Value) -> std::cmp::Ordering {
        (self.cost, self.penalty).cmp(&(other.cost, other.penalty))
    }
}

/// What the first band of [`align_core_between_flanks`] allows, in
/// differences.
///
/// Chosen: a read of an allele that the database holds has fewer, so one
/// narrow table is enough for nearly every read. The value has no say in
/// the alignment: whatever costs more is aligned again in a wider band.
const FIRST_ALLOWANCE: i64 = 4;

/// Align a subject of which the bases `core` stand between two flanks:
/// the alignment that the rules at the top of this file single out among
/// *all* layouts of the subject on the read. The bases of the read that
/// stand between the two flanks, those in addition at either end of the
/// core among them, are what the read shows in place of the core.
///
/// Nothing needs to be known of where the layout lies. The band holds
/// every layout up to some cost. An alignment in it that costs no more is
/// therefore the best there is; otherwise the band is computed again for
/// twice the cost, if need be until it holds every cell.
pub fn align_core_between_flanks(
    subject: &[u8],
    core: Range<usize>,
    read: &[u8],
    scoring: &Scoring,
    ends: Ends,
    workspace: &mut Workspace,
) -> Option<Path> {
    let (m, n) = (subject.len(), read.len());
    // A subject longer than the read has at least the bases it is longer
    // by beyond the read or without a partner.
    let longer_by = m.saturating_sub(n) as i64;
    let mut allowed = scoring.difference_cost() * (FIRST_ALLOWANCE + longer_by);
    loop {
        let band = Band::of_cost(allowed, m, n, scoring, ends);
        let path = align_in_band(subject, core.clone(), read, scoring, band, ends, workspace);
        let proved = path.as_ref().is_some_and(|path| {
            let beyond = m - (path.subject_end - path.subject_start);
            scoring.cost_of(&path.ops, beyond) <= allowed
        });
        if proved || band.is_whole(m, n) {
            return path;
        }
        allowed = allowed.saturating_mul(2);
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Small deterministic generator, so that failures can be repeated.
    pub(crate) struct Dice(pub(crate) u64);

    impl Dice {
        pub(crate) fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        pub(crate) fn below(&mut self, limit: usize) -> usize {
            (self.next() % limit as u64) as usize
        }

        pub(crate) fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }

        pub(crate) fn sequence(&mut self, length: usize) -> Vec<u8> {
            (0..length).map(|_| self.base()).collect()
        }

        /// `sequence` with substitutions, insertions and deletions.
        pub(crate) fn mutated(&mut self, sequence: &[u8], changes: usize) -> Vec<u8> {
            let mut text = sequence.to_vec();
            for _ in 0..changes {
                if text.is_empty() {
                    break;
                }
                let at = self.below(text.len());
                match self.below(3) {
                    0 => text[at] = self.base(),
                    1 => text.insert(at, self.base()),
                    _ => {
                        text.remove(at);
                    }
                }
            }
            text
        }
    }

    /// What the rules single out, as far as numbers tell: the cost, the
    /// end in the subject and in the read, the bases of the subject
    /// before the read, the pairs with a base that was not read, and the
    /// score.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub(crate) struct Singled {
        pub(crate) cost: i64,
        pub(crate) subject_end: usize,
        pub(crate) read_end: usize,
        pub(crate) before: usize,
        pub(crate) unread: usize,
        pub(crate) score: i64,
    }

    /// The alignment the rules single out among those that start on the
    /// diagonals `starts`.
    pub(crate) fn reference(
        subject: &[u8],
        read: &[u8],
        scoring: &Scoring,
        ends: Ends,
        starts: (isize, isize),
    ) -> Option<Singled> {
        let whole = 0..subject.len();
        let (singled, _) = reference_between(subject, &whole, read, scoring, ends, starts)?;
        Some(singled)
    }

    /// The differences of an alignment and the bases of the read outside
    /// the bases `core` of the subject. A base in addition right at an end
    /// of the core is not outside.
    fn in_flanks(path: &Path, core: &Range<usize>) -> (i64, i64) {
        let mut i = path.subject_start;
        let (mut differences, mut bases) = (0, 0);
        for op in &path.ops {
            let outside = match op {
                Op::Insertion => i < core.start || i > core.end,
                _ => !core.contains(&i),
            };
            differences += i64::from(outside && op.is_difference());
            bases += i64::from(outside && *op != Op::Deletion);
            i += usize::from(*op != Op::Insertion);
        }
        (differences, bases)
    }

    /// The cost, the differences in the flanks, the score (negated), the
    /// bases of the read in the flanks, the bases before the read and the
    /// unread pairs of a way: the smaller, the better.
    type Way = (i64, i64, i64, i64, i64, i64);

    /// The alignment the rules single out for a subject with the core
    /// `core`, and what it leaves to the flanks ([`in_flanks`]), by the
    /// plain programme over every cell.
    fn reference_between(
        subject: &[u8],
        core: &Range<usize>,
        read: &[u8],
        scoring: &Scoring,
        ends: Ends,
        starts: (isize, isize),
    ) -> Option<(Singled, (i64, i64))> {
        const NONE: Way = (i64::MAX / 4, 0, 0, 0, 0, 0);
        let (m, n) = (subject.len(), read.len());
        let overhang = ends == Ends::ReadMayEndInside;
        let difference = scoring.difference_cost();
        let beyond = scoring.beyond_cost();
        let open = i64::from(scoring.gap_open);
        let extend = i64::from(scoring.gap_extend);
        let may_start = |diagonal: isize| (starts.0..=starts.1).contains(&diagonal);
        // A step: its cost, its score (negated), whether it is a flank's,
        // the bases of the read it takes, the pairs with an unread base.
        let plus = |way: Way, cost: i64, penalty: i64, flank: bool, base: i64, unread: i64| {
            if way.0 >= NONE.0 {
                return NONE;
            }
            let flank = i64::from(flank);
            (
                way.0 + cost,
                way.1 + flank * i64::from(cost > 0),
                way.2 + penalty,
                way.3 + flank * base,
                way.4,
                way.5 + unread,
            )
        };
        let mut best = vec![vec![NONE; n + 1]; m + 1];
        let mut deleted = vec![vec![NONE; n + 1]; m + 1];
        let mut inserted = vec![vec![NONE; n + 1]; m + 1];
        for (j, start) in best[0].iter_mut().enumerate() {
            if may_start(j as isize) {
                *start = (0, 0, 0, 0, 0, 0);
            }
        }
        for i in 1..=m {
            // Whether the `i`th base, and the gap after it, are a flank's.
            let (base, gap) = (!core.contains(&(i - 1)), i < core.start || i > core.end);
            for j in 0..=n {
                let opened = plus(best[i - 1][j], difference, open + extend, base, 0, 0);
                let extended = plus(deleted[i - 1][j], difference, extend, base, 0, 0);
                deleted[i][j] = opened.min(extended);
                let mut way = deleted[i][j];
                if j == 0 {
                    if overhang && i < m && may_start(-(i as isize)) {
                        way = way.min((beyond * i as i64, 0, 0, 0, i as i64, 0));
                    }
                } else {
                    let opened = plus(best[i][j - 1], difference, open + extend, gap, 1, 0);
                    let extended = plus(inserted[i][j - 1], difference, extend, gap, 1, 0);
                    inserted[i][j] = opened.min(extended);
                    let pair = best[i - 1][j - 1];
                    let pair = match same_base(subject[i - 1], read[j - 1]) {
                        Some(true) => plus(pair, 0, -i64::from(scoring.matched), base, 1, 0),
                        Some(false) => {
                            let penalty = -i64::from(scoring.mismatched);
                            plus(pair, difference, penalty, base, 1, 0)
                        }
                        None => plus(pair, 0, 0, base, 1, 1),
                    };
                    way = way.min(inserted[i][j]).min(pair);
                }
                best[i][j] = way;
            }
        }
        // The least cost, then the best score, on the lowest diagonal: the
        // ends of the whole subject from left to right, then those beyond
        // the read from the one that leaves the fewest bases there.
        let mut ends_in_order: Vec<(usize, usize)> = (0..=n).map(|j| (m, j)).collect();
        if overhang {
            ends_in_order.extend((1..m).rev().map(|i| (i, n)));
        }
        let mut singled: Option<(Singled, (i64, i64))> = None;
        for (i, j) in ends_in_order {
            let way = best[i][j];
            if way.0 >= NONE.0 {
                continue;
            }
            let cost = way.0 + beyond * (m - i) as i64;
            let better = singled.is_none_or(|(held, (differences, bases))| {
                (cost, way.1, way.2, way.3) < (held.cost, differences, -held.score, bases)
            });
            if better {
                let found = Singled {
                    cost,
                    subject_end: i,
                    read_end: j,
                    before: way.4 as usize,
                    unread: way.5 as usize,
                    score: -way.2,
                };
                singled = Some((found, (way.1, way.3)));
            }
        }
        singled
    }

    /// The same numbers of an alignment.
    pub(crate) fn singled_of(path: &Path, length: usize, scoring: &Scoring) -> Singled {
        let beyond = length - (path.subject_end - path.subject_start);
        Singled {
            cost: scoring.cost_of(&path.ops, beyond),
            subject_end: path.subject_end,
            read_end: path.read_end,
            before: path.subject_start,
            unread: path.unread(),
            score: i64::from(path.score),
        }
    }

    /// Score of the columns of `path`, counted independently.
    fn rescored(path: &Path, scoring: &Scoring) -> i32 {
        let pairs =
            path.matches() as i32 * scoring.matched + path.mismatches() as i32 * scoring.mismatched;
        pairs
            - path.gap_openings() as i32 * scoring.gap_open
            - path.gap_bases() as i32 * scoring.gap_extend
    }

    pub(crate) fn check_consistency(path: &Path, subject: &[u8], read: &[u8], scoring: &Scoring) {
        let pairs = path.matches() + path.mismatches() + path.unread();
        let on_subject = pairs + path.count(Op::Deletion);
        let on_read = pairs + path.count(Op::Insertion);
        assert_eq!(path.subject_end - path.subject_start, on_subject);
        assert_eq!(path.read_end - path.read_start, on_read);
        assert_eq!(rescored(path, scoring), path.score);
        // Bases of the subject are left out only beyond the read.
        assert!(path.subject_start == 0 || path.read_start == 0);
        assert!(path.subject_end == subject.len() || path.read_end == read.len());
        // Every column says the truth about its two bases.
        let (mut i, mut j) = (path.subject_start, path.read_start);
        for op in &path.ops {
            let unread = |base: u8| base.eq_ignore_ascii_case(&b'N');
            match op {
                Op::Match => {
                    assert!(subject[i].eq_ignore_ascii_case(&read[j]) && !unread(subject[i]))
                }
                Op::Mismatch => assert!(
                    !subject[i].eq_ignore_ascii_case(&read[j])
                        && !unread(subject[i])
                        && !unread(read[j])
                ),
                Op::Unread => assert!(unread(subject[i]) || unread(read[j])),
                Op::Insertion | Op::Deletion => {}
            }
            i += usize::from(*op != Op::Insertion);
            j += usize::from(*op != Op::Deletion);
        }
        // A base of the read is never left without a partner before the
        // first base of the subject or after the last one. (Where the
        // subject starts before the read, its first bases lie beyond it.)
        if path.subject_start == 0 {
            assert_ne!(path.ops.first(), Some(&Op::Insertion));
        }
        if path.subject_end == subject.len() {
            assert_ne!(path.ops.last(), Some(&Op::Insertion));
        }
    }

    fn whole(subject: &[u8], read: &[u8], ends: Ends) -> Path {
        whole_with(subject, read, &Scoring::default(), ends)
    }

    fn whole_with(subject: &[u8], read: &[u8], scoring: &Scoring, ends: Ends) -> Path {
        let band = Band::whole(subject.len(), read.len());
        let mut workspace = Workspace::default();
        align(subject, read, scoring, band, ends, &mut workspace).unwrap()
    }

    #[test]
    fn an_allele_inside_a_read_is_found_with_its_position() {
        let subject = b"GATTACAGATTACA";
        let read = b"CCCCCGATTACAGATTACATTTTT";
        let path = whole(subject, read, Ends::SubjectInsideRead);
        assert_eq!((path.read_start, path.read_end), (5, 19));
        assert_eq!((path.subject_start, path.subject_end), (0, 14));
        assert_eq!(path.cigar(), "14=");
        assert_eq!(path.score, 28);
        assert_eq!(path.differences(), 0);
    }

    #[test]
    fn a_difference_at_the_end_of_the_allele_is_reported_not_clipped() {
        let subject = b"GATTACAGATTACC";
        let read = b"CCCCCGATTACAGATTACATTTTT";
        let path = whole(subject, read, Ends::ReadMayEndInside);
        assert_eq!(path.cigar(), "13=1X");
        assert_eq!((path.subject_start, path.subject_end), (0, 14));
        assert_eq!(path.mismatches(), 1);
    }

    #[test]
    fn gaps_are_placed_and_counted() {
        let subject = b"ACGTACGTTTGGCCAAGGTTACGATCGA";
        //                         deletion of GG, insertion of T
        let read = b"TTTTACGTACGTTTCCAAGGTTACTGATCGATTTT";
        let path = whole(subject, read, Ends::SubjectInsideRead);
        assert_eq!(path.cigar(), "10=2D10=1I6=");
        assert_eq!(path.gap_openings(), 2);
        assert_eq!(path.gap_bases(), 3);
    }

    #[test]
    fn a_read_that_ends_inside_the_allele_aligns_only_when_allowed() {
        let subject = b"ACGGTCATTGCAGGCTTAACGTTAGC";
        let read = b"TTTTTACGGTCATTGCAGG";
        let hanging = whole(subject, read, Ends::ReadMayEndInside);
        assert_eq!((hanging.subject_start, hanging.subject_end), (0, 14));
        assert_eq!((hanging.read_start, hanging.read_end), (5, 19));
        assert_eq!(hanging.cigar(), "14=");
        // Not allowed: the twelve bases the read lacks are differences.
        let inside = whole(subject, read, Ends::SubjectInsideRead);
        assert_eq!((inside.subject_start, inside.subject_end), (0, 26));
        assert_eq!(inside.differences(), 12);

        // The other end: the read starts inside the subject.
        let read = b"TTAACGTTAGCAAAAA";
        let hanging = whole(subject, read, Ends::ReadMayEndInside);
        assert_eq!((hanging.subject_start, hanging.subject_end), (15, 26));
        assert_eq!((hanging.read_start, hanging.read_end), (0, 11));
    }

    #[test]
    fn a_base_that_was_not_read_is_neither_equal_nor_different() {
        // In the read, in the subject, in both.
        for (subject, read) in [
            (&b"ACGTAACGT"[..], &b"ACGTNACGT"[..]),
            (b"ACGTNACGT", b"ACGTAACGT"),
            (b"ACGTNACGT", b"ACGTNACGT"),
        ] {
            let path = whole(subject, read, Ends::SubjectInsideRead);
            assert_eq!(path.cigar(), "4=1M4=");
            assert_eq!(
                (path.matches(), path.unread(), path.differences()),
                (8, 1, 0)
            );
            // Eight pairs of equal bases; the ninth pair scores nothing.
            assert_eq!(path.score, 16);
            assert_eq!(Scoring::default().cost_of(&path.ops, 0), 0);
            assert_eq!(path.compared(), 8);
        }
        // Any other letter that is no base is a letter like the others:
        // equal to itself, different from the rest.
        let path = whole(b"ACGTRACGT", b"ACGTRACGT", Ends::SubjectInsideRead);
        assert_eq!(path.cigar(), "9=");
        let path = whole(b"ACGTRACGT", b"ACGTAACGT", Ends::SubjectInsideRead);
        assert_eq!(path.cigar(), "4=1X4=");
        // A base in a gap is a difference whatever it is.
        let path = whole(
            b"ACGTACGNTTGGCCAAGG",
            b"ACGTACGTTGGCCAAGG",
            Ends::SubjectInsideRead,
        );
        assert_eq!((path.differences(), path.gap_bases()), (1, 1));
    }

    #[test]
    fn of_two_ways_that_cost_the_same_the_better_score_is_taken() {
        // The read holds two bases more than the subject: an N before
        // three T and a G after them. Both can be left without a partner:
        // two gaps of one base, score 15 * 2 - 2 * 7 = 16. Or the N is
        // paired with the first T and the last T and the G are left over
        // together: one gap of two bases, score 14 * 2 - 9 = 19. Two
        // differences either way; the bases of the gap lie together.
        let path = whole(
            b"ACGTACGTTTCACCA",
            b"ACGTACGNTTTGCACCA",
            Ends::SubjectInsideRead,
        );
        assert_eq!((path.differences(), path.unread()), (2, 1));
        assert_eq!(path.cigar(), "7=1M2=2I5=");
        assert_eq!(path.score, 19);
        // The read lacks one of the three G of the subject, and has an N
        // in place of the next base: which G is left out costs and scores
        // the same, so the gap comes first.
        let path = whole(
            b"ACGTACGGGTTCACCA",
            b"ACGTACGNTTCACCA",
            Ends::SubjectInsideRead,
        );
        assert_eq!((path.differences(), path.unread()), (1, 1));
        assert_eq!(path.cigar(), "6=1D1=1M7=");
    }

    const SCORINGS: [Scoring; 4] = [
        Scoring {
            matched: 2,
            mismatched: -3,
            gap_open: 5,
            gap_extend: 2,
        },
        Scoring {
            matched: 1,
            mismatched: -2,
            gap_open: 0,
            gap_extend: 2,
        },
        Scoring {
            matched: 5,
            mismatched: -4,
            gap_open: 10,
            gap_extend: 1,
        },
        Scoring {
            matched: 4,
            mismatched: -2,
            gap_open: 3,
            gap_extend: 3,
        },
    ];

    /// Related reads, unrelated reads, reads cut short at either end and
    /// reads with bases that were not read.
    pub(crate) fn some_read(dice: &mut Dice, subject: &[u8], round: usize) -> Vec<u8> {
        let mut read = match round % 5 {
            0 => {
                let length = 1 + dice.below(80);
                dice.sequence(length)
            }
            1 => {
                let cut = dice.below(subject.len());
                let mut read = dice.sequence(10);
                read.extend_from_slice(&subject[..=cut]);
                read
            }
            2 => {
                let cut = dice.below(subject.len());
                let changes = dice.below(4);
                let mut read = dice.mutated(&subject[cut..], changes);
                read.extend(dice.sequence(12));
                read
            }
            _ => {
                let changes = dice.below(6);
                let core = dice.mutated(subject, changes);
                let (before, after) = (dice.below(30), dice.below(30));
                let mut read = dice.sequence(before);
                read.extend_from_slice(&core);
                read.extend(dice.sequence(after));
                read
            }
        };
        if round.is_multiple_of(3) && !read.is_empty() {
            for _ in 0..1 + dice.below(3) {
                let at = dice.below(read.len());
                read[at] = b'N';
            }
        }
        read
    }

    #[test]
    fn the_alignment_is_the_one_the_rules_single_out() {
        let mut dice = Dice(0x9E37_79B9_7F4A_7C15);
        let mut workspace = Workspace::default();
        for round in 0..1200 {
            let scoring = SCORINGS[round % SCORINGS.len()];
            let subject_length = 1 + dice.below(60);
            let mut subject = dice.sequence(subject_length);
            if round % 7 == 0 {
                let at = dice.below(subject.len());
                subject[at] = b'N';
            }
            let read = some_read(&mut dice, &subject, round);
            if read.is_empty() {
                continue;
            }
            let (m, n) = (subject.len() as isize, read.len() as isize);
            // Every start, or some of them.
            let starts = match round % 4 {
                0 | 1 => (-m, n),
                2 => {
                    let low = dice.below(50) as isize - 25;
                    (low, low + dice.below(15) as isize)
                }
                _ => (dice.below(30) as isize - 45, n),
            };
            for ends in [Ends::SubjectInsideRead, Ends::ReadMayEndInside] {
                let expected = reference(&subject, &read, &scoring, ends, starts);
                let band = Band {
                    starts,
                    cells: (-m, n),
                };
                let path = align(&subject, &read, &scoring, band, ends, &mut workspace);
                let found = path
                    .as_ref()
                    .map(|path| singled_of(path, subject.len(), &scoring));
                assert_eq!(
                    found,
                    expected,
                    "round {round}, {ends:?}, starts {starts:?}: {} on {}",
                    String::from_utf8_lossy(&subject),
                    String::from_utf8_lossy(&read)
                );
                if let Some(path) = path {
                    check_consistency(&path, &subject, &read, &scoring);
                    let start = path.read_start as isize - path.subject_start as isize;
                    assert!((starts.0..=starts.1).contains(&start));
                }
            }
        }
    }

    #[test]
    fn the_fewest_differences_come_before_the_best_score() {
        // The read lacks two bases of the subject, eight bases apart.
        // Two gaps of one base are two differences. One gap of two bases
        // and the bases between the two places laid one further would
        // score no worse with these scores, with more differences.
        let subject = b"ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGT";
        let read = b"TTTTACGGTCATTGAGGCTTAAGTTAGCCATGCAAGTTTTT";
        let scoring = Scoring::default();
        let path = whole(subject, read, Ends::SubjectInsideRead);
        assert_eq!(path.differences(), 2, "{}", path.cigar());
        assert_eq!(path.gap_openings(), 2);
        check_consistency(&path, subject, read, &scoring);

        // A read that has nothing to do with the subject is aligned too,
        // with all its differences: the caller judges them.
        let path = whole(b"AAAA", b"CCCC", Ends::SubjectInsideRead);
        assert_eq!((path.cigar().as_str(), path.score), ("4X", -12));
    }

    #[test]
    fn bases_beyond_the_read_cost_less_than_differences() {
        let scoring = Scoring::default();
        let subject = b"ACGGTCATTGCAGGCTTAACGTTAGC";
        let cost_of = |path: &Path| singled_of(path, subject.len(), &scoring).cost;
        let align_to = |read: &[u8]| whole(subject, read, Ends::ReadMayEndInside);
        // The read ends three bases before the subject does: 3 * 2.
        let path = align_to(b"TTTTTACGGTCATTGCAGGCTTAACGTT");
        assert_eq!(path.cigar(), "23=");
        assert_eq!(cost_of(&path), 6);
        // Its last base differs from the subject: the mismatch is shown
        // and counted, 5 + 3 * 2. A base of the read is never skipped
        // to hide it.
        let path = align_to(b"TTTTTACGGTCATTGCAGGCTTAACGTC");
        assert_eq!(path.cigar(), "22=1X");
        assert_eq!(cost_of(&path), 11);
        // Where the read goes on, nothing of the subject is left out:
        // its last four bases are compared with what the read holds.
        let path = align_to(b"TTTTTACGGTCATTGCAGGCTTAACGTAAAAAAA");
        assert_eq!((path.subject_start, path.subject_end), (0, subject.len()));
        assert_eq!(path.cigar(), "22=1X1=2X");
    }

    #[test]
    fn the_end_inside_the_read_is_taken_where_it_costs_no_more() {
        // A difference costs 4 with these scores and a base beyond the
        // read 2. The read holds the subject with one mismatch (4), and
        // at its very end the subject once more without its last two
        // bases (2 * 2 = 4). The cost is the same: the subject that lies
        // whole in the read is the alignment.
        let scoring = Scoring {
            matched: 2,
            mismatched: -2,
            gap_open: 1,
            gap_extend: 1,
        };
        let subject = b"ACGGTCATTGCAGGCTTAACGTTAGC";
        let mut read = subject.to_vec();
        read[10] = b'A';
        read.extend_from_slice(&subject[..24]);
        let band = Band::whole(subject.len(), read.len());
        let ends = Ends::ReadMayEndInside;
        let mut workspace = Workspace::default();
        let path = align(subject, &read, &scoring, band, ends, &mut workspace).unwrap();
        assert_eq!((path.subject_start, path.subject_end), (0, 26));
        assert_eq!((path.read_start, path.read_end), (0, 26));
        assert_eq!(path.cigar(), "10=1X15=");
        // With a second mismatch the copy at the end is nearer.
        read[20] = b'A';
        let path = align(subject, &read, &scoring, band, ends, &mut workspace).unwrap();
        assert_eq!((path.subject_start, path.subject_end), (0, 24));
        assert_eq!((path.read_start, path.read_end), (26, 50));
        assert_eq!(path.cigar(), "24=");
    }

    #[test]
    fn a_band_that_holds_the_alignment_finds_it() {
        // Whatever band holds the diagonals the alignment runs on gives
        // the same alignment as the whole table.
        let mut dice = Dice(0x2545_F491_4F6C_DD1D);
        let mut workspace = Workspace::default();
        for round in 0..300 {
            let scoring = SCORINGS[round % SCORINGS.len()];
            let length = 40 + dice.below(200);
            let subject = dice.sequence(length);
            let read = some_read(&mut dice, &subject, round);
            if read.is_empty() {
                continue;
            }
            for ends in [Ends::SubjectInsideRead, Ends::ReadMayEndInside] {
                let all = Band::whole(subject.len(), read.len());
                let whole = align(&subject, &read, &scoring, all, ends, &mut workspace).unwrap();
                // The diagonals of the alignment, from its start to its
                // end.
                let mut diagonal = whole.read_start as isize - whole.subject_start as isize;
                let (mut low, mut high) = (diagonal, diagonal);
                for op in &whole.ops {
                    match op {
                        Op::Insertion => diagonal += 1,
                        Op::Deletion => diagonal -= 1,
                        _ => {}
                    }
                    low = low.min(diagonal);
                    high = high.max(diagonal);
                }
                let slack = dice.below(3) as isize;
                let band = Band {
                    starts: all.starts,
                    cells: (low - slack, high + slack),
                };
                let banded = align(&subject, &read, &scoring, band, ends, &mut workspace).unwrap();
                assert_eq!(banded.ops, whole.ops, "round {round}, {ends:?}");
                assert_eq!(
                    (banded.subject_start, banded.read_start, banded.score),
                    (whole.subject_start, whole.read_start, whole.score)
                );
            }
        }
    }

    #[test]
    fn an_alignment_starts_only_where_it_may() {
        let subject = b"GATTACAGATTACA";
        let read = b"CCCCCGATTACAGATTACATTTTT";
        let scoring = Scoring::default();
        let mut workspace = Workspace::default();
        let all = Band::whole(subject.len(), read.len());
        // The subject lies on diagonal 5. From diagonal 7 it is reached
        // with two bases of the subject without a partner.
        let band = Band {
            starts: (7, 9),
            cells: all.cells,
        };
        let path = align(
            subject,
            read,
            &scoring,
            band,
            Ends::SubjectInsideRead,
            &mut workspace,
        )
        .unwrap();
        assert_eq!(path.read_start, 7);
        assert_eq!(path.differences(), 2, "{}", path.cigar());
        // No start, no alignment.
        let band = Band {
            starts: (40, 50),
            cells: all.cells,
        };
        assert_eq!(
            align(
                subject,
                read,
                &scoring,
                band,
                Ends::SubjectInsideRead,
                &mut workspace
            ),
            None
        );
    }

    #[test]
    fn what_differs_beside_a_core_is_the_core_s() {
        let mut dice = Dice(0x5EED_C0DE_0001);
        let mut workspace = Workspace::default();
        let mut decided_by_the_flanks = 0;
        for round in 0..3000 {
            let scoring = SCORINGS[round % SCORINGS.len()];
            let subject_length = 1 + dice.below(50);
            // Few letters: many layouts cost the same.
            let letters = 2 + round % 3;
            let subject: Vec<u8> = (0..subject_length)
                .map(|_| b"ACGT"[dice.below(letters)])
                .collect();
            let read = some_read(&mut dice, &subject, round);
            if read.is_empty() {
                continue;
            }
            let start = dice.below(subject.len());
            let core = start..start + 1 + dice.below(subject.len() - start);
            let starts = (-(subject.len() as isize), read.len() as isize);
            for ends in [Ends::SubjectInsideRead, Ends::ReadMayEndInside] {
                let expected =
                    reference_between(&subject, &core, &read, &scoring, ends, starts).unwrap();
                let path = align_core_between_flanks(
                    &subject,
                    core.clone(),
                    &read,
                    &scoring,
                    ends,
                    &mut workspace,
                )
                .unwrap();
                let shown = format!(
                    "round {round}, {ends:?}, core {core:?}: {} on {}",
                    String::from_utf8_lossy(&subject),
                    String::from_utf8_lossy(&read)
                );
                check_consistency(&path, &subject, &read, &scoring);
                let found = singled_of(&path, subject.len(), &scoring);
                let left_to_flanks = in_flanks(&path, &core);
                assert_eq!((found, left_to_flanks), expected, "{shown}");
                // Without the rule for the flanks another layout is often
                // the alignment.
                let plain = whole_with(&subject, &read, &scoring, ends);
                decided_by_the_flanks += usize::from(in_flanks(&plain, &core).0 > left_to_flanks.0);
            }
        }
        assert!(decided_by_the_flanks > 100, "{decided_by_the_flanks}");
    }

    #[test]
    fn an_alignment_is_found_however_far_from_the_diagonal_it_lies() {
        // The read lacks 60 bases of the subject, or holds 60 others.
        let mut dice = Dice(7);
        let subject = dice.sequence(400);
        let mut fewer = subject[..180].to_vec();
        fewer.extend_from_slice(&subject[240..]);
        let mut more = subject[..180].to_vec();
        more.extend(dice.sequence(60));
        more.extend_from_slice(&subject[180..]);
        for read in [fewer, more] {
            let path = align_core_between_flanks(
                &subject,
                20..380,
                &read,
                &Scoring::default(),
                Ends::ReadMayEndInside,
                &mut Workspace::default(),
            )
            .unwrap();
            assert_eq!(path, whole(&subject, &read, Ends::ReadMayEndInside));
            assert_eq!((path.gap_openings(), path.differences()), (1, 60));
        }
    }

    #[test]
    fn scores_are_kept_small() {
        assert!(Scoring::default().is_valid());
        let scoring = |matched, mismatched, gap_open, gap_extend| Scoring {
            matched,
            mismatched,
            gap_open,
            gap_extend,
        };
        assert!(scoring(1000, -1000, 1000, 1000).is_valid());
        assert!(scoring(1, -1, 0, 1).is_valid());
        assert!(!scoring(1001, -3, 5, 2).is_valid());
        assert!(!scoring(2, -1001, 5, 2).is_valid());
        assert!(!scoring(2, -3, 1001, 2).is_valid());
        assert!(!scoring(2, -3, 5, 1001).is_valid());
        assert!(!scoring(0, -3, 5, 2).is_valid());
        assert!(!scoring(2, 0, 5, 2).is_valid());
        assert!(!scoring(2, -3, -1, 2).is_valid());
        assert!(!scoring(2, -3, 5, 0).is_valid());
        // The score of a long alignment is a number that can be held.
        let ops = vec![Op::Match; 3_000_000];
        assert_eq!(scoring(1000, -1, 0, 1).score_of(&ops), i32::MAX);
        assert_eq!(scoring(2, -1, 0, 1).score_of(&ops), 6_000_000);
    }

    #[test]
    fn empty_sequences_give_no_alignment() {
        let mut workspace = Workspace::default();
        let scoring = Scoring::default();
        let band = Band::whole(4, 4);
        let ends = Ends::SubjectInsideRead;
        assert!(align(b"", b"ACGT", &scoring, band, ends, &mut workspace).is_none());
        assert!(align(b"ACGT", b"", &scoring, band, ends, &mut workspace).is_none());
    }
}
