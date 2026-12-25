//! Tests of the alignment: against a plain programme that goes through
//! every layout, and on sequences whose alignment is known.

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
