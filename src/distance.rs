//! Edit and Hamming distances on byte strings.

/// Levenshtein distance (unit cost substitutions, insertions, deletions).
pub fn levenshtein(a: &[u8], b: &[u8]) -> usize {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let mut row: Vec<usize> = (0..=short.len()).collect();
    for (j, &lc) in long.iter().enumerate() {
        let mut diagonal = row[0];
        row[0] = j + 1;
        for (i, &sc) in short.iter().enumerate() {
            let substitution = diagonal + usize::from(sc != lc);
            diagonal = row[i + 1];
            row[i + 1] = substitution.min(row[i] + 1).min(diagonal + 1);
        }
    }
    row[short.len()]
}

/// [`levenshtein`] where only small distances matter: `None` if `a` and
/// `b` are more than `limit` apart. Only the cells within `limit` of the
/// diagonal are filled, so the cost grows with `limit`, not with the
/// product of the lengths.
pub fn levenshtein_within(a: &[u8], b: &[u8], limit: usize) -> Option<usize> {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if long.len() - short.len() > limit {
        return None;
    }
    if limit >= long.len() {
        let distance = levenshtein(a, b);
        return (distance <= limit).then_some(distance);
    }
    const FAR: usize = usize::MAX / 2;
    let (m, n) = (short.len(), long.len());
    // `row[i]`: distance between the first `i` bases of `short` and the
    // first `j` of `long`; cells off the band are `FAR`.
    let mut row: Vec<usize> = (0..=m).map(|i| if i <= limit { i } else { FAR }).collect();
    for j in 1..=n {
        let first = j.saturating_sub(limit);
        let last = (j + limit).min(m);
        if first > last {
            return None;
        }
        let mut diagonal = if first == 0 { row[0] } else { row[first - 1] };
        let mut left = FAR;
        if first == 0 {
            row[0] = j;
            left = j;
        } else {
            row[first - 1] = FAR;
        }
        let mut least = left;
        for i in first.max(1)..=last {
            let substitution = diagonal + usize::from(short[i - 1] != long[j - 1]);
            diagonal = row[i];
            let cell = substitution.min(left + 1).min(diagonal + 1);
            row[i] = cell;
            left = cell;
            least = least.min(cell);
        }
        if last < m {
            row[last + 1] = FAR;
        }
        if least > limit {
            return None;
        }
    }
    (row[m] <= limit).then_some(row[m])
}

/// Number of mismatching positions; `None` when the lengths differ.
pub fn hamming(a: &[u8], b: &[u8]) -> Option<usize> {
    (a.len() == b.len()).then(|| a.iter().zip(b).filter(|(x, y)| x != y).count())
}

/// One place where a sequence differs from a reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Difference {
    /// The base at `position` of the reference (counted from 1) is another.
    Substitution { position: usize, from: u8, to: u8 },
    /// The bases of the reference from `position` on are missing.
    Deletion { position: usize, bases: Vec<u8> },
    /// Bases stand after `position` of the reference that it does not have
    /// (0: before its first base).
    Insertion { after: usize, bases: Vec<u8> },
}

impl Difference {
    /// How many bases are substituted, missing or added: what the
    /// difference counts in [`levenshtein`].
    pub fn bases(&self) -> usize {
        match self {
            Difference::Substitution { .. } => 1,
            Difference::Deletion { bases, .. } | Difference::Insertion { bases, .. } => bases.len(),
        }
    }
}

/// Written as variants are in the literature: `152C>T`, `152delC`,
/// `152_154delCAG`, `152_153insAA`.
impl std::fmt::Display for Difference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let text = |bases: &[u8]| String::from_utf8_lossy(bases).into_owned();
        match self {
            Difference::Substitution { position, from, to } => {
                write!(f, "{position}{}>{}", *from as char, *to as char)
            }
            Difference::Deletion { position, bases } if bases.len() == 1 => {
                write!(f, "{position}del{}", text(bases))
            }
            Difference::Deletion { position, bases } => write!(
                f,
                "{position}_{}del{}",
                position + bases.len() - 1,
                text(bases)
            ),
            Difference::Insertion { after, bases } => {
                write!(f, "{after}_{}ins{}", after + 1, text(bases))
            }
        }
    }
}

/// Where `other` differs from `reference`, laid end to end so that as few
/// bases as possible differ: the bases counted by [`levenshtein`], with
/// their places in the reference, from its first base to its last.
///
/// Many layouts differ in the same number of bases. Of these the one
/// with the fewest differences is listed: neighbouring missing or added
/// bases are one difference, and bases added or lost in one piece are
/// never written as two pieces with a base that agrees between them.
/// Where layouts still cost the same, a substitution is preferred to a
/// gap, so that a single changed base reads as one, and a gap in a
/// repeat lies at the first place it can.
pub fn differences(reference: &[u8], other: &[u8]) -> Vec<Difference> {
    if reference == other {
        return Vec::new();
    }
    let (a, b) = (reference, other);
    // One number holds the three things a layout is judged by, the most
    // important in the highest digits: its bases, its differences, its
    // gaps. No sequence is long enough for one to spill into the next.
    const GAP: u64 = 1;
    const DIFFERENCE: u64 = 1 << 20;
    const BASE: u64 = 1 << 40;
    const NEVER: u64 = u64::MAX / 4;
    const SUBSTITUTION: u64 = BASE + DIFFERENCE;
    const OPEN: u64 = BASE + DIFFERENCE + GAP;
    const EXTEND: u64 = BASE;
    // The least cost of laying the first `i` bases of the reference
    // against the first `j` of the other, by what the layout ends with:
    // a pair of bases, a base the other lacks, a base it adds.
    const PAIR: usize = 0;
    const LACKS: usize = 1;
    const ADDS: usize = 2;
    let width = b.len() + 1;
    let at = |i: usize, j: usize| i * width + j;
    let mut cost = [
        vec![NEVER; (a.len() + 1) * width],
        vec![NEVER; (a.len() + 1) * width],
        vec![NEVER; (a.len() + 1) * width],
    ];
    cost[PAIR][at(0, 0)] = 0;
    for i in 1..=a.len() {
        cost[LACKS][at(i, 0)] = OPEN + (i as u64 - 1) * EXTEND;
    }
    for j in 1..=b.len() {
        cost[ADDS][at(0, j)] = OPEN + (j as u64 - 1) * EXTEND;
    }
    let least = |cost: &[Vec<u64>; 3], cell: usize| {
        cost[PAIR][cell]
            .min(cost[LACKS][cell])
            .min(cost[ADDS][cell])
    };
    for i in 1..=a.len() {
        for j in 1..=b.len() {
            let pair = if a[i - 1] == b[j - 1] {
                0
            } else {
                SUBSTITUTION
            };
            cost[PAIR][at(i, j)] = least(&cost, at(i - 1, j - 1)) + pair;
            let above = at(i - 1, j);
            cost[LACKS][at(i, j)] =
                (cost[LACKS][above] + EXTEND).min(cost[PAIR][above].min(cost[ADDS][above]) + OPEN);
            let left = at(i, j - 1);
            cost[ADDS][at(i, j)] =
                (cost[ADDS][left] + EXTEND).min(cost[PAIR][left].min(cost[LACKS][left]) + OPEN);
        }
    }
    // Back from the end, so the differences come out last first. Of
    // layouts that cost the same, a pair of bases is taken first: that
    // moves a gap towards the start of the reference.
    let first_with = |cost: &[Vec<u64>; 3], cell: usize, wanted: u64| {
        [PAIR, LACKS, ADDS]
            .into_iter()
            .find(|&kind| cost[kind][cell] == wanted)
            .expect("a layout has a layout before it")
    };
    let (mut i, mut j) = (a.len(), b.len());
    let mut kind = first_with(&cost, at(i, j), least(&cost, at(i, j)));
    // Whether the gap being listed goes on: the base before it belongs
    // to the same missing or added piece.
    let mut goes_on = false;
    let mut found: Vec<Difference> = Vec::new();
    while i > 0 || j > 0 {
        let here = cost[kind][at(i, j)];
        match kind {
            PAIR => {
                i -= 1;
                j -= 1;
                let pair = if a[i] == b[j] { 0 } else { SUBSTITUTION };
                if a[i] != b[j] {
                    found.push(Difference::Substitution {
                        position: i + 1,
                        from: a[i],
                        to: b[j],
                    });
                }
                kind = first_with(&cost, at(i, j), here - pair);
                goes_on = false;
            }
            LACKS => {
                i -= 1;
                match found.last_mut() {
                    Some(Difference::Deletion { position, bases }) if goes_on => {
                        *position = i + 1;
                        bases.insert(0, a[i]);
                    }
                    _ => found.push(Difference::Deletion {
                        position: i + 1,
                        bases: vec![a[i]],
                    }),
                }
                let before = at(i, j);
                goes_on = cost[PAIR][before].min(cost[ADDS][before]) + OPEN != here;
                kind = if goes_on {
                    LACKS
                } else if cost[PAIR][before] + OPEN == here {
                    PAIR
                } else {
                    ADDS
                };
            }
            _ => {
                j -= 1;
                match found.last_mut() {
                    Some(Difference::Insertion { bases, .. }) if goes_on => {
                        bases.insert(0, b[j]);
                    }
                    _ => found.push(Difference::Insertion {
                        after: i,
                        bases: vec![b[j]],
                    }),
                }
                let before = at(i, j);
                goes_on = cost[PAIR][before].min(cost[LACKS][before]) + OPEN != here;
                kind = if goes_on {
                    ADDS
                } else if cost[PAIR][before] + OPEN == here {
                    PAIR
                } else {
                    LACKS
                };
            }
        }
    }
    found.reverse();
    found
}

/// The differences as one text, `;` between them; empty when there are none.
pub fn differences_text(reference: &[u8], other: &[u8]) -> String {
    differences(reference, other)
        .iter()
        .map(Difference::to_string)
        .collect::<Vec<_>>()
        .join(";")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_distance_agrees_with_the_full_one() {
        let mut state = 0x2545f4914f6cdd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..400 {
            let length = 1 + (next() % 40) as usize;
            let a: Vec<u8> = (0..length)
                .map(|_| b"ACGT"[(next() % 4) as usize])
                .collect();
            // `b`: `a` with a few changed, missing and added bases.
            let mut b = a.clone();
            for _ in 0..next() % 6 {
                let at = (next() % (b.len() as u64 + 1)) as usize;
                match next() % 3 {
                    0 if at < b.len() => b[at] = b"ACGT"[(next() % 4) as usize],
                    1 if at < b.len() => {
                        b.remove(at);
                    }
                    _ => b.insert(at, b"ACGT"[(next() % 4) as usize]),
                }
            }
            let full = levenshtein(&a, &b);
            for limit in 0..8 {
                let expected = (full <= limit).then_some(full);
                assert_eq!(
                    levenshtein_within(&a, &b, limit),
                    expected,
                    "{a:?} {b:?} {limit}"
                );
                assert_eq!(levenshtein_within(&b, &a, limit), expected);
            }
        }
        assert_eq!(levenshtein_within(b"", b"", 0), Some(0));
        assert_eq!(levenshtein_within(b"", b"AC", 1), None);
        assert_eq!(levenshtein_within(b"", b"AC", 2), Some(2));
    }

    #[test]
    fn levenshtein_basics() {
        assert_eq!(levenshtein(b"kitten", b"sitting"), 3);
        assert_eq!(levenshtein(b"", b"abc"), 3);
        assert_eq!(levenshtein(b"ACGT", b"ACGT"), 0);
        assert_eq!(levenshtein(b"ACGT", b"AGT"), 1);
    }

    #[test]
    fn hamming_requires_equal_length() {
        assert_eq!(hamming(b"CACAGTG", b"CACAATG"), Some(1));
        assert_eq!(hamming(b"AC", b"A"), None);
    }

    #[test]
    fn differences_are_listed_with_their_places_in_the_reference() {
        let said = |a: &str, b: &str| differences_text(a.as_bytes(), b.as_bytes());
        assert_eq!(said("ACGTACGTAC", "ACGTACGTAC"), "");
        assert_eq!(said("ACGTACGTAC", "ACGTTCGTAC"), "5A>T");
        assert_eq!(said("ACGTACGTAC", "ACGTCGTAC"), "5delA");
        assert_eq!(said("ACGTACGTAC", "ACGTAGGGCGTAC"), "5_6insGGG");
        // Bases missing from a repeat are taken from its first copy.
        assert_eq!(said("ACGTACGTAC", "ACGTAC"), "1_4delACGT");
        assert_eq!(said("ACGT", "TTACGT"), "0_1insTT");
        assert_eq!(said("ACGTACGTAC", "TCGTACGAAG"), "1A>T;8T>A;10C>G");
    }

    #[test]
    fn bases_added_or_lost_in_one_piece_are_one_difference() {
        let said = |a: &str, b: &str| differences_text(a.as_bytes(), b.as_bytes());
        // Three bases added to GCAT. A base that agrees could stand
        // between two pieces of them (G CA C A A T): they are one piece,
        // at the first place it can lie.
        assert_eq!(said("GCAT", "GCACAAT"), "2_3insACA");
        assert_eq!(said("GCACAAT", "GCAT"), "3_5delACA");
        assert_eq!(said("CCCTAGG", "CCCTGACAGG"), "4_5insGAC");
        // Two changed bases are two substitutions, not a base lost and
        // a base added.
        assert_eq!(said("ACGTACGT", "ACCAACGT"), "3G>C;4T>A");
        // A base lost here and a base added there stay two differences.
        assert_eq!(said("ACGTTGCA", "AGTTGCCA"), "2delC;6_7insC");
    }

    /// Every way of laying `b` against `a`, as (bases, differences).
    fn fewest(a: &[u8], b: &[u8]) -> (usize, usize) {
        // 0: the last column was a pair, 1: a base lost, 2: a base added.
        fn walk(
            a: &[u8],
            b: &[u8],
            last: usize,
            seen: &mut std::collections::HashMap<(usize, usize, usize), (usize, usize)>,
        ) -> (usize, usize) {
            if a.is_empty() && b.is_empty() {
                return (0, 0);
            }
            if let Some(&known) = seen.get(&(a.len(), b.len(), last)) {
                return known;
            }
            let mut best = (usize::MAX, usize::MAX);
            if !a.is_empty() && !b.is_empty() {
                let (bases, differences) = walk(&a[1..], &b[1..], 0, seen);
                let changed = usize::from(a[0] != b[0]);
                best = best.min((bases + changed, differences + changed));
            }
            if !a.is_empty() {
                let (bases, differences) = walk(&a[1..], b, 1, seen);
                best = best.min((bases + 1, differences + usize::from(last != 1)));
            }
            if !b.is_empty() {
                let (bases, differences) = walk(a, &b[1..], 2, seen);
                best = best.min((bases + 1, differences + usize::from(last != 2)));
            }
            seen.insert((a.len(), b.len(), last), best);
            best
        }
        walk(a, b, 0, &mut std::collections::HashMap::new())
    }

    #[test]
    fn no_layout_of_as_few_bases_has_fewer_differences() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut below = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        for _ in 0..600 {
            // Two letters only, so that repeats are everywhere.
            let letters: &[u8] = if below(2) == 0 { b"AC" } else { b"ACGT" };
            let pick =
                |below: &mut dyn FnMut(u64) -> u64| letters[below(letters.len() as u64) as usize];
            let length = 3 + below(18) as usize;
            let a: Vec<u8> = (0..length).map(|_| pick(&mut below)).collect();
            let mut b = a.clone();
            for _ in 0..below(4) {
                let at = below(b.len() as u64) as usize;
                match below(3) {
                    0 => b[at] = pick(&mut below),
                    1 if b.len() > 3 => {
                        let most = (b.len() - at).min(4) as u64;
                        let many = 1 + below(most) as usize;
                        b.drain(at..at + many);
                    }
                    _ => {
                        for _ in 0..1 + below(4) {
                            b.insert(at, pick(&mut below));
                        }
                    }
                }
            }
            let found = differences(&a, &b);
            let bases: usize = found.iter().map(Difference::bases).sum();
            assert_eq!(
                (bases, found.len()),
                fewest(&a, &b),
                "{} {} {found:?}",
                String::from_utf8_lossy(&a),
                String::from_utf8_lossy(&b)
            );
        }
    }

    #[test]
    fn the_listed_bases_are_as_many_as_the_distance() {
        // A small generator, so that the same sequences come on every machine.
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut below = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        for _ in 0..300 {
            let length = 5 + below(40) as usize;
            let a: Vec<u8> = (0..length).map(|_| b"ACGT"[below(4) as usize]).collect();
            let mut b = a.clone();
            for _ in 0..below(5) {
                let at = below(b.len() as u64) as usize;
                match below(3) {
                    0 => b[at] = b"ACGT"[below(4) as usize],
                    1 => {
                        b.remove(at);
                    }
                    _ => b.insert(at, b"ACGT"[below(4) as usize]),
                }
            }
            let found = differences(&a, &b);
            let bases: usize = found.iter().map(Difference::bases).sum();
            assert_eq!(bases, levenshtein(&a, &b), "{found:?}");
            // Applying them to the reference gives the other sequence.
            let mut rebuilt = Vec::new();
            let mut at = 0;
            for difference in &found {
                match difference {
                    Difference::Substitution { position, from, to } => {
                        rebuilt.extend_from_slice(&a[at..position - 1]);
                        assert_eq!(a[position - 1], *from);
                        rebuilt.push(*to);
                        at = *position;
                    }
                    Difference::Deletion { position, bases } => {
                        rebuilt.extend_from_slice(&a[at..position - 1]);
                        assert_eq!(&a[position - 1..position - 1 + bases.len()], &bases[..]);
                        at = position - 1 + bases.len();
                    }
                    Difference::Insertion { after, bases } => {
                        rebuilt.extend_from_slice(&a[at..*after]);
                        rebuilt.extend_from_slice(bases);
                        at = *after;
                    }
                }
            }
            rebuilt.extend_from_slice(&a[at..]);
            assert_eq!(rebuilt, b);
        }
    }
}
