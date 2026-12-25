//! Versions of the flanks of an allele.
//!
//! The reads that show an allele do not all show the same bases around
//! it. Most differences are errors of reading; some are real: a base that
//! differs between donors, a copy of the gene at another place. A flank
//! that asks every read to agree is cut short by the first of them, and a
//! flank that takes whatever the reads show is no flank. So the reads
//! are sorted into *versions*:
//!
//! * On each side of the allele, the flanks that differ from one another
//!   in few bases ([`VersionSettings::max_variation`] of the bases they
//!   share, counted outwards from the allele, a missing or added base
//!   being one difference) are one version of that side. The flank most
//!   reads show starts a version; every other flank joins the first
//!   version it fits, or starts one of its own.
//! * A version of the flanks of the allele is a version of the side
//!   before it together with one of the side after it, as the reads show
//!   them together.
//! * The version most reads show is used if at least [`MIN_READS`] reads
//!   show it. A further version is used if, in addition, at least
//!   [`VersionSettings::min_share`] of the reads that show the allele
//!   show it; at most [`MOST_VERSIONS`] are used.
//! * The sequence of a version is, base by base outwards from the
//!   allele, what most of its reads show, for as long as at least half of
//!   them reach that far.
//!
//! A side on which no version has enough reads (the reads end at the
//!   allele, or every read shows something else there) stays without a
//!   flank.
//!
//! Nothing here depends on the order of the reads.

use std::collections::HashMap;

use crate::distance::differ;

/// The fewest reads that make a version of the flanks. One or two reads
/// may show anything.
pub const MIN_READS: u32 = 3;
/// The most versions of the flanks of one allele.
pub const MOST_VERSIONS: usize = 4;
/// The most flanks of one side that may start a version; what fits none
/// of them is left out.
const MOST_LEADERS: usize = 64;

/// The bases around one occurrence of an allele, written like the allele.
/// Both sides run *outwards*: `before` starts with the base next to the
/// first base of the allele, `after` with the base next to its last.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Context {
    pub before: Box<[u8]>,
    pub after: Box<[u8]>,
}

impl Context {
    /// `prefix` and `suffix` as they stand in a read, around the allele.
    pub fn around(prefix: &str, suffix: &str) -> Self {
        Context {
            before: prefix.bytes().rev().collect(),
            after: suffix.bytes().collect(),
        }
    }
}

/// How many reads show each context of an allele.
pub type Contexts = HashMap<Context, u32>;

/// How the contexts of an allele are sorted into versions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VersionSettings {
    /// Largest share of the bases of a flank in which two reads may
    /// differ and still show the same version of it (0-1).
    pub max_variation: f64,
    /// Smallest share of the reads of an allele that a further version of
    /// its flanks must have (0-1).
    pub min_share: f64,
}

/// One version of the flanks of an allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Version {
    /// The bases before the allele, as they stand in a read.
    pub prefix: String,
    /// The bases after the allele.
    pub suffix: String,
    /// Number of reads that show the allele in these flanks.
    pub reads: u32,
}

/// Whether two flanks of one side, both running outwards, are the same
/// flank: over the length both have, they differ in at most
/// `max_variation` of the bases. A flank that ends early is compared as
/// far as it goes.
pub fn same_flank(a: &[u8], b: &[u8], max_variation: f64) -> bool {
    let shared = a.len().min(b.len());
    let allowed = (max_variation * shared as f64).floor() as usize;
    let (a, b) = (&a[..shared], &b[..shared]);
    let mut mismatches = 0;
    for (x, y) in a.iter().zip(b) {
        mismatches += usize::from(differ(*x, *y));
        if mismatches > allowed {
            break;
        }
    }
    if mismatches <= allowed {
        return true;
    }
    // A missing or added base moves everything after it: one difference,
    // not as many as there are bases behind it.
    allowed > 0 && differences_outwards(a, b, allowed).is_some()
}

/// The fewest differences between `a` and `b` when one of them is read
/// to its end and the other as far as needed, or `None` above `limit`.
///
/// Only the cells of the table at most `limit` off its diagonal are
/// filled: a way through any other cell has more than `limit` missing or
/// added bases.
fn differences_outwards(a: &[u8], b: &[u8], limit: usize) -> Option<usize> {
    const FAR: usize = usize::MAX / 2;
    let (m, n) = (a.len(), b.len());
    // `row[j]`: the fewest differences between the first `i` bases of `a`
    // and the first `j` of `b`; `FAR` outside the filled cells.
    let mut row: Vec<usize> = (0..=n).map(|j| if j <= limit { j } else { FAR }).collect();
    // The fewest differences so far with one of the two read to its end.
    let mut best = if m == 0 || n == 0 { 0 } else { FAR };
    for i in 1..=m {
        let first = i.saturating_sub(limit);
        let last = (i + limit).min(n);
        if first > last {
            // `b` was read to its end in an earlier row.
            break;
        }
        let mut diagonal = if first == 0 { row[0] } else { row[first - 1] };
        let mut left = FAR;
        if first == 0 {
            row[0] = i;
            left = i;
        } else {
            row[first - 1] = FAR;
        }
        for j in first.max(1)..=last {
            let pair = diagonal + usize::from(differ(a[i - 1], b[j - 1]));
            diagonal = row[j];
            let cell = pair.min(left + 1).min(diagonal + 1);
            row[j] = cell;
            left = cell;
        }
        if last < n {
            row[last + 1] = FAR;
        } else {
            // `b` is read to its end here, `a` as far as `i`.
            best = best.min(row[n]);
        }
        if i == m {
            // `a` is read to its end, `b` as far as needed.
            best = best.min(row[first..=last].iter().copied().min().unwrap_or(FAR));
        }
    }
    (best <= limit).then_some(best)
}

/// The flanks of one side that belong together.
#[derive(Debug)]
struct SideVersion {
    /// What most of its reads show, outwards.
    consensus: Vec<u8>,
    reads: u32,
}

/// Sort the flanks of one side into versions. Returns the versions and,
/// for every flank, the version it belongs to.
fn side_versions<'a>(
    flanks: &HashMap<&'a [u8], u32>,
    max_variation: f64,
) -> (Vec<SideVersion>, HashMap<&'a [u8], usize>) {
    let mut ordered: Vec<(&[u8], u32)> = flanks.iter().map(|(&f, &n)| (f, n)).collect();
    ordered.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    let mut leaders: Vec<&[u8]> = Vec::new();
    let mut members: Vec<Vec<(&[u8], u32)>> = Vec::new();
    let mut version_of: HashMap<&[u8], usize> = HashMap::new();
    for (flank, reads) in ordered {
        let home = leaders
            .iter()
            .position(|leader| same_flank(leader, flank, max_variation));
        let home = match home {
            Some(home) => home,
            None if leaders.len() < MOST_LEADERS => {
                leaders.push(flank);
                members.push(Vec::new());
                leaders.len() - 1
            }
            None => continue,
        };
        members[home].push((flank, reads));
        version_of.insert(flank, home);
    }
    let versions = members
        .iter()
        .map(|members| SideVersion {
            consensus: consensus(members),
            reads: members.iter().map(|m| m.1).sum(),
        })
        .collect();
    (versions, version_of)
}

/// What most of the flanks show, base by base outwards, for as long as
/// at least half of the reads reach that far.
fn consensus(members: &[(&[u8], u32)]) -> Vec<u8> {
    let reads: u64 = members.iter().map(|m| u64::from(m.1)).sum();
    let longest = members.iter().map(|m| m.0.len()).max().unwrap_or(0);
    let mut bases = Vec::new();
    for position in 0..longest {
        let mut counts = [0u64; 4];
        let mut reaching = 0u64;
        for (flank, n) in members {
            let Some(&base) = flank.get(position) else {
                continue;
            };
            reaching += u64::from(*n);
            if let Some(index) = crate::seq::dna::base_index(base) {
                counts[index] += u64::from(*n);
            }
        }
        if reaching * 2 < reads {
            break;
        }
        // The first of equally frequent bases, in the order A, C, G, T.
        let best = (0..4).rev().max_by_key(|&base| counts[base]).unwrap_or(0);
        // A place where the reads show no base (N) ends the flank.
        if counts[best] == 0 {
            break;
        }
        bases.push(b"ACGT"[best]);
    }
    bases
}

/// The versions of the flanks that `contexts` show, the one with most
/// reads first.
pub fn versions(contexts: &Contexts, settings: &VersionSettings) -> Vec<Version> {
    let total: u64 = contexts.values().map(|&n| u64::from(n)).sum();
    let mut before: HashMap<&[u8], u32> = HashMap::new();
    let mut after: HashMap<&[u8], u32> = HashMap::new();
    for (context, &reads) in contexts {
        *before.entry(&context.before).or_default() += reads;
        *after.entry(&context.after).or_default() += reads;
    }
    let (before_versions, before_of) = side_versions(&before, settings.max_variation);
    let (after_versions, after_of) = side_versions(&after, settings.max_variation);
    // A side counts if one of its versions has a flank and enough reads;
    // otherwise the allele has no flank there.
    let counts = |versions: &[SideVersion]| -> Vec<bool> {
        let most = versions.iter().map(|v| v.reads).max().unwrap_or(0);
        versions
            .iter()
            .map(|v| {
                !v.consensus.is_empty()
                    && v.reads >= MIN_READS
                    && (v.reads == most || f64::from(v.reads) >= settings.min_share * total as f64)
            })
            .collect()
    };
    let (before_counts, after_counts) = (counts(&before_versions), counts(&after_versions));
    let open = |counts: &[bool]| !counts.iter().any(|&c| c);
    let (before_open, after_open) = (open(&before_counts), open(&after_counts));

    // The reads of every pair of side versions.
    let mut pairs: HashMap<(Option<usize>, Option<usize>), u32> = HashMap::new();
    for (context, &reads) in contexts {
        let side = |is_open: bool,
                    of: &HashMap<&[u8], usize>,
                    counts: &[bool],
                    flank: &[u8]|
         -> Option<Option<usize>> {
            if is_open {
                return Some(None);
            }
            of.get(flank).filter(|&&v| counts[v]).map(|&v| Some(v))
        };
        let (Some(b), Some(a)) = (
            side(before_open, &before_of, &before_counts, &context.before),
            side(after_open, &after_of, &after_counts, &context.after),
        ) else {
            continue;
        };
        *pairs.entry((b, a)).or_default() += reads;
    }
    let text = |versions: &[SideVersion], version: Option<usize>, reversed: bool| -> String {
        let mut bases = version.map_or(Vec::new(), |v| versions[v].consensus.clone());
        if reversed {
            bases.reverse();
        }
        String::from_utf8(bases).expect("the bases of a flank are A, C, G and T")
    };
    let mut found: Vec<Version> = pairs
        .into_iter()
        .map(|((b, a), reads)| Version {
            prefix: text(&before_versions, b, true),
            suffix: text(&after_versions, a, false),
            reads,
        })
        .filter(|version| !(version.prefix.is_empty() && version.suffix.is_empty()))
        .collect();
    found.sort_by(|a, b| {
        (b.reads.cmp(&a.reads))
            .then_with(|| a.prefix.cmp(&b.prefix))
            .then_with(|| a.suffix.cmp(&b.suffix))
    });
    let most = found.first().map_or(0, |v| v.reads);
    found.retain(|version| {
        version.reads >= MIN_READS
            && (version.reads == most
                || f64::from(version.reads) >= settings.min_share * total as f64)
    });
    found.truncate(MOST_VERSIONS);
    found
}

/// How many reads of `contexts` show the flanks of `version`.
pub fn reads_in(version: &Version, contexts: &Contexts, max_variation: f64) -> u64 {
    let wanted = Context::around(&version.prefix, &version.suffix);
    contexts
        .iter()
        .filter(|(context, _)| {
            same_flank(&wanted.before, &context.before, max_variation)
                && same_flank(&wanted.after, &context.after, max_variation)
                // A read that ends at the allele shows no flank.
                && (wanted.before.is_empty() || !context.before.is_empty())
                && (wanted.after.is_empty() || !context.after.is_empty())
        })
        .map(|(_, &reads)| u64::from(reads))
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::gotoh::tests::Dice;

    const SETTINGS: VersionSettings = VersionSettings {
        max_variation: 0.15,
        min_share: 0.05,
    };

    fn contexts(seen: &[(&str, &str, u32)]) -> Contexts {
        let mut contexts = Contexts::new();
        for &(prefix, suffix, reads) in seen {
            *contexts.entry(Context::around(prefix, suffix)).or_default() += reads;
        }
        contexts
    }

    fn found(seen: &[(&str, &str, u32)]) -> Vec<(String, String, u32)> {
        versions(&contexts(seen), &SETTINGS)
            .into_iter()
            .map(|v| (v.prefix, v.suffix, v.reads))
            .collect()
    }

    fn version(prefix: &str, suffix: &str, reads: u32) -> (String, String, u32) {
        (prefix.to_string(), suffix.to_string(), reads)
    }

    const BEFORE: &str = "ACGTTGCAAGGCTTAACCGG";
    const AFTER: &str = "TTGACCATGGCATCAGGTAC";

    #[test]
    fn flanks_that_differ_in_few_bases_are_one_version() {
        // 3 of 20 bases may differ.
        assert!(same_flank(
            b"ACGTACGTACGTACGTACGT",
            b"ACGTACGTACGTACGTACGT",
            0.15
        ));
        assert!(same_flank(
            b"ACGTACGTACGTACGTACGT",
            b"TCGTTCGTACGTACGAACGT",
            0.15
        ));
        assert!(!same_flank(
            b"ACGTACGTACGTACGTACGT",
            b"TCGTTCGTTCGTACGAACGT",
            0.15
        ));
        // A missing base is one difference, wherever it is.
        assert!(same_flank(
            b"ACGTACGTACGTACGTACGT",
            b"AGTACGTACGTACGTACGTA",
            0.15
        ));
        assert!(!same_flank(
            b"ACGTACGTACGTACGTACGT",
            b"AGTACGTACGTACGTACGTA",
            0.0
        ));
        // A flank that ends early is compared as far as it goes; six
        // bases allow no difference.
        assert!(same_flank(b"ACGTAC", b"ACGTACGTACGTACGTACGT", 0.15));
        assert!(!same_flank(b"ACGTAG", b"ACGTACGTACGTACGTACGT", 0.15));
        assert!(same_flank(b"", b"ACGT", 0.15));
    }

    /// The fewest differences between two flanks when one of them is read
    /// to its end, from the whole table.
    fn differences_from_the_whole_table(a: &[u8], b: &[u8]) -> usize {
        let (m, n) = (a.len(), b.len());
        let mut table = vec![vec![0usize; n + 1]; m + 1];
        for i in 0..=m {
            for j in 0..=n {
                table[i][j] = match (i, j) {
                    (0, j) => j,
                    (i, 0) => i,
                    (i, j) => (table[i - 1][j - 1] + usize::from(differ(a[i - 1], b[j - 1])))
                        .min(table[i - 1][j] + 1)
                        .min(table[i][j - 1] + 1),
                };
            }
        }
        let a_to_its_end = (0..=n).map(|j| table[m][j]);
        let b_to_its_end = (0..=m).map(|i| table[i][n]);
        a_to_its_end.chain(b_to_its_end).min().unwrap()
    }

    #[test]
    fn the_differences_of_two_flanks_are_those_of_the_whole_table() {
        let mut dice = Dice(0x5EED_F1A2_0001);
        let mut within = 0;
        for round in 0..4000 {
            let length = dice.below(45);
            let a = dice.sequence(length);
            let changes = dice.below(8);
            let mut b = dice.mutated(&a, changes);
            if round % 3 == 0 {
                b.truncate(dice.below(b.len() + 1));
            }
            if round % 5 == 0 && !b.is_empty() {
                let at = dice.below(b.len());
                b[at] = b'N';
            }
            let least = differences_from_the_whole_table(&a, &b);
            for limit in 0..8 {
                let expected = (least <= limit).then_some(least);
                within += usize::from(expected.is_some());
                let shown = format!(
                    "round {round}, limit {limit}: {} and {}",
                    String::from_utf8_lossy(&a),
                    String::from_utf8_lossy(&b)
                );
                assert_eq!(differences_outwards(&a, &b, limit), expected, "{shown}");
                assert_eq!(differences_outwards(&b, &a, limit), expected, "{shown}");
            }
        }
        assert!(within > 1000, "{within}");
    }

    #[test]
    fn two_flanks_are_the_same_whichever_is_named_first() {
        // The second flank lacks the first three bases of the first: three
        // differences of twenty, from either side. The three bases the
        // first is read less far for are no difference.
        let flank = b"CAGTGACCTTAGGCATCCGA";
        let moved = b"TGACCTTAGGCATCCGATTG";
        assert!(same_flank(flank, moved, 0.15));
        assert!(same_flank(moved, flank, 0.15));
        let mut dice = Dice(0x5EED_F1A2_0002);
        for _ in 0..4000 {
            let length = 1 + dice.below(40);
            let a = dice.sequence(length);
            let changes = dice.below(8);
            let b = dice.mutated(&a, changes);
            assert_eq!(same_flank(&a, &b, 0.15), same_flank(&b, &a, 0.15));
        }
    }

    #[test]
    fn reads_with_an_error_count_for_the_flanks_they_show() {
        let seen = [
            (BEFORE, AFTER, 40),
            // One error before the allele, one after it.
            ("ACGTTGCAAGGCTTAACCGT", AFTER, 2),
            (BEFORE, "TTGACCATGGAATCAGGTAC", 1),
        ];
        assert_eq!(found(&seen), [version(BEFORE, AFTER, 43)]);
    }

    #[test]
    fn a_base_that_differs_between_donors_does_not_cut_the_flank() {
        // Half of the reads show another base right next to the allele:
        // no base has a majority there, and the flank is whole all the
        // same.
        let other = "ACGTTGCAAGGCTTAACCGA";
        let seen = [(BEFORE, AFTER, 30), (other, AFTER, 30)];
        // The two are one version: they differ in 1 of 20 bases. Of
        // equally frequent bases the first in the order A, C, G, T is
        // written.
        assert_eq!(found(&seen), [version(other, AFTER, 60)]);
    }

    #[test]
    fn other_surroundings_are_a_version_of_their_own() {
        let elsewhere = "TTTTGGGGCCCCAAAATTTT";
        let seen = [
            (BEFORE, AFTER, 90),
            (elsewhere, AFTER, 10),
            // Too few reads for a further version: under 5% of all.
            ("GGGGGGGGGGGGGGGGGGGG", AFTER, 4),
        ];
        assert_eq!(
            found(&seen),
            [version(BEFORE, AFTER, 90), version(elsewhere, AFTER, 10)]
        );
        // One or two reads are no version, however few the others are.
        assert_eq!(found(&[(BEFORE, AFTER, 2)]), []);
        assert_eq!(found(&[(BEFORE, AFTER, 3)]), [version(BEFORE, AFTER, 3)]);
    }

    #[test]
    fn a_flank_is_as_long_as_half_of_its_reads_reach() {
        let seen = [
            (BEFORE, AFTER, 10),
            // Reads that start twelve bases before the allele.
            (&BEFORE[8..], AFTER, 30),
        ];
        assert_eq!(found(&seen), [version(&BEFORE[8..], AFTER, 40)]);
        let seen = [(BEFORE, AFTER, 30), (&BEFORE[8..], AFTER, 10)];
        assert_eq!(found(&seen), [version(BEFORE, AFTER, 40)]);
    }

    #[test]
    fn a_side_on_which_the_reads_agree_on_nothing_has_no_flank() {
        // After the allele every read shows something else.
        let seen = [
            (BEFORE, "ACACACACACACACACACAC", 1),
            (BEFORE, "GGGTTTGGGTTTGGGTTTGG", 1),
            (BEFORE, "CTCTCTCTAGAGAGAGCCCC", 1),
            (BEFORE, "TTTTTTTTTTCCCCCCCCCC", 1),
        ];
        assert_eq!(found(&seen), [version(BEFORE, "", 4)]);
        // Reads that end with the allele.
        assert_eq!(found(&[(BEFORE, "", 5)]), [version(BEFORE, "", 5)]);
        // Nothing on either side: no version at all.
        assert_eq!(found(&[("", "", 50)]), []);
    }

    #[test]
    fn the_result_does_not_depend_on_the_order_of_the_reads() {
        let seen = [
            (BEFORE, AFTER, 7),
            ("ACGTTGCAAGGCTTAACCGA", AFTER, 7),
            ("TTTTGGGGCCCCAAAATTTT", "CCCCAAAATTTTGGGGCCCC", 7),
            ("TTTTGGGGCCCCAAAATTTA", "CCCCAAAATTTTGGGGCCCC", 7),
        ];
        let first = found(&seen);
        let mut turned = seen;
        turned.reverse();
        assert_eq!(first, found(&turned));
        assert_eq!(first.len(), 2);
    }

    #[test]
    fn reads_of_other_contexts_are_counted_by_the_flanks_they_show() {
        let version = Version {
            prefix: BEFORE.to_string(),
            suffix: AFTER.to_string(),
            reads: 5,
        };
        let others = contexts(&[
            (BEFORE, AFTER, 100),
            ("ACGTTGCAAGGCTTAACCGT", AFTER, 10),
            ("TTTTGGGGCCCCAAAATTTT", AFTER, 1000),
            ("", AFTER, 10_000),
        ]);
        assert_eq!(reads_in(&version, &others, 0.15), 110);
    }
}
