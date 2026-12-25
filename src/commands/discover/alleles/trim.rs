//! Cutting the flanks off a matched part of a read.
//!
//! Reads are matched to alleles together with their flanks, so the part
//! of a read that matched runs past both ends of the allele. Here the
//! flanks are cut off again, which leaves the sequence the read shows in
//! place of the allele.
//!
//! The matched part is aligned once more to the allele with its flanks,
//! from end to end: the flank before the allele lies at its start and
//! the flank after it at its end, wherever else in the part something
//! like a flank may be. The sequence is what stands opposite the allele.
//!
//! Where allele and flank meet, the fewest differences often leave open
//! which of the two differs. A read with `TGG` where the flank ends in
//! `TG` and the allele begins with another base has one base more, in the
//! flank or in the sequence. The rule is the same at both ends: **what
//! can be a difference of the sequence is one**, and is not hidden in a
//! flank. Of all layouts with the fewest differences the one with the
//! fewest in the flanks counts, and of several of those the one that
//! leaves the fewest bases of the read to the flanks
//! ([`align_core_between_flanks`]). Bases the read has in addition
//! between a flank and the allele belong to the sequence.
//!
//! A flank is accepted when enough of its bases are matched by equal
//! bases of the read (`--min-flank-identity`); bases of a flank that the
//! read does not reach count as not matched.

use crate::align::gotoh::{align_core_between_flanks, Ends, Op, Scoring, Workspace};
use crate::frame::{format_float, round_digits};

/// Which end of the read segment an affix belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AffixSide {
    Prefix,
    Suffix,
}

impl AffixSide {
    fn label(self) -> &'static str {
        match self {
            AffixSide::Prefix => "prefix",
            AffixSide::Suffix => "suffix",
        }
    }
}

/// One sequence whose flanks could not be cut off.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Failure {
    /// The allele the sequence was assigned to.
    pub subject: String,
    /// The flank that failed: before the allele (prefix) or after it.
    pub side: Option<AffixSide>,
    /// The flank matched the read in too few of its bases
    /// (`--min-flank-identity`); other failures have other causes.
    pub poor_match: bool,
    /// The matched part of the read holds the allele unchanged: what
    /// failed is the bases beside it.
    pub holds_allele: bool,
    pub message: String,
}

/// Counters and messages describing trimming outcomes.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AlignmentStats {
    pub total_attempts: usize,
    pub prefix_failures: usize,
    pub suffix_failures: usize,
    pub successful: usize,
    /// Every failed trim.
    pub failures: Vec<Failure>,
}

impl AlignmentStats {
    fn fail(&mut self, subject: &str, side: Option<AffixSide>, message: String) {
        self.record(subject, side, false, false, message);
    }

    pub(super) fn record(
        &mut self,
        subject: &str,
        side: Option<AffixSide>,
        poor_match: bool,
        holds_allele: bool,
        message: String,
    ) {
        self.failures.push(Failure {
            subject: subject.to_string(),
            side,
            poor_match,
            holds_allele,
            message,
        });
        match side {
            Some(AffixSide::Prefix) => self.prefix_failures += 1,
            Some(AffixSide::Suffix) => self.suffix_failures += 1,
            None => {}
        }
    }

    /// Fold another worker's statistics into this one.
    pub fn merge(&mut self, other: AlignmentStats) {
        self.total_attempts += other.total_attempts;
        self.prefix_failures += other.prefix_failures;
        self.suffix_failures += other.suffix_failures;
        self.successful += other.successful;
        self.failures.extend(other.failures);
    }
}

/// A sequence of the search database: an allele between its flanks.
#[derive(Debug, Clone, Copy)]
pub struct Flanked<'a> {
    /// Flank, allele, flank.
    pub sequence: &'a [u8],
    /// Length of the flank before the allele.
    pub prefix: usize,
    /// Length of the allele.
    pub allele: usize,
}

impl Flanked<'_> {
    fn suffix(&self) -> usize {
        self.sequence.len() - self.prefix - self.allele
    }
}

/// What is left of a matched part of a read once the flanks are cut off.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Trimmed {
    /// What the read shows in place of the allele.
    pub sequence: String,
    /// Where it starts in the matched part (0: at its first base).
    pub start: usize,
    /// Differences between the whole matched part and the allele with
    /// its flanks: changed, missing and added bases.
    pub differences: usize,
}

/// Cut the flanks of `subject` off `segment`, the part of a read that
/// was matched to it (written like the subject). `None`, with the reason
/// noted in `stats` under `name`, if the flanks cannot be cut off.
pub fn trim(
    segment: &[u8],
    subject: &Flanked,
    min_identity: f64,
    name: &str,
    stats: &mut AlignmentStats,
    workspace: &mut Workspace,
) -> Option<Trimmed> {
    if segment.is_empty() {
        stats.fail(name, None, "Empty query sequence".to_string());
        return None;
    }
    stats.total_attempts += 1;
    let (allele_start, allele_end) = (subject.prefix, subject.prefix + subject.allele);
    let aligned = align_core_between_flanks(
        subject.sequence,
        allele_start..allele_end,
        segment,
        &Scoring::default(),
        Ends::ReadMayEndInside,
        workspace,
    );
    let Some(path) = aligned else {
        stats.fail(name, None, "No match found".to_string());
        return None;
    };
    // Bases of each flank that are matched by an equal base.
    let (mut before, mut after) = (0usize, 0usize);
    // Where in the segment the sequence starts and ends.
    let mut start = (path.subject_start >= allele_start).then_some(path.read_start);
    let mut end = None;
    let (mut i, mut j) = (path.subject_start, path.read_start);
    for op in &path.ops {
        // The first base of the flank after the allele ends the sequence;
        // bases the read has in addition before it belong to the allele.
        if i == allele_end && *op != Op::Insertion && end.is_none() {
            end = Some(j);
        }
        match op {
            Op::Match | Op::Mismatch | Op::Unread => {
                if *op == Op::Match {
                    before += usize::from(i < allele_start);
                    after += usize::from(i >= allele_end);
                }
                i += 1;
                j += 1;
            }
            Op::Deletion => i += 1,
            Op::Insertion => j += 1,
        }
        if i == allele_start && start.is_none() {
            start = Some(j);
        }
    }
    // The read ends with the allele, or inside it.
    let end = end.unwrap_or(path.read_end);
    let quality = |matched: usize, length: usize| matched as f64 / length as f64;
    for (side, matched, length) in [
        (AffixSide::Prefix, before, subject.prefix),
        (AffixSide::Suffix, after, subject.suffix()),
    ] {
        if length > 0 && quality(matched, length) < min_identity {
            let percent = format_float(round_digits(quality(matched, length) * 100.0, 1));
            let allele = &subject.sequence[allele_start..allele_end];
            let holds_allele =
                !allele.is_empty() && segment.windows(allele.len()).any(|part| part == allele);
            stats.record(
                name,
                Some(side),
                true,
                holds_allele,
                format!("Poor {} alignment quality ({percent}% match)", side.label()),
            );
            return None;
        }
    }
    let Some(start) = start.filter(|&start| start < end) else {
        stats.fail(
            name,
            Some(AffixSide::Prefix),
            "Nothing is left between the flanks".to_string(),
        );
        return None;
    };
    stats.successful += 1;
    Some(Trimmed {
        sequence: String::from_utf8_lossy(&segment[start..end]).into_owned(),
        start,
        differences: path.differences(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::gotoh::tests::Dice;

    const CORE: &str = "ACGTTGCAAGGCTTAACCGG";
    const BEFORE: &str = "TTTTTTGGGG";
    const AFTER: &str = "CCCCAAAAAT";

    fn cut(segment: &str, before: &str, after: &str) -> (Option<Trimmed>, AlignmentStats) {
        cut_with(segment, before, CORE, after)
    }

    fn cut_with(
        segment: &str,
        before: &str,
        allele: &str,
        after: &str,
    ) -> (Option<Trimmed>, AlignmentStats) {
        let sequence = format!("{before}{allele}{after}");
        let subject = Flanked {
            sequence: sequence.as_bytes(),
            prefix: before.len(),
            allele: allele.len(),
        };
        let mut stats = AlignmentStats::default();
        let trimmed = trim(
            segment.as_bytes(),
            &subject,
            0.75,
            "S*01",
            &mut stats,
            &mut Workspace::default(),
        );
        (trimmed, stats)
    }

    fn sequence(segment: &str, before: &str, after: &str) -> Option<String> {
        cut(segment, before, after).0.map(|t| t.sequence)
    }

    #[test]
    fn exact_flanks_are_removed() {
        let (out, stats) = cut(&format!("{BEFORE}{CORE}{AFTER}"), BEFORE, AFTER);
        assert_eq!(
            out,
            Some(Trimmed {
                sequence: CORE.to_string(),
                start: BEFORE.len(),
                differences: 0
            })
        );
        assert_eq!((stats.total_attempts, stats.successful), (1, 1));
    }

    #[test]
    fn without_flanks_the_matched_part_is_the_sequence() {
        let changed = CORE.replacen("TTGC", "TAGC", 1);
        let (out, _) = cut(&changed, "", "");
        assert_eq!(
            out,
            Some(Trimmed {
                sequence: changed,
                start: 0,
                differences: 1
            })
        );
    }

    #[test]
    fn differences_at_the_ends_of_the_allele_stay_in_the_sequence() {
        // Another first and another last base.
        let changed = format!("C{}T", &CORE[1..CORE.len() - 1]);
        let segment = format!("{BEFORE}{changed}{AFTER}");
        assert_eq!(sequence(&segment, BEFORE, AFTER), Some(changed));
        // One base more at each end, one base fewer at each end.
        let longer = format!("T{CORE}A");
        let segment = format!("{BEFORE}{longer}{AFTER}");
        assert_eq!(sequence(&segment, BEFORE, AFTER), Some(longer));
        let shorter = &CORE[1..CORE.len() - 1];
        let segment = format!("{BEFORE}{shorter}{AFTER}");
        assert_eq!(sequence(&segment, BEFORE, AFTER), Some(shorter.to_string()));
    }

    #[test]
    fn a_base_that_allele_and_flank_both_claim_is_the_allele_s() {
        // The flank before the allele ends in GG and the one after it
        // begins with CC. One of these bases more, or one fewer, may be
        // the flank's or the sequence's: it is the sequence's, at both
        // ends alike.
        let allele = "GCATTGCAAGGCTTAACCGC";
        let cut = |sequence: &str| {
            let segment = format!("{BEFORE}{sequence}{AFTER}");
            cut_with(&segment, BEFORE, allele, AFTER).0.unwrap()
        };
        for sequence in [
            format!("G{allele}"),
            format!("{allele}C"),
            allele[1..].to_string(),
            allele[..allele.len() - 1].to_string(),
        ] {
            let found = cut(&sequence);
            assert_eq!(found.sequence, sequence);
            assert_eq!((found.start, found.differences), (BEFORE.len(), 1));
        }
    }

    #[test]
    fn both_ends_of_an_allele_are_cut_by_the_same_rule() {
        let mut dice = Dice(0x5EED_7213_0001);
        let turned = |bases: &[u8]| -> Vec<u8> { bases.iter().rev().copied().collect() };
        let (mut cut, mut changed) = (0, 0);
        for round in 0..4000 {
            let (before, after) = (3 + dice.below(8), 3 + dice.below(8));
            let allele = 6 + dice.below(12);
            // Two or three letters: many layouts cost the same.
            let letters = 2 + round % 2;
            let sequence: Vec<u8> = (0..before + allele + after)
                .map(|_| b"ACGT"[dice.below(letters)])
                .collect();
            let differences = dice.below(4);
            let segment = dice.mutated(&sequence, differences);
            if segment.is_empty() {
                continue;
            }
            let trimmed = |segment: &[u8], sequence: &[u8], prefix: usize| {
                let subject = Flanked {
                    sequence,
                    prefix,
                    allele,
                };
                let mut stats = AlignmentStats::default();
                let mut workspace = Workspace::default();
                trim(segment, &subject, 0.0, "S*01", &mut stats, &mut workspace)
            };
            let forward = trimmed(&segment, &sequence, before);
            let backward = trimmed(&turned(&segment), &turned(&sequence), after);
            let shown = format!(
                "round {round}: {} on {}",
                String::from_utf8_lossy(&segment),
                String::from_utf8_lossy(&sequence)
            );
            assert_eq!(forward.is_some(), backward.is_some(), "{shown}");
            let (Some(forward), Some(backward)) = (forward, backward) else {
                continue;
            };
            cut += 1;
            assert_eq!(forward.differences, backward.differences, "{shown}");
            let backward = turned(backward.sequence.as_bytes());
            assert_eq!(
                forward.sequence,
                String::from_utf8_lossy(&backward),
                "{shown}"
            );
            changed += usize::from(forward.sequence.as_bytes() != &sequence[before..][..allele]);
        }
        assert!(cut > 3000 && changed > 500, "{cut} {changed}");
    }

    #[test]
    fn a_long_deletion_is_no_hindrance() {
        // The read lacks up to 45 of the 200 bases of the allele: the two
        // halves lie as many diagonals apart.
        let mut dice = Dice(0x5EED_7213_0002);
        let mut text = |length: usize| String::from_utf8(dice.sequence(length)).unwrap();
        let (before, allele, after) = (text(20), text(200), text(20));
        for lacks in [10, 24, 30, 45] {
            for from in [40, 160 - lacks] {
                let sequence = format!("{}{}", &allele[..from], &allele[from + lacks..]);
                let segment = format!("{before}{sequence}{after}");
                let (out, _) = cut_with(&segment, &before, &allele, &after);
                let out = out.unwrap();
                assert_eq!(out.sequence, sequence, "{lacks} from {from}");
                assert_eq!(out.differences, lacks);
            }
        }
    }

    #[test]
    fn the_flank_after_the_allele_is_the_one_at_the_end() {
        // The allele holds a copy of the flank that follows it.
        let allele = "ACGTTGCACCCCAAAAATGGCTTAACCGG";
        let segment = format!("{BEFORE}{allele}{AFTER}");
        let (out, _) = cut_with(&segment, BEFORE, allele, AFTER);
        assert_eq!(out.unwrap().sequence, allele);
        // And a short flank of which the allele holds many copies.
        let allele = "ACACACACACACGGTTACACACAC";
        let segment = format!("TTGGA{allele}ACA");
        let (out, _) = cut_with(&segment, "TTGGA", allele, "ACA");
        assert_eq!(out.unwrap().sequence, allele);
    }

    #[test]
    fn flanks_with_a_few_differences_are_accepted() {
        // Two of ten bases of each flank differ: 80% match.
        let segment = format!("TTATTTGAGG{CORE}CCGCAAATAT");
        let (out, _) = cut(&segment, BEFORE, AFTER);
        let out = out.unwrap();
        assert_eq!(out.sequence, CORE);
        assert_eq!(out.differences, 4);
    }

    #[test]
    fn a_flank_that_does_not_match_fails() {
        let segment = format!("ACACACACAC{CORE}{AFTER}");
        let (out, stats) = cut(&segment, BEFORE, AFTER);
        assert_eq!(out, None);
        assert_eq!((stats.prefix_failures, stats.suffix_failures), (1, 0));
        assert!(stats.failures[0]
            .message
            .starts_with("Poor prefix alignment quality"));
        assert!(stats.failures[0].poor_match);
    }

    #[test]
    fn a_flank_the_read_does_not_reach_counts_as_not_matched() {
        // The read ends four bases after the allele: 40% of the flank.
        let segment = format!("{BEFORE}{CORE}{}", &AFTER[..4]);
        let (out, stats) = cut(&segment, BEFORE, AFTER);
        assert_eq!(out, None);
        assert_eq!(stats.suffix_failures, 1);
        // Eight of ten bases are enough at 75%.
        let segment = format!("{BEFORE}{CORE}{}", &AFTER[..8]);
        let (out, _) = cut(&segment, BEFORE, AFTER);
        let out = out.unwrap();
        assert_eq!(out.sequence, CORE);
        assert_eq!(out.differences, 0);
        // A read that starts inside the flank before the allele.
        let segment = format!("{}{CORE}{AFTER}", &BEFORE[2..]);
        let (out, _) = cut(&segment, BEFORE, AFTER);
        assert_eq!(out.unwrap().start, BEFORE.len() - 2);
    }
}
