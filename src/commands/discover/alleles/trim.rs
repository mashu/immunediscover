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
//! like a flank may be. The sequence is what stands opposite the allele;
//! bases the read has in addition right at an end of the allele belong
//! to it. A flank is accepted when enough of its bases are matched by
//! equal bases of the read (`--min-flank-identity`); bases of a flank
//! that the read does not reach count as not matched.

use std::collections::HashMap;

use super::versions::MIN_READS;
use crate::align::gotoh::{align_widening, Ends, Op, Scoring, Workspace};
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

    fn record(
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

    /// What to tell when flanks could not be cut off: how many sequences,
    /// why, and which alleles they belong to. `None` when all went well.
    ///
    /// `sequences` is the number of sequences that were tried;
    /// `kept` says whether the failed ones stay in the result
    /// (`--keep-untrimmed`); `of_another_gene` holds the alleles that
    /// were given the flanks of another gene, because the reads gave
    /// their own gene none, and says of each whether a read that holds
    /// it unchanged shows that it is there (not so for an allele so
    /// short that it lies in reads by chance).
    pub fn failure_report(
        &self,
        sequences: usize,
        min_quality: f64,
        kept: bool,
        of_another_gene: &HashMap<&str, bool>,
    ) -> Option<String> {
        use crate::logging::with_thousands;
        use std::fmt::Write as _;

        if self.failures.is_empty() {
            return None;
        }
        let failed = self.failures.len();
        let mut text = format!(
            "The flanks of {} of {} sequences could not be cut off; {}",
            with_thousands(failed),
            with_thousands(sequences),
            if kept {
                "those with enough reads are written under the sequences, without `sequence`, `db_distance` and ratios (--keep-untrimmed)."
            } else {
                "they are not reported (--keep-untrimmed keeps them)."
            }
        );
        let poor = self.failures.iter().filter(|f| f.poor_match).count();
        if poor > 0 {
            // 0.62 and 62%, 1 and 100%: no digits that say nothing.
            let identity = round_digits(min_quality, 3);
            let percent = round_digits(min_quality * 100.0, 1);
            let _ = write!(
                text,
                "\n  In {} of them a flank matches the read in less than {percent}% of its bases: \
                 a lower --min-flank-identity (now {identity}) accepts such flanks.",
                with_thousands(poor),
            );
        }

        /// The failed sequences of one allele.
        struct Tally<'a> {
            allele: &'a str,
            sequences: usize,
            /// Of them, those whose flank before the allele failed, and
            /// those whose flank after it did.
            before: usize,
            after: usize,
            /// Of them, those that hold the allele unchanged.
            holding: usize,
        }
        let mut alleles: Vec<Tally> = Vec::new();
        for failure in &self.failures {
            let at = match alleles.iter().position(|a| a.allele == failure.subject) {
                Some(at) => at,
                None => {
                    alleles.push(Tally {
                        allele: &failure.subject,
                        sequences: 0,
                        before: 0,
                        after: 0,
                        holding: 0,
                    });
                    alleles.len() - 1
                }
            };
            let tally = &mut alleles[at];
            tally.sequences += 1;
            match failure.side {
                Some(AffixSide::Prefix) => tally.before += 1,
                Some(AffixSide::Suffix) => tally.after += 1,
                None => {}
            }
            tally.holding += usize::from(failure.holds_allele);
        }
        alleles.sort_by(|a, b| b.sequences.cmp(&a.sequences).then(a.allele.cmp(b.allele)));
        const LISTED: usize = 10;
        let named = |alleles: &[&Tally]| -> String {
            let names = alleles
                .iter()
                .take(LISTED)
                .map(|tally| tally.allele)
                .collect::<Vec<_>>()
                .join(", ");
            match alleles.len().saturating_sub(LISTED) {
                0 => names,
                more => format!("{names} and {more} more"),
            }
        };

        // Flanks of another gene need not fit: say so, and what helps.
        // Where the reads hold the allele itself, they have no flanks
        // that could be learned; elsewhere the alleles are far from them.
        let (held, far): (Vec<&Tally>, Vec<&Tally>) = alleles
            .iter()
            .filter(|tally| of_another_gene.contains_key(tally.allele))
            .partition(|tally| of_another_gene[tally.allele] && tally.holding > 0);
        if !held.is_empty() {
            let _ = write!(
                text,
                "\n  {} of them hold an allele unchanged that has the flanks of another gene: {}. Its own reads \
                 gave it none, because fewer than {MIN_READS} reads that hold it show the same bases beside it \
                 (the reads end at the allele, or every read has other bases there). If the reads have no bases \
                 beside these genes that are the same in every read (reads cut to the gene), search the alleles \
                 as they are, in a run of their own: --flank-before 0 --flank-after 0.",
                with_thousands(held.iter().map(|tally| tally.holding).sum::<usize>()),
                named(&held),
            );
        }
        if !far.is_empty() {
            let _ = write!(
                text,
                "\n  {} of them were matched to alleles that have the flanks of another gene, because the reads \
                 gave no allele of their gene flanks of its own: {}. Such flanks need not fit the reads. If the \
                 donors carry alleles of these genes that the database lacks, a database nearer to the donors \
                 gives the genes flanks of their own, and so does --flank-max-distance if their reads are within \
                 one difference in 10 bases of an allele (an allele under 22 bases learns its flanks only from \
                 reads that hold it unchanged).",
                with_thousands(far.iter().map(|tally| tally.sequences).sum::<usize>()),
                named(&far),
            );
        }
        let width = alleles
            .iter()
            .take(LISTED)
            .map(|tally| tally.allele.len())
            .max()
            .unwrap_or(0);
        let _ = write!(text, "\n  By the allele they were assigned to:");
        for tally in alleles.iter().take(LISTED) {
            let ends = match (tally.before, tally.after) {
                (0, 0) => String::new(),
                (b, 0) => format!("  flank before the allele ({b})"),
                (0, a) => format!("  flank after the allele ({a})"),
                (b, a) => format!("  flank before the allele ({b}), after it ({a})"),
            };
            let _ = write!(
                text,
                "\n    {:<width$}  {:>6}{ends}",
                tally.allele,
                with_thousands(tally.sequences)
            );
        }
        if alleles.len() > LISTED {
            let rest: usize = alleles
                .iter()
                .skip(LISTED)
                .map(|tally| tally.sequences)
                .sum();
            let more = alleles.len() - LISTED;
            let _ = write!(
                text,
                "\n    and {} more allele{} with {} sequence{}; --write-unfiltered lists every one",
                with_thousands(more),
                if more == 1 { "" } else { "s" },
                with_thousands(rest),
                if rest == 1 { "" } else { "s" },
            );
        }
        Some(text)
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

/// Diagonals looked at on either side of the place where the part was
/// matched, before the band is widened.
const HALF_WIDTH: usize = 24;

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
/// was matched to it (written like the subject). `matched_from` is the
/// base of the subject at which the match started (0: its first base);
/// it says where to look and decides nothing. `None`, with the reason
/// noted in `stats` under `name`, if the flanks cannot be cut off.
pub fn trim(
    segment: &[u8],
    subject: &Flanked,
    matched_from: usize,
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
    // The band is widened for as long as the alignment runs along its
    // border, if need be until it holds every cell.
    let aligned = align_widening(
        subject.sequence,
        segment,
        &Scoring::default(),
        -(matched_from as isize),
        HALF_WIDTH,
        usize::MAX,
        Ends::ReadMayEndInside,
        workspace,
    );
    let Some(path) = aligned else {
        stats.fail(name, None, "No match found".to_string());
        return None;
    };
    let (allele_start, allele_end) = (subject.prefix, subject.prefix + subject.allele);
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
            0,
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

    #[test]
    fn failed_flanks_are_reported_with_their_alleles() {
        assert_eq!(
            AlignmentStats::default().failure_report(10, 0.62, false, &HashMap::new()),
            None
        );

        let mut stats = AlignmentStats::default();
        for _ in 0..3 {
            stats.record(
                "IGHV1-69*01",
                Some(AffixSide::Suffix),
                true,
                false,
                String::new(),
            );
        }
        stats.record(
            "IGHV1-69*01",
            Some(AffixSide::Prefix),
            true,
            false,
            String::new(),
        );
        stats.record(
            "IGHV3-23*04",
            Some(AffixSide::Prefix),
            false,
            false,
            String::new(),
        );
        let report = stats
            .failure_report(3269, 0.62, false, &HashMap::new())
            .unwrap();
        assert_eq!(
            report,
            "The flanks of 5 of 3,269 sequences could not be cut off; they are not reported (--keep-untrimmed keeps them).\n  \
             In 4 of them a flank matches the read in less than 62% of its bases: a lower --min-flank-identity (now 0.62) accepts such flanks.\n  \
             By the allele they were assigned to:\n    \
             IGHV1-69*01       4  flank before the allele (1), after it (3)\n    \
             IGHV3-23*04       1  flank before the allele (1)"
        );
        // An allele that was given the flanks of another gene is named
        // with what helps it.
        const FAR: &str = "\n  4 of them were matched to alleles that have the flanks of another gene, because the reads \
             gave no allele of their gene flanks of its own: IGHV1-69*01. Such flanks need not fit the reads. If the \
             donors carry alleles of these genes that the database lacks, a database nearer to the donors gives \
             the genes flanks of their own, and so does --flank-max-distance if their reads are within one \
             difference in 10 bases of an allele (an allele under 22 bases learns its flanks only from reads that \
             hold it unchanged).";
        let lent = HashMap::from([("IGHV1-69*01", true)]);
        let report = stats.failure_report(3269, 0.62, false, &lent).unwrap();
        assert!(
            report.contains(&format!("{FAR}\n  By the allele they were assigned to:")),
            "{report}"
        );
        // Reads that hold such an allele unchanged are not far from it:
        // they have no flanks that could be learned. What helps then is
        // to search without flanks.
        let mut holding = stats.clone();
        for _ in 0..5 {
            holding.record(
                "IGHV1-69*01",
                Some(AffixSide::Suffix),
                true,
                true,
                String::new(),
            );
        }
        let report = holding.failure_report(3269, 0.62, false, &lent).unwrap();
        assert!(
            report.contains(
                "\n  5 of them hold an allele unchanged that has the flanks of another gene: IGHV1-69*01. Its own \
                 reads gave it none, because fewer than 3 reads that hold it show the same bases beside it (the \
                 reads end at the allele, or every read has other bases there). If the reads have no bases beside \
                 these genes that are the same in every read (reads cut to the gene), search the alleles as they \
                 are, in a run of their own: --flank-before 0 --flank-after 0.\n  By the allele they were assigned to:"
            ),
            "{report}"
        );
        assert!(
            !report.contains("database nearer to the donors"),
            "{report}"
        );
        // An allele so short that it lies in reads by chance: a read that
        // holds it says nothing.
        let by_chance = HashMap::from([("IGHV1-69*01", false)]);
        let report = holding
            .failure_report(3269, 0.62, false, &by_chance)
            .unwrap();
        assert!(
            report.contains(&FAR.replace("4 of them", "9 of them")),
            "{report}"
        );
        assert!(!report.contains("--flank-before 0"), "{report}");
        // Kept on request; nothing to say about identity when it was not the cause.
        let mut other = AlignmentStats::default();
        other.record(
            "IGHJ4*02",
            Some(AffixSide::Suffix),
            false,
            false,
            String::new(),
        );
        let report = other
            .failure_report(40, 0.75, true, &HashMap::new())
            .unwrap();
        assert!(report.starts_with(
            "The flanks of 1 of 40 sequences could not be cut off; those with enough reads are written under the sequences, without `sequence`, `db_distance` and ratios (--keep-untrimmed)."
        ));
        assert!(!report.contains("--min-flank-identity"));

        // Many alleles: the ten with most sequences, the rest counted.
        let mut many = AlignmentStats::default();
        for i in 0..13 {
            for _ in 0..=i {
                many.record(
                    &format!("IGHV{i}*01"),
                    Some(AffixSide::Suffix),
                    true,
                    false,
                    String::new(),
                );
            }
        }
        let report = many
            .failure_report(1000, 0.75, false, &HashMap::new())
            .unwrap();
        assert!(
            report.contains("\n    IGHV12*01      13  flank after the allele (13)\n"),
            "{report}"
        );
        assert!(
            report.ends_with(
                "and 3 more alleles with 6 sequences; --write-unfiltered lists every one"
            ),
            "{report}"
        );
    }
}
