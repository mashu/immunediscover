//! Removing database-extension affixes from BLAST query alignments.
//!
//! Database alleles are extended with the read context they are usually
//! found in, so BLAST alignments run past the allele ends. Each affix is
//! semi-globally aligned to the aligned read segment; if enough of the
//! affix matches, everything up to (prefix) or from (suffix) the affix is
//! cut off, leaving the candidate allele sequence.

use crate::align::{semiglobal, AlignedPair, EncodedDna};
use crate::distance::levenshtein;
use crate::error::{Error, Result};
use crate::frame::{format_float, round_digits};

const GAP_OPEN: i32 = -10;
const GAP_EXTEND: i32 = -1;
/// Shortest sequence accepted after trimming.
const MIN_CORE_LENGTH: usize = 10;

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

    fn title(self) -> &'static str {
        match self {
            AffixSide::Prefix => "Prefix",
            AffixSide::Suffix => "Suffix",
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
        self.record(subject, side, false, message);
    }

    fn record(
        &mut self,
        subject: &str,
        side: Option<AffixSide>,
        poor_match: bool,
        message: String,
    ) {
        self.failures.push(Failure {
            subject: subject.to_string(),
            side,
            poor_match,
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
    /// (`--keep-untrimmed`).
    pub fn failure_report(&self, sequences: usize, min_quality: f64, kept: bool) -> Option<String> {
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
                "they are reported without `sequence` and `db_distance` (--keep-untrimmed)."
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

        // Per allele: how many sequences, and at which end.
        let mut alleles: Vec<(&str, usize, usize, usize)> = Vec::new();
        for failure in &self.failures {
            let at = match alleles.iter().position(|a| a.0 == failure.subject) {
                Some(at) => at,
                None => {
                    alleles.push((&failure.subject, 0, 0, 0));
                    alleles.len() - 1
                }
            };
            alleles[at].1 += 1;
            match failure.side {
                Some(AffixSide::Prefix) => alleles[at].2 += 1,
                Some(AffixSide::Suffix) => alleles[at].3 += 1,
                None => {}
            }
        }
        alleles.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
        const LISTED: usize = 10;
        let width = alleles
            .iter()
            .take(LISTED)
            .map(|a| a.0.len())
            .max()
            .unwrap_or(0);
        let _ = write!(text, "\n  By the allele they were assigned to:");
        for (allele, count, before, after) in alleles.iter().take(LISTED) {
            let ends = match (*before, *after) {
                (0, 0) => String::new(),
                (b, 0) => format!("  flank before the allele ({b})"),
                (0, a) => format!("  flank after the allele ({a})"),
                (b, a) => format!("  flank before the allele ({b}), after it ({a})"),
            };
            let _ = write!(
                text,
                "\n    {allele:<width$}  {:>6}{ends}",
                with_thousands(*count)
            );
        }
        if alleles.len() > LISTED {
            let rest: usize = alleles.iter().skip(LISTED).map(|a| a.1).sum();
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

/// The part of the query on the far side of the aligned affix.
fn core_columns(
    pairs: &[AlignedPair],
    side: AffixSide,
) -> std::result::Result<&[AlignedPair], &'static str> {
    match side {
        AffixSide::Prefix => {
            let boundary = pairs
                .iter()
                .rposition(|p| p.0.is_some())
                .ok_or("No match found")?;
            if boundary + 1 >= pairs.len() {
                return Err("Query too short after trimming");
            }
            Ok(&pairs[boundary + 1..])
        }
        AffixSide::Suffix => {
            let boundary = pairs
                .iter()
                .position(|p| p.0.is_some())
                .ok_or("No match found")?;
            if boundary == 0 {
                return Err("Starts too early");
            }
            Ok(&pairs[..boundary])
        }
    }
}

/// Align `affix` to `query` and cut it off. Returns the remaining query
/// codes, or `None` (with the reason recorded) when trimming fails.
fn trim_one_affix(
    affix: &EncodedDna,
    query: EncodedDna,
    side: AffixSide,
    min_quality: f64,
    subject: &str,
    stats: &mut AlignmentStats,
) -> Option<EncodedDna> {
    if affix.is_empty() {
        return Some(query);
    }
    let label = side.label();
    let alignment = semiglobal(affix, &query, GAP_OPEN, GAP_EXTEND);
    let affix_columns: Vec<&AlignedPair> =
        alignment.pairs.iter().filter(|p| p.0.is_some()).collect();
    if affix_columns.is_empty() {
        stats.fail(
            subject,
            Some(side),
            format!("No {label} content in alignment"),
        );
        return None;
    }
    let matches = affix_columns.iter().filter(|p| p.0 == p.1).count();
    let quality = matches as f64 / affix_columns.len() as f64;
    if quality < min_quality {
        let percent = format_float(round_digits(quality * 100.0, 1));
        stats.record(
            subject,
            Some(side),
            true,
            format!("Poor {label} alignment quality ({percent}% match)"),
        );
        return None;
    }
    let core = match core_columns(&alignment.pairs, side) {
        Ok(core) => core,
        Err(reason) => {
            stats.fail(subject, Some(side), format!("{}: {reason}", side.title()));
            return None;
        }
    };
    let remaining: Vec<u8> = core.iter().filter_map(|p| p.1).collect();
    if remaining.is_empty() {
        stats.fail(
            subject,
            Some(side),
            format!("Empty core after {label} trimming"),
        );
        return None;
    }
    Some(EncodedDna::from_codes(remaining))
}

/// Outcome of trimming one clustered read segment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Trimmed {
    /// Trimmed sequence; empty when trimming failed.
    pub sequence: String,
    /// Edit distance to the reference allele; -1 when trimming failed.
    pub distance: i64,
}

impl Trimmed {
    fn failed() -> Self {
        Trimmed {
            sequence: String::new(),
            distance: -1,
        }
    }
}

/// Trim `prefix` and `suffix` off `query` and measure the edit distance of
/// what remains to `reference`.
pub fn trim_and_align(
    query: &str,
    prefix: &str,
    suffix: &str,
    reference: &str,
    min_quality: f64,
    subject: &str,
    stats: &mut AlignmentStats,
) -> Result<Trimmed> {
    let encode = |what: &str, text: &str| {
        EncodedDna::new(text).ok_or_else(|| {
            Error::invalid(format!(
                "{what} for {subject} contains a non-nucleotide character: {text}"
            ))
        })
    };
    let query = encode("Query sequence", query)?;
    let prefix = encode("Prefix", prefix)?;
    let suffix = encode("Suffix", suffix)?;

    if query.is_empty() {
        stats.fail(subject, None, "Empty query sequence".to_string());
        return Ok(Trimmed::failed());
    }
    stats.total_attempts += 1;

    let Some(without_prefix) = trim_one_affix(
        &prefix,
        query,
        AffixSide::Prefix,
        min_quality,
        subject,
        stats,
    ) else {
        return Ok(Trimmed::failed());
    };
    let Some(core) = trim_one_affix(
        &suffix,
        without_prefix,
        AffixSide::Suffix,
        min_quality,
        subject,
        stats,
    ) else {
        return Ok(Trimmed::failed());
    };
    if core.len() < MIN_CORE_LENGTH {
        // Counted as a prefix failure, as in the original.
        stats.fail(
            subject,
            Some(AffixSide::Prefix),
            format!(
                "Core sequence too short ({} < {MIN_CORE_LENGTH} nt)",
                core.len()
            ),
        );
        return Ok(Trimmed::failed());
    }
    stats.successful += 1;
    let sequence = EncodedDna::decode(core.codes());
    let distance = levenshtein(sequence.as_bytes(), reference.as_bytes()) as i64;
    Ok(Trimmed { sequence, distance })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn trim(query: &str, prefix: &str, suffix: &str, reference: &str) -> (Trimmed, AlignmentStats) {
        let mut stats = AlignmentStats::default();
        let out =
            trim_and_align(query, prefix, suffix, reference, 0.75, "S*01", &mut stats).unwrap();
        (out, stats)
    }

    #[test]
    fn exact_affixes_are_removed() {
        let core = "ACGTTGCAAGGCTTAACCGG";
        let query = format!("TTTTTTGGGG{core}CCCCAAAAAT");
        let (out, stats) = trim(&query, "TTTTTTGGGG", "CCCCAAAAAT", core);
        assert_eq!(out.sequence, core);
        assert_eq!(out.distance, 0);
        assert_eq!((stats.total_attempts, stats.successful), (1, 1));
    }

    #[test]
    fn empty_affixes_leave_the_query_untouched() {
        let (out, _) = trim("ACGTACGTACGT", "", "", "ACGTACGTACGA");
        assert_eq!(out.sequence, "ACGTACGTACGT");
        assert_eq!(out.distance, 1);
    }

    #[test]
    fn poor_affix_alignment_fails() {
        let (out, stats) = trim("ACGTACGTACGTACGTACGT", "GGGGGGGGGG", "", "ACGT");
        assert_eq!(out, Trimmed::failed());
        assert_eq!(stats.prefix_failures, 1);
        assert!(stats.failures[0]
            .message
            .starts_with("Poor prefix alignment quality"));
        assert!(stats.failures[0].poor_match);
    }

    #[test]
    fn failed_flanks_are_reported_with_their_alleles() {
        assert_eq!(
            AlignmentStats::default().failure_report(10, 0.62, false),
            None
        );

        let mut stats = AlignmentStats::default();
        for _ in 0..3 {
            stats.record("IGHV1-69*01", Some(AffixSide::Suffix), true, String::new());
        }
        stats.record("IGHV1-69*01", Some(AffixSide::Prefix), true, String::new());
        stats.record("IGHV3-23*04", Some(AffixSide::Prefix), false, String::new());
        let report = stats.failure_report(3269, 0.62, false).unwrap();
        assert_eq!(
            report,
            "The flanks of 5 of 3,269 sequences could not be cut off; they are not reported (--keep-untrimmed keeps them).\n  \
             In 4 of them a flank matches the read in less than 62% of its bases: a lower --min-flank-identity (now 0.62) accepts such flanks.\n  \
             By the allele they were assigned to:\n    \
             IGHV1-69*01       4  flank before the allele (1), after it (3)\n    \
             IGHV3-23*04       1  flank before the allele (1)"
        );
        // Kept on request; nothing to say about identity when it was not the cause.
        let mut other = AlignmentStats::default();
        other.record("IGHJ4*02", Some(AffixSide::Suffix), false, String::new());
        let report = other.failure_report(40, 0.75, true).unwrap();
        assert!(report.starts_with(
            "The flanks of 1 of 40 sequences could not be cut off; they are reported without `sequence` and `db_distance` (--keep-untrimmed)."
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
                    String::new(),
                );
            }
        }
        let report = many.failure_report(1000, 0.75, false).unwrap();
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

    #[test]
    fn short_core_and_bad_characters() {
        let (out, stats) = trim(
            "TTTTTTGGGGACGTACCCCAAAAAT",
            "TTTTTTGGGG",
            "CCCCAAAAAT",
            "ACGTA",
        );
        assert_eq!(out.distance, -1);
        assert_eq!(stats.prefix_failures, 1);
        let mut s = AlignmentStats::default();
        assert!(trim_and_align("AC!T", "", "", "ACGT", 0.75, "x", &mut s).is_err());
    }
}
