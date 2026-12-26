//! The outcome of the KI check: one line per gene segment and a verdict.

use std::fmt::Write;

use super::allele_recovery::RecoveryReport;

/// What the check found for one gene segment.
#[derive(Debug, Clone)]
pub struct Segment {
    pub report: RecoveryReport,
    /// Time discovery took; `None` when existing tables were scored.
    pub seconds: Option<f64>,
}

/// What decides whether the check passes.
#[derive(Debug, Clone, Copy, Default)]
pub struct Limits {
    /// Missed targets do not fail the check.
    pub allow_misses: bool,
    /// Highest accepted share (%) of new sequences that are not targets.
    pub max_other_rate: Option<f64>,
}

/// The outcome over all checked segments.
#[derive(Debug, Clone)]
pub struct Verdict<'a> {
    /// What was checked, for the heading (program version, aligner).
    pub subject: String,
    pub segments: &'a [Segment],
    pub limits: Limits,
}

impl Verdict<'_> {
    /// The held-out alleles that were not found, as `(segment, allele)`.
    pub fn missed(&self) -> Vec<(&'static str, &str)> {
        self.segments
            .iter()
            .flat_map(|segment| {
                segment
                    .report
                    .missing_targets
                    .iter()
                    .map(|allele| (segment.report.gene.as_str(), allele.as_str()))
            })
            .collect()
    }

    /// Segments with more non-target sequences than the limit accepts.
    fn over_the_limit(&self) -> Vec<(&'static str, f64, f64)> {
        let Some(limit) = self.limits.max_other_rate else {
            return Vec::new();
        };
        self.segments
            .iter()
            .map(|segment| {
                (
                    segment.report.gene.as_str(),
                    segment.report.false_positive_rate(),
                )
            })
            .filter(|(_, rate)| *rate > limit)
            .map(|(gene, rate)| (gene, rate, limit))
            .collect()
    }

    /// Segments without any target: nothing was checked there.
    fn without_targets(&self) -> Vec<&'static str> {
        self.segments
            .iter()
            .filter(|segment| segment.report.target_alleles.is_empty())
            .map(|segment| segment.report.gene.as_str())
            .collect()
    }

    /// The number of target alleles over all segments.
    fn targets(&self) -> usize {
        self.segments
            .iter()
            .map(|segment| segment.report.unique_target_count())
            .sum()
    }

    pub fn passed(&self) -> bool {
        (self.limits.allow_misses || self.missed().is_empty())
            && self.over_the_limit().is_empty()
            && self.targets() > 0
    }

    /// The table of segments and the verdict below it.
    pub fn format(&self) -> String {
        let mut out = String::new();
        let rule = "=".repeat(78);
        let _ = writeln!(out, "{rule}");
        let _ = writeln!(out, "KI check of {}", self.subject);
        let _ = writeln!(out, "{rule}");
        let _ = writeln!(
            out,
            "{:<8} {:>8} {:>10} {:>7} {:>20} {:>12}",
            "Segment", "Targets", "Recovered", "Missed", "Other new sequences", "Time"
        );
        for segment in self.segments {
            let report = &segment.report;
            let _ = writeln!(
                out,
                "{:<8} {:>8} {:>10} {:>7} {:>20} {:>12}",
                report.gene.as_str(),
                report.unique_target_count(),
                report.unique_found_count(),
                report.missing_targets.len(),
                report.false_positives.len(),
                segment.seconds.map(duration).unwrap_or_default()
            );
        }
        let _ = writeln!(out, "{}", "-".repeat(78));
        let _ = writeln!(
            out,
            "Targets: alleles of the cohort held out of the database. Other new sequences:"
        );
        let _ = writeln!(
            out,
            "reported sequences outside the database that are not targets."
        );
        let _ = writeln!(out);

        // What was found, then why the check fails, if it does.
        let missed = self.missed();
        let targets = self.targets();
        let alleles = if targets == 1 { "allele" } else { "alleles" };
        let mut reasons: Vec<String> = Vec::new();
        for gene in self.without_targets() {
            let _ = writeln!(
                out,
                "{gene}: the check folder names no target allele, so nothing was checked."
            );
        }
        if targets == 0 {
            reasons.push("there is no target allele to look for".to_string());
        } else if missed.is_empty() {
            let _ = writeln!(
                out,
                "{}",
                if targets == 1 {
                    "The target allele was recovered.".to_string()
                } else {
                    format!("All {targets} target alleles were recovered.")
                }
            );
        } else {
            let lost = format!(
                "{} of {targets} target {alleles} {} not recovered",
                missed.len(),
                if missed.len() == 1 { "was" } else { "were" }
            );
            let _ = writeln!(out, "{lost}:");
            for (gene, allele) in &missed {
                let _ = writeln!(out, "  {gene}  {allele}");
            }
            if !self.limits.allow_misses {
                reasons.push(lost);
            }
        }
        for (gene, rate, limit) in self.over_the_limit() {
            reasons.push(format!(
                "{gene}: {rate:.1}% of the new sequences are not targets (limit {limit}%)"
            ));
        }
        let _ = writeln!(out);
        if reasons.is_empty() {
            let _ = writeln!(out, "PASS");
        } else {
            let _ = writeln!(out, "FAIL: {}.", reasons.join("; "));
        }
        out
    }
}

/// A duration in the units a person reads: `45 s`, `3 min 12 s`, `1 h 4 min`.
pub fn duration(seconds: f64) -> String {
    let total = seconds.round().max(0.0) as u64;
    let (hours, minutes, seconds) = (total / 3600, total % 3600 / 60, total % 60);
    if hours > 0 {
        format!("{hours} h {minutes} min")
    } else if minutes > 0 {
        format!("{minutes} min {seconds} s")
    } else {
        format!("{seconds} s")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::check::allele_recovery::GeneKind;
    use std::collections::{BTreeMap, BTreeSet};

    fn set(names: &[&str]) -> BTreeSet<String> {
        names.iter().map(|name| name.to_string()).collect()
    }

    fn segment(gene: GeneKind, targets: &[&str], found: &[&str], other: &[&str]) -> Segment {
        let target_alleles = set(targets);
        let found_targets = set(found);
        let false_positives = set(other);
        Segment {
            report: RecoveryReport {
                gene,
                missing_targets: target_alleles.difference(&found_targets).cloned().collect(),
                new_sequences: found_targets.union(&false_positives).cloned().collect(),
                target_alleles,
                in_database: BTreeSet::new(),
                found_targets,
                false_positives,
                per_gene: BTreeMap::new(),
            },
            seconds: Some(192.4),
        }
    }

    #[test]
    fn all_targets_recovered_passes() {
        let segments = [
            segment(GeneKind::V, &["a_S1", "b_S2"], &["a_S1", "b_S2"], &["c_S3"]),
            segment(GeneKind::J, &["j_S4"], &["j_S4"], &[]),
        ];
        let verdict = Verdict {
            subject: "immunediscover 0.7.0, reads assigned by the built-in aligner".into(),
            segments: &segments,
            limits: Limits::default(),
        };
        assert!(verdict.passed());
        let text = verdict.format();
        assert!(text.contains("KI check of immunediscover 0.7.0"), "{text}");
        assert!(
            text.ends_with("All 3 target alleles were recovered.\n\nPASS\n"),
            "{text}"
        );
        let row = text.lines().find(|line| line.starts_with("V ")).unwrap();
        assert_eq!(
            row.split_whitespace().collect::<Vec<_>>(),
            ["V", "2", "2", "0", "1", "3", "min", "12", "s"]
        );
    }

    #[test]
    fn a_missed_target_fails_and_is_named() {
        let segments = [segment(GeneKind::V, &["a_S1", "b_S2"], &["a_S1"], &[])];
        let mut verdict = Verdict {
            subject: "x".into(),
            segments: &segments,
            limits: Limits::default(),
        };
        assert!(!verdict.passed());
        let text = verdict.format();
        assert!(
            text.ends_with(
                "1 of 2 target alleles was not recovered:\n  V  b_S2\n\n\
                 FAIL: 1 of 2 target alleles was not recovered.\n"
            ),
            "{text}"
        );
        // Misses can be allowed; they are still named.
        verdict.limits.allow_misses = true;
        assert!(verdict.passed());
        assert!(
            verdict.format().ends_with("  V  b_S2\n\nPASS\n"),
            "{}",
            verdict.format()
        );
    }

    #[test]
    fn too_many_other_sequences_fail_when_a_limit_is_set() {
        let segments = [segment(
            GeneKind::D,
            &["a_S1"],
            &["a_S1"],
            &["x_S8", "y_S9"],
        )];
        let mut verdict = Verdict {
            subject: "x".into(),
            segments: &segments,
            limits: Limits::default(),
        };
        assert!(verdict.passed());
        verdict.limits.max_other_rate = Some(50.0);
        assert!(!verdict.passed());
        let text = verdict.format();
        assert!(
            text.ends_with(
                "The target allele was recovered.\n\n\
                 FAIL: D: 66.7% of the new sequences are not targets (limit 50%).\n"
            ),
            "{text}"
        );
    }

    #[test]
    fn a_segment_without_targets_is_pointed_out_and_none_at_all_fails() {
        let mut segments = vec![
            segment(GeneKind::V, &["a_S1"], &["a_S1"], &[]),
            segment(GeneKind::J, &[], &[], &["x_S8"]),
        ];
        let text = Verdict {
            subject: "x".into(),
            segments: &segments,
            limits: Limits::default(),
        }
        .format();
        assert!(
            text.ends_with(
                "J: the check folder names no target allele, so nothing was checked.\n\
                 The target allele was recovered.\n\nPASS\n"
            ),
            "{text}"
        );

        segments.remove(0);
        let verdict = Verdict {
            subject: "x".into(),
            segments: &segments,
            limits: Limits::default(),
        };
        assert!(!verdict.passed());
        assert!(
            verdict
                .format()
                .ends_with("FAIL: there is no target allele to look for.\n"),
            "{}",
            verdict.format()
        );
    }

    #[test]
    fn durations_are_written_for_people() {
        assert_eq!(duration(4.4), "4 s");
        assert_eq!(duration(192.4), "3 min 12 s");
        assert_eq!(duration(3840.0), "1 h 4 min");
    }
}
