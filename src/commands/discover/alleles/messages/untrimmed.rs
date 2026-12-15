//! What is said of the rows whose flanks could not be cut off.

use std::collections::HashMap;

use super::flanks::AS_THEY_ARE;
use crate::commands::discover::alleles::flanks::versions::MIN_READS;
use crate::commands::discover::alleles::trim::*;
use crate::frame::round_digits;
use crate::logging::{some_of, with_thousands};
use std::fmt::Write as _;

/// How many alleles are named in the message, and listed with their
/// sequences.
const LISTED: usize = 10;

impl AlignmentStats {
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
        if self.failures.is_empty() {
            return None;
        }
        let mut text = self.how_many_failed(sequences, kept);
        self.say_poor_matches(&mut text, min_quality);
        let alleles = tallies(&self.failures);
        say_flanks_of_another_gene(&mut text, &alleles, of_another_gene);
        say_by_allele(&mut text, &alleles);
        Some(text)
    }

    /// How many sequences failed, and what becomes of them.
    fn how_many_failed(&self, sequences: usize, kept: bool) -> String {
        format!(
            "The flanks of {} of {} could not be cut off; {}",
            with_thousands(self.failures.len()),
            super::numbered(sequences, "sequence", "sequences"),
            if kept {
                "those with enough reads are written under the sequences, without `sequence`, `db_distance` and ratios (--keep-untrimmed)."
            } else {
                "they are not reported (--keep-untrimmed keeps them)."
            }
        )
    }

    /// How many failed because a flank matches the read too poorly, and
    /// what accepts such flanks.
    fn say_poor_matches(&self, text: &mut String, min_quality: f64) {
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
    }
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

/// The failed sequences by allele, the allele with most first.
fn tallies(failures: &[Failure]) -> Vec<Tally<'_>> {
    let mut alleles: Vec<Tally> = Vec::new();
    for failure in failures {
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
    alleles
}

/// The first [`LISTED`] names of the alleles.
fn named(alleles: &[&Tally]) -> String {
    let names: Vec<&str> = alleles.iter().map(|tally| tally.allele).collect();
    some_of(&names, LISTED)
}

/// Flanks of another gene need not fit: say so, and what helps.
/// Where the reads hold the allele itself, they have no flanks
/// that could be learned; elsewhere the alleles are far from them.
fn say_flanks_of_another_gene(
    text: &mut String,
    alleles: &[Tally],
    of_another_gene: &HashMap<&str, bool>,
) {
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
             as they are, in a run of their own: {AS_THEY_ARE}.",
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
}

/// The first [`LISTED`] alleles with their failed sequences and the
/// flanks that failed; how many more there are.
fn say_by_allele(text: &mut String, alleles: &[Tally]) {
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
}

#[cfg(test)]
mod tests {
    use super::*;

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
                 are, in a run of their own: --flank-before 0 --flank-after 0 --min-edge 0 (a read that was cut \
                 to the gene ends where the allele ends, so --min-edge has to be 0).\n  By the allele they were \
                 assigned to:"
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
