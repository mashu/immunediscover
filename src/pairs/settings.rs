//! What decides whether and how a pair is merged, and the refusal of
//! settings that chance alone would keep.

use super::limits::{Limits, MOST_BY_CHANCE};

/// What decides whether and how a pair is merged.
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    /// Bases of this quality or lower at the end of a read form its tail.
    pub tail_quality: u8,
    /// A tail is cut off when it has at least this many bases.
    pub min_tail: usize,
    /// A read shorter than this after the tail is cut ends the pair.
    pub min_length: usize,
    /// Fewest bases of the overlap that both reads must have read.
    pub min_overlap: usize,
    /// Most of these bases on which the reads may differ; `None`: any
    /// number.
    pub max_differences: Option<usize>,
    /// Smallest share of these bases on which the reads must agree (0
    /// to 1); 0: any share.
    pub min_identity: f64,
    /// Leave out pairs in which a read runs past the start of the other.
    pub discard_staggered: bool,
    pub min_merged_length: Option<usize>,
    pub max_merged_length: Option<usize>,
    /// Leave out merged reads with a base below this quality.
    pub min_quality: Option<u8>,
    /// Highest quality written for a merged base.
    pub max_quality: u8,
}

/// [`super::outcome::Report::would_merge`] speaks of no share of the overlap below this
/// many per cent.
pub const LOWEST_PERCENT: usize = 50;
/// The share of the overlap on which the two reads must agree unless
/// another is asked for. It is the only limit on their differences
/// unless a number of differing bases is set too: a number that fits a
/// short overlap leaves out the pairs with a long one, whose poor ends
/// lie in it.
pub const USUAL_MIN_IDENTITY: f64 = 0.9;

/// A share as per cent, with the digits it was given with: 0.9 is
/// "90", 0.875 is "87.5".
fn in_percent(share: f64) -> String {
    let text = format!("{:.8}", 100.0 * share);
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl Settings {
    /// The settings by the names of their options, each with its value
    /// as it would be typed; empty for a limit that is not set.
    pub fn named(&self) -> Vec<(&'static str, String)> {
        let or_none = |value: Option<String>| value.unwrap_or_default();
        vec![
            ("tail-quality", self.tail_quality.to_string()),
            ("min-tail", self.min_tail.to_string()),
            ("min-length", self.min_length.to_string()),
            ("min-overlap", self.min_overlap.to_string()),
            ("min-identity", self.min_identity.to_string()),
            (
                "max-differences",
                or_none(self.max_differences.map(|most| most.to_string())),
            ),
            ("discard-staggered", self.discard_staggered.to_string()),
            (
                "min-merged-length",
                or_none(self.min_merged_length.map(|bases| bases.to_string())),
            ),
            (
                "max-merged-length",
                or_none(self.max_merged_length.map(|bases| bases.to_string())),
            ),
            (
                "min-quality",
                or_none(self.min_quality.map(|quality| quality.to_string())),
            ),
            ("max-quality", self.max_quality.to_string()),
        ]
    }

    /// The limits an overlap must keep.
    pub fn limits(&self) -> Limits {
        Limits {
            min_overlap: self.min_overlap,
            min_identity: self.min_identity,
            max_differences: self.max_differences,
        }
    }

    /// Why no pairs can be merged with these settings, as a sentence
    /// that names the options; `None` when they can.
    ///
    /// The limits on the overlap must be limits that chance does not
    /// keep ([`Limits::are_sure`]): with others, reads that have nothing
    /// in common would be merged, and reads that overlap would fit in
    /// more than one way.
    pub fn refusal(&self) -> Option<String> {
        if let (Some(min), Some(max)) = (self.min_merged_length, self.max_merged_length) {
            if min > max {
                return Some(format!(
                    "--min-merged-length ({min}) is larger than --max-merged-length ({max}): no read can be both. Give the shortest and the longest merged read to keep"
                ));
            }
        }
        let limits = self.limits();
        let by_chance = limits.kept_by_chance();
        if by_chance <= MOST_BY_CHANCE {
            return None;
        }
        let number = self
            .max_differences
            .map(|most| format!(" and --max-differences {most}"))
            .unwrap_or_default();
        let how_often = if by_chance >= 0.5 {
            "in most pairs".to_string()
        } else {
            format!("in about 1 pair of {:.0}", (1.0 / by_chance).round())
        };
        let mut advice = Vec::new();
        if let Some(bases) = limits.least_sure_overlap(self.min_overlap) {
            advice.push(format!(
                "with --min-identity {}{number}, give --min-overlap {bases} or more",
                self.min_identity
            ));
        }
        if let Some(percent) = limits.least_sure_percent() {
            advice.push(format!(
                "with --min-overlap {}{number}, give --min-identity {} or more",
                self.min_overlap,
                percent as f64 / 100.0
            ));
        }
        let advice = if advice.is_empty() {
            "Give a longer --min-overlap and a higher --min-identity".to_string()
        } else {
            let mut advice = advice.join("; or ");
            if let Some(first) = advice.get_mut(..1) {
                first.make_ascii_uppercase();
            }
            advice
        };
        Some(format!(
            "--min-overlap {} with --min-identity {}{number} would merge reads that do not overlap: two reads that have nothing in common keep these limits by chance {how_often}, and limits are accepted when at most 1 such pair of {:.0} keeps them. {advice}",
            self.min_overlap,
            self.min_identity,
            1.0 / MOST_BY_CHANCE,
        ))
    }

    /// Why an overlap in which both reads have read `compared` bases and
    /// differ at `differences` of them is not within the limits on the
    /// differences, in a sentence or two; `None` when it is. A limit
    /// that is set and kept is named too, so that it shows which of two
    /// limits leaves a pair out.
    pub fn why_not(&self, compared: usize, differences: usize) -> Option<String> {
        if self.limits().allows(compared, differences) || compared == 0 {
            return None;
        }
        let agreeing = compared.saturating_sub(differences);
        let number = self.max_differences.map(|most| {
            let bases = if differences == 1 { "base" } else { "bases" };
            if differences > most {
                let are = if most == 1 { "is" } else { "are" };
                format!("The reads differ at {differences} {bases} of the overlap, and at most {most} {are} allowed.")
            } else {
                format!("The reads differ at {differences} {bases} of the overlap, which is allowed (at most {most}).")
            }
        });
        // After the number the share speaks of "them" and "it"; alone,
        // of the reads and the overlap.
        let (who, of_what) = if number.is_some() {
            ("They", "it")
        } else {
            ("The reads", "the overlap")
        };
        let share = (self.min_identity > 0.0).then(|| {
            let asked = in_percent(self.min_identity);
            let enough = super::limits::agree_on(agreeing, compared, self.min_identity);
            let percent = 100.0 * agreeing as f64 / compared as f64;
            // Enough digits to tell the share from the limit it misses.
            let written = (1..=9)
                .map(|digits| format!("{percent:.digits$}"))
                .find(|written| {
                    enough || written.trim_end_matches('0').trim_end_matches('.') != asked
                })
                .unwrap_or_else(|| percent.to_string());
            if enough {
                format!("{who} agree on {written} % of {of_what}, which is enough (at least {asked} %).")
            } else {
                format!("{who} agree on {written} % of {of_what}, and at least {asked} % is asked for.")
            }
        });
        Some(
            [number, share]
                .into_iter()
                .flatten()
                .collect::<Vec<String>>()
                .join(" "),
        )
    }

    /// The limits on the differences in words: "at more than 5 bases or
    /// on more than 10 % of the overlap".
    pub fn limits_in_words(&self) -> String {
        let number = self
            .max_differences
            .map(|most| format!("at more than {most} bases"));
        let share = (self.min_identity > 0.0).then(|| {
            format!(
                "on more than {} % of the overlap",
                in_percent(1.0 - self.min_identity)
            )
        });
        match (number, share) {
            (Some(number), Some(share)) => format!("{number} or {share}"),
            (Some(one), None) | (None, Some(one)) => one,
            (None, None) => "more than any limit (none is set)".to_string(),
        }
    }
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            tail_quality: 2,
            min_tail: 5,
            min_length: 64,
            min_overlap: 16,
            max_differences: None,
            min_identity: USUAL_MIN_IDENTITY,
            discard_staggered: false,
            min_merged_length: None,
            max_merged_length: None,
            min_quality: None,
            max_quality: 42,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pair that is left out is told which limit it misses, and which
    /// it keeps.
    #[test]
    fn a_pair_left_out_is_told_which_limit_it_misses() {
        let both = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        assert_eq!(both.why_not(100, 5), None);
        assert_eq!(
            both.why_not(130, 8).unwrap(),
            "The reads differ at 8 bases of the overlap, and at most 5 are allowed. They agree on 93.8 % of it, which is enough (at least 90 %)."
        );
        assert_eq!(
            both.why_not(20, 3).unwrap(),
            "The reads differ at 3 bases of the overlap, which is allowed (at most 5). They agree on 85.0 % of it, and at least 90 % is asked for."
        );
        // As the settings are when nothing is asked for.
        let share_alone = Settings::default();
        assert_eq!(share_alone.why_not(130, 8), None);
        assert_eq!(
            share_alone.why_not(130, 20).unwrap(),
            "The reads agree on 84.6 % of the overlap, and at least 90 % is asked for."
        );
        // A share that misses the limit by little is written out.
        assert_eq!(
            share_alone.why_not(10_000, 1001).unwrap(),
            "The reads agree on 89.99 % of the overlap, and at least 90 % is asked for."
        );
        // A limit is said with the digits it was given with.
        let finer = Settings {
            min_identity: 0.875,
            ..Settings::default()
        };
        assert_eq!(finer.why_not(40, 5), None);
        assert_eq!(
            finer.why_not(40, 6).unwrap(),
            "The reads agree on 85.0 % of the overlap, and at least 87.5 % is asked for."
        );
        assert_eq!(
            finer.limits_in_words(),
            "on more than 12.5 % of the overlap"
        );
        let number_alone = Settings {
            max_differences: Some(1),
            min_identity: 0.0,
            ..Settings::default()
        };
        assert_eq!(
            number_alone.why_not(40, 2).unwrap(),
            "The reads differ at 2 bases of the overlap, and at most 1 is allowed."
        );
    }

    /// Limits that reads keep by chance are refused, with the limits to
    /// give instead: the shortest overlap is 6 bases at any share (all
    /// of 6 bases agree by chance in one way of 4096, all of 5 in one
    /// of 1024, and there are two ways for every length).
    #[test]
    fn limits_that_chance_keeps_are_refused_with_what_to_give() {
        let with =
            |min_overlap: usize, min_identity: f64, max_differences: Option<usize>| Settings {
                min_overlap,
                min_identity,
                max_differences,
                ..Settings::default()
            };
        assert_eq!(Settings::default().refusal(), None);
        for (min_overlap, min_identity) in [(16, 0.8), (16, 0.7), (8, 0.9), (6, 0.9), (6, 1.0)] {
            assert_eq!(
                with(min_overlap, min_identity, None).refusal(),
                None,
                "{min_overlap} {min_identity}"
            );
        }
        // No share with a number of differing bases is fine too.
        assert_eq!(with(16, 0.0, Some(2)).refusal(), None);

        let said = with(5, 0.9, None).refusal().unwrap();
        assert!(
            said.starts_with(
                "--min-overlap 5 with --min-identity 0.9 would merge reads that do not overlap: two reads that have nothing in common keep these limits by chance in about 1 pair of "
            ),
            "{said}"
        );
        assert!(
            said.ends_with(
                ", and limits are accepted when at most 1 such pair of 1000 keeps them. With --min-identity 0.9, give --min-overlap 6 or more"
            ),
            "{said}"
        );
        let said = with(1, 1.0, None).refusal().unwrap();
        assert!(
            said.contains("by chance in most pairs")
                && said.ends_with("With --min-identity 1, give --min-overlap 6 or more"),
            "{said}"
        );
        // A share that is too low: a longer overlap or a higher share.
        // What is advised is accepted, and the next below it is not.
        let low = with(16, 0.5, None);
        let said = low.refusal().unwrap();
        let limits = low.limits();
        let bases = limits.least_sure_overlap(16).unwrap();
        let percent = limits.least_sure_percent().unwrap();
        assert!(
            bases > 16 && (51..100).contains(&percent),
            "{bases} {percent}"
        );
        assert!(
            said.ends_with(&format!(
                "With --min-identity 0.5, give --min-overlap {bases} or more; or with --min-overlap 16, give --min-identity {} or more",
                percent as f64 / 100.0
            )),
            "{said}"
        );
        assert_eq!(with(bases, 0.5, None).refusal(), None);
        assert!(with(bases - 1, 0.5, None).refusal().is_some());
        assert_eq!(with(16, percent as f64 / 100.0, None).refusal(), None);
        assert!(with(16, (percent - 1) as f64 / 100.0, None)
            .refusal()
            .is_some());
        // No limit on the differences at all.
        let said = with(16, 0.0, None).refusal().unwrap();
        assert!(
            said.contains("in most pairs")
                && said.ends_with(&format!(
                    "With --min-overlap 16, give --min-identity {} or more",
                    percent as f64 / 100.0
                )),
            "{said}"
        );
        // The number of differing bases is named when it is set.
        let said = with(4, 0.9, Some(1)).refusal().unwrap();
        assert!(
            said.starts_with(
                "--min-overlap 4 with --min-identity 0.9 and --max-differences 1 would merge"
            ) && said.ends_with(
                "With --min-identity 0.9 and --max-differences 1, give --min-overlap 6 or more"
            ),
            "{said}"
        );
        // The shortest and the longest merged read.
        let crossed = Settings {
            min_merged_length: Some(300),
            max_merged_length: Some(200),
            ..Settings::default()
        };
        assert_eq!(
            crossed.refusal().unwrap(),
            "--min-merged-length (300) is larger than --max-merged-length (200): no read can be both. Give the shortest and the longest merged read to keep"
        );
    }

    #[test]
    fn a_limit_applies_when_it_is_given() {
        // Nothing asked for: the share of the overlap alone, whatever
        // the number of differing bases.
        let usual = Settings::default();
        assert_eq!((usual.max_differences, usual.min_identity), (None, 0.9));
        let limits = usual.limits();
        assert!(limits.allows(130, 13) && !limits.allows(130, 14) && !limits.allows(40, 5));
        assert_eq!(usual.limits_in_words(), "on more than 10 % of the overlap");
        // With a number too, both must hold.
        let both = Settings {
            max_differences: Some(5),
            ..Settings::default()
        };
        let limits = both.limits();
        assert!(limits.allows(100, 5) && !limits.allows(100, 6) && !limits.allows(40, 5));
        assert_eq!(
            both.limits_in_words(),
            "at more than 5 bases or on more than 10 % of the overlap"
        );
        let by_share = Settings {
            max_differences: None,
            min_identity: 0.8,
            ..Settings::default()
        };
        let limits = by_share.limits();
        assert!(limits.allows(150, 30) && !limits.allows(150, 31));
        assert_eq!(
            by_share.limits_in_words(),
            "on more than 20 % of the overlap"
        );
        let by_number = Settings {
            max_differences: Some(12),
            min_identity: 0.0,
            ..Settings::default()
        };
        let limits = by_number.limits();
        assert!(limits.allows(20, 12) && !limits.allows(200, 13));
        assert_eq!(by_number.limits_in_words(), "at more than 12 bases");
        // The settings by the names of their options.
        let named = by_number.named();
        assert!(named.contains(&("min-identity", "0".to_string())));
        assert!(named.contains(&("max-differences", "12".to_string())));
        assert!(usual.named().contains(&("min-identity", "0.9".to_string())));
        assert!(usual.named().contains(&("max-differences", String::new())));
    }
}
