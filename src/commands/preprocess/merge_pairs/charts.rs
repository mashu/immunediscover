//! The charts of a run in the log: what became of the pairs, and the
//! lengths of the merged reads.

use crate::commands::preprocess::percent;
use crate::logging::chart::{Bar, Bars};
use crate::logging::with_thousands;
use crate::pairs::outcome::REASONS;

use super::summary::{AtLength, Summary};

impl Summary {
    /// What happened to the pairs, as a chart: merged first, then every
    /// reason that occurred.
    pub fn outcomes_chart(&self) -> Bars {
        let share = |count: usize| format!("{:.1} %", percent(count, self.pairs));
        let mut bars = vec![Bar::new("merged", self.merged()).note(share(self.merged()))];
        for reason in &REASONS {
            let count = self.by_outcome[reason.index()];
            if count > 0 {
                bars.push(Bar::new(reason.in_words(), count).note(share(count)));
            }
        }
        Bars::new(
            format!(
                "What became of the read pairs ({} pairs)",
                with_thousands(self.pairs)
            ),
            bars,
        )
    }

    /// Lengths of the merged reads in at most a dozen classes.
    pub fn lengths_chart(&self) -> Option<Bars> {
        let shortest = self.lengths.iter().position(|count| *count > 0)?;
        let longest = self.lengths.len() - 1;
        let width = [1, 2, 5, 10, 20, 25, 50, 100, 200, 500, 1000]
            .into_iter()
            .find(|width| (longest / width) - (shortest / width) < 12)
            .unwrap_or(1000);
        let bars = (shortest / width..=longest / width)
            .map(|class| {
                let from = class * width;
                let to = (from + width - 1).min(self.lengths.len() - 1);
                let count: usize = self.lengths[from..=to].iter().sum();
                let label = if width == 1 {
                    from.to_string()
                } else {
                    format!("{from}-{}", from + width - 1)
                };
                // Beside the reads of a class: how sure they are.
                let mut class = AtLength::default();
                for at in self.by_length.iter().take(to + 1).skip(from) {
                    class.merged += at.merged;
                    class.not_merged_for_differences += at.not_merged_for_differences;
                    class.overlap += at.overlap;
                    class.expected_errors += at.expected_errors;
                }
                let bar = Bar::new(label, count);
                if class.merged == 0 {
                    return bar;
                }
                bar.note(format!(
                    "overlap {:.0}, {:.2} expected errors, {:.0} % merged",
                    class.overlap as f64 / class.merged as f64,
                    class.expected_errors / class.merged as f64,
                    percent(
                        class.merged,
                        class.merged + class.not_merged_for_differences
                    )
                ))
            })
            .collect();
        Some(Bars::new(
            "Length of the merged reads (bases); beside each: the mean overlap, the mean expected errors of a merged read, and the share of the pairs overlapping this way that were merged".to_string(),
            bars,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::super::summary::count_at;
    use super::*;

    #[test]
    fn lengths_are_shown_in_a_dozen_classes_at_most() {
        let mut summary = Summary::default();
        for (length, count) in [(301, 2), (352, 10), (410, 5), (599, 1)] {
            for _ in 0..count {
                count_at(&mut summary.lengths, length);
            }
        }
        let lines = summary.lengths_chart().unwrap().plain_lines();
        assert!(lines.len() <= 13, "{lines:?}");
        assert!(
            lines
                .iter()
                .any(|l| l.contains("350-374") && l.ends_with("10")),
            "{lines:?}"
        );
        assert!(
            lines
                .iter()
                .any(|l| l.contains("300-324") && l.ends_with('2')),
            "{lines:?}"
        );
        assert_eq!(Summary::default().lengths_chart(), None);

        let mut one = Summary::default();
        count_at(&mut one.lengths, 250);
        count_at(&mut one.lengths, 252);
        let lines = one.lengths_chart().unwrap().plain_lines();
        assert_eq!(lines.len(), 4, "{lines:?}");
    }
}
