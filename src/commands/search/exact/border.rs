//! Keeping the reported neighbourhood clear of the read ends.
//!
//! The outermost `border` bases of a read (typically primer or index
//! sequence) are not the donor's, and where a read ends its neighbourhood
//! is cut short. With `--read-border` the bases reported on the side of
//! the recombination signal must lie before those bases, all of them: a
//! match of which they reach into a border, or over the end of the read,
//! is rejected. The number of bases is that of `--rss-side-bases`,
//! optionally reduced per gene (`--adjust-rss-side`), or what the parts
//! of the signal named with `--rss` reach.

use std::collections::HashMap;

use crate::seq::GeneType;

/// Per-gene extension lengths chosen by calibration.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PerGeneExtension {
    pub prefix: HashMap<String, usize>,
    pub suffix: HashMap<String, usize>,
}

impl PerGeneExtension {
    pub fn prefix_for(&self, gene: &str, default: usize) -> usize {
        self.prefix.get(gene).copied().unwrap_or(default)
    }

    pub fn suffix_for(&self, gene: &str, default: usize) -> usize {
        self.suffix.get(gene).copied().unwrap_or(default)
    }

    pub fn n_genes(&self) -> usize {
        let mut genes: Vec<&String> = self.prefix.keys().chain(self.suffix.keys()).collect();
        genes.sort();
        genes.dedup();
        genes.len()
    }
}

/// Geometry of one match inside its read (1-based, inclusive).
#[derive(Debug, Clone, Copy)]
pub struct MatchSpan {
    pub start: i64,
    pub end: i64,
    pub read_length: i64,
}

impl MatchSpan {
    pub fn new(start: usize, end: usize, read_length: usize) -> Self {
        MatchSpan {
            start: start as i64,
            end: end as i64,
            read_length: read_length as i64,
        }
    }

    /// Last position of the left border.
    fn left_border_end(&self, border: i64) -> i64 {
        border.min(self.read_length)
    }

    /// First position of the right border.
    fn right_border_start(&self, border: i64) -> i64 {
        (self.read_length - border + 1).max(1)
    }

    /// Whether the `bases` before the match are not all there clear of
    /// the left border. Nothing to report is never in the way.
    fn upstream_reaches_border(&self, bases: i64, border: i64) -> bool {
        bases > 0 && self.start - bases <= self.left_border_end(border)
    }

    /// The same for the `bases` after the match and the right border.
    fn downstream_reaches_border(&self, bases: i64, border: i64) -> bool {
        bases > 0 && self.end + bases >= self.right_border_start(border)
    }
}

/// Whether the bases reported on the signal side of a match are not all
/// there clear of the read borders: `upstream` bases before the match (J
/// and D) and `downstream` bases after it (V and D).
///
/// One rule for every way of choosing the number of bases: a match is in
/// the way of a border when the bases reach into it, and also when the
/// read ends before them, so that fewer would be reported. A side of
/// which no base is reported is clear wherever the match lies.
pub fn reaches_border(
    span: MatchSpan,
    gene: GeneType,
    upstream: usize,
    downstream: usize,
    border: usize,
) -> bool {
    let border = border as i64;
    if border <= 0 {
        return false;
    }
    let (upstream, downstream) = (upstream as i64, downstream as i64);
    match gene {
        GeneType::V => span.downstream_reaches_border(downstream, border),
        GeneType::J => span.upstream_reaches_border(upstream, border),
        GeneType::D => {
            span.upstream_reaches_border(upstream, border)
                || span.downstream_reaches_border(downstream, border)
        }
    }
}

/// Longest border-safe extension lengths for one match: `(upstream, downstream)`.
/// A side that is irrelevant for the gene type is `None`.
pub fn allowed_lengths(
    span: MatchSpan,
    gene: GeneType,
    extension: usize,
    border: usize,
) -> (Option<usize>, Option<usize>) {
    let (ext, border) = (extension as i64, border as i64);
    let upstream = || ext.min((span.start - 1 - span.left_border_end(border)).max(0)) as usize;
    let downstream = || ext.min((span.right_border_start(border) - 1 - span.end).max(0)) as usize;
    match gene {
        GeneType::V => (None, Some(downstream())),
        GeneType::J => (Some(upstream()), None),
        GeneType::D => (Some(upstream()), Some(downstream())),
    }
}

/// The extension length that keeps at least a fraction `safe_fraction` of
/// the observed matches clear of the border.
pub fn safe_quantile(values: &[usize], safe_fraction: f64, fallback: usize) -> usize {
    if values.is_empty() {
        return fallback;
    }
    let mut sorted = values.to_vec();
    sorted.sort_unstable();
    let rank = ((1.0 - safe_fraction) * sorted.len() as f64).ceil() as usize;
    sorted[rank.clamp(1, sorted.len()) - 1]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn v_extension_into_right_border_is_rejected() {
        // Read of 100, border 10 -> right border starts at 91.
        let near = MatchSpan::new(40, 85, 100);
        assert!(reaches_border(near, GeneType::V, 10, 10, 10));
        assert!(!reaches_border(near, GeneType::V, 5, 5, 10));
        assert!(!reaches_border(near, GeneType::V, 10, 10, 0));
        assert!(!reaches_border(near, GeneType::J, 10, 10, 10));
    }

    #[test]
    fn j_and_d_check_the_upstream_side() {
        let near_start = MatchSpan::new(15, 60, 100);
        assert!(reaches_border(near_start, GeneType::J, 6, 6, 10));
        assert!(!reaches_border(near_start, GeneType::J, 4, 4, 10));
        assert!(reaches_border(near_start, GeneType::D, 6, 6, 10));
        // Each side of a D gene has its own number of bases.
        assert!(!reaches_border(near_start, GeneType::D, 4, 30, 10));
        assert!(reaches_border(near_start, GeneType::D, 4, 31, 10));
    }

    #[test]
    fn a_read_that_ends_before_the_bases_is_rejected_like_one_whose_bases_reach_the_border() {
        // The allele ends with the read: none of the 7 bases is there.
        let at_end = MatchSpan::new(40, 100, 100);
        assert!(reaches_border(at_end, GeneType::V, 0, 7, 10));
        // The read ends 4 bases after the allele.
        let cut = MatchSpan::new(40, 96, 100);
        assert!(reaches_border(cut, GeneType::V, 0, 7, 10));
        // The same at the start of a read, for J.
        let at_start = MatchSpan::new(1, 50, 100);
        assert!(reaches_border(at_start, GeneType::J, 7, 0, 10));
        // Exactly clear: bases 84 to 90, the border starts at 91.
        let clear = MatchSpan::new(40, 83, 100);
        assert!(!reaches_border(clear, GeneType::V, 0, 7, 10));
        assert!(reaches_border(clear, GeneType::V, 0, 8, 10));
    }

    #[test]
    fn nothing_to_report_is_never_in_the_way() {
        // A gene whose bases were shortened to none (--adjust-rss-side)
        // keeps every read, wherever the allele lies.
        let at_end = MatchSpan::new(40, 100, 100);
        assert!(!reaches_border(at_end, GeneType::V, 0, 0, 10));
        assert!(!reaches_border(at_end, GeneType::D, 0, 0, 10));
        let at_start = MatchSpan::new(1, 50, 100);
        assert!(!reaches_border(at_start, GeneType::J, 0, 0, 10));
    }

    #[test]
    fn allowed_lengths_are_capped_by_the_border() {
        let span = MatchSpan::new(15, 85, 100);
        assert_eq!(allowed_lengths(span, GeneType::V, 20, 10), (None, Some(5)));
        assert_eq!(allowed_lengths(span, GeneType::J, 20, 10), (Some(4), None));
        assert_eq!(
            allowed_lengths(span, GeneType::D, 3, 10),
            (Some(3), Some(3))
        );
    }

    #[test]
    fn quantile_targets_safe_fraction() {
        let values = [10, 2, 8, 6, 4, 10, 10, 10, 10, 10];
        assert_eq!(safe_quantile(&values, 1.0, 99), 2);
        assert_eq!(safe_quantile(&values, 0.9, 99), 2);
        assert_eq!(safe_quantile(&values, 0.8, 99), 4);
        assert_eq!(safe_quantile(&[], 0.9, 99), 99);
    }
}
