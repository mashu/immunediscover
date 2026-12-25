//! What became of a pair: the merged read, or the reason it is left
//! out, with what was found on the way.

/// A merged read.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Merged {
    pub sequence: Vec<u8>,
    /// Quality characters, one per base.
    pub quality: Vec<u8>,
    /// Bases covered by both reads, and where in the merged read they
    /// begin (0 for its first base).
    pub overlap: usize,
    pub overlap_start: usize,
    /// Bases of the overlap on which the reads differ.
    pub differences: usize,
    /// A read ran past the start of the other and was shortened.
    pub staggered: bool,
}

/// What became of a pair.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Outcome {
    Merged(Merged),
    ForwardTooShort,
    ReverseTooShort,
    /// The reads overlap in no way: not within the limits, and not
    /// outside them on more bases than chance gives.
    NoOverlap,
    /// The reads overlap within the limits on their differences, on
    /// fewer bases than asked for.
    OverlapTooShort,
    Staggered,
    /// The reads overlap on enough bases, and differ on more of them
    /// than the limits allow.
    TooManyDifferences,
    /// The reads can be laid on each other in more than one way that
    /// keeps the limits.
    MoreThanOne,
    MergedTooShort,
    MergedTooLong,
    LowQuality,
}

/// The reasons a pair is left out, in the order of the steps that find
/// them.
pub const REASONS: [Outcome; 10] = [
    Outcome::ForwardTooShort,
    Outcome::ReverseTooShort,
    Outcome::NoOverlap,
    Outcome::OverlapTooShort,
    Outcome::Staggered,
    Outcome::TooManyDifferences,
    Outcome::MoreThanOne,
    Outcome::MergedTooShort,
    Outcome::MergedTooLong,
    Outcome::LowQuality,
];

impl Outcome {
    /// Place in a table of outcomes: 0 for merged, then the place among
    /// the [`REASONS`].
    pub fn index(&self) -> usize {
        REASONS
            .iter()
            .position(|reason| reason == self)
            .map_or(0, |place| place + 1)
    }

    /// The outcome in a few words, for a report.
    pub fn in_words(&self) -> &'static str {
        match self {
            Outcome::Merged(_) => "merged",
            Outcome::ForwardTooShort => "forward read too short",
            Outcome::ReverseTooShort => "reverse read too short",
            Outcome::NoOverlap => "no overlap found",
            Outcome::OverlapTooShort => "overlap too short",
            Outcome::Staggered => "read runs past the other",
            Outcome::TooManyDifferences => "reads differ too much",
            Outcome::MoreThanOne => "more than one overlap",
            Outcome::MergedTooShort => "merged read too short",
            Outcome::MergedTooLong => "merged read too long",
            Outcome::LowQuality => "base of low quality",
        }
    }
}

/// What happened to one pair, with what was cut before.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report {
    pub outcome: Outcome,
    pub forward_tail_cut: bool,
    pub reverse_tail_cut: bool,
    /// For a pair that overlaps but was left out for its differences:
    /// what merging it would have given.
    pub differing: Option<Differing>,
    /// For a pair whose reads overlap, merged or left out for its
    /// differences: how the two reads lie on the merged read.
    pub placed: Option<Placed>,
    /// For a pair that was merged, or left out only for a base of low
    /// quality: the lowest quality of a base of its merged read.
    pub lowest_quality: Option<u8>,
    /// Whether the pair would be merged with a share of the overlap as
    /// the only limit on its differences, the other settings as they
    /// are: bit `n` for `100 - n` per cent, down to the lowest share
    /// that can be asked for ([`super::merge::Merger::lowest_percent`]). A lower limit
    /// does not always merge what a higher one does: with it more
    /// overlaps keep the limits, and a pair can come to have more than
    /// one.
    pub would_merge: u64,
}

impl Report {
    /// Whether the pair would be merged with `percent` per cent of the
    /// overlap as `--min-identity` and no limit on the number of
    /// differing bases; `percent` from [`super::merge::Merger::lowest_percent`] to
    /// 100. Not for any other per cent.
    pub fn would_merge_at(&self, percent: usize) -> bool {
        percent <= 100 && 100 - percent < 64 && self.would_merge >> (100 - percent) & 1 == 1
    }
}

/// How the two reads of a pair lie on their merged read. The reverse
/// read is taken turned around, so that both run the same way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Placed {
    /// Bases of each read after its tail was cut off.
    pub forward_length: usize,
    pub reverse_length: usize,
    /// The first base of the overlap in each read, and its length. In
    /// the merged read the overlap begins at `forward_start`.
    pub forward_start: usize,
    pub reverse_start: usize,
    pub overlap: usize,
    /// Bases of the overlap that both reads have read, and those of
    /// them on which the reads differ.
    pub compared: usize,
    pub differences: usize,
}

/// A pair whose reads overlap but differ too much to be merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Differing {
    /// The length the merged read would have had.
    pub length: usize,
    /// Bases covered by both reads, and those on which they differ.
    pub overlap: usize,
    pub differences: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outcomes_are_numbered_in_the_order_they_are_checked() {
        assert_eq!(Outcome::Merged(Merged::default()).index(), 0);
        for (i, reason) in REASONS.iter().enumerate() {
            assert_eq!(reason.index(), i + 1);
        }
        // Every reason has words of its own.
        let mut words: Vec<&str> = REASONS.iter().map(Outcome::in_words).collect();
        words.sort_unstable();
        words.dedup();
        assert_eq!(words.len(), REASONS.len());
    }
}
