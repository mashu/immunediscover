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
//!
//! All of it is said in terms of the room a match has in its read: the
//! bases of the read before the match and those after it.

use std::collections::HashMap;

/// Per-gene numbers of bases chosen by calibration, for the bases
/// before an allele and for those after it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PerGeneExtension {
    pub before: HashMap<String, usize>,
    pub after: HashMap<String, usize>,
}

impl PerGeneExtension {
    /// The bases to report before and after an allele of `gene`, where
    /// `asked` were asked for.
    pub fn bases_for(&self, gene: &str, asked: usize) -> (usize, usize) {
        let of = |side: &HashMap<String, usize>| side.get(gene).copied().unwrap_or(asked);
        (of(&self.before), of(&self.after))
    }

    pub fn n_genes(&self) -> usize {
        let mut genes: Vec<&String> = self.before.keys().chain(self.after.keys()).collect();
        genes.sort();
        genes.dedup();
        genes.len()
    }
}

/// The room of a match in its read: the bases of the read before it and
/// after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Room {
    pub before: usize,
    pub after: usize,
}

impl Room {
    /// The room of a match at `start..end` (counted from 0) of a read of
    /// `read_length` bases.
    pub fn of(start: usize, end: usize, read_length: usize) -> Self {
        Room {
            before: start,
            after: read_length.saturating_sub(end),
        }
    }

    /// Whether the bases reported next to the match, `before` it and
    /// `after` it, are not all there clear of the read borders.
    ///
    /// One rule for every way of choosing the number of bases: a match is
    /// in the way of a border when the bases reach into it, and also when
    /// the read ends before them, so that fewer would be reported. A side
    /// of which no base is reported is clear wherever the match lies.
    pub fn reaches_border(&self, before: usize, after: usize, border: usize) -> bool {
        let in_the_way =
            |room: usize, bases: usize| bases > 0 && room < bases.saturating_add(border);
        in_the_way(self.before, before) || in_the_way(self.after, after)
    }

    /// The most bases, up to `asked`, that can be reported before and
    /// after the match clear of the read borders.
    pub fn clear_bases(&self, asked: usize, border: usize) -> (usize, usize) {
        let clear = |room: usize| asked.min(room.saturating_sub(border));
        (clear(self.before), clear(self.after))
    }
}

/// The number of bases that keeps at least a fraction `safe_fraction` of
/// the observed matches clear of the border.
pub fn safe_quantile(values: &[usize], safe_fraction: f64, fallback: usize) -> usize {
    let mut sorted = values.to_vec();
    sorted.sort_unstable();
    let rank = ((1.0 - safe_fraction) * sorted.len() as f64).ceil() as usize;
    sorted
        .get(rank.clamp(1, sorted.len().max(1)) - 1)
        .copied()
        .unwrap_or(fallback)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bases_that_reach_into_the_border_after_the_match_are_in_the_way() {
        // A read of 100 bases with a border of 10: the last ten bases,
        // from place 90 on, are kept clear. The match ends at place 85,
        // so five bases after it are clear.
        let near = Room::of(39, 85, 100);
        assert_eq!(
            near,
            Room {
                before: 39,
                after: 15
            }
        );
        assert!(near.reaches_border(0, 10, 10));
        assert!(!near.reaches_border(0, 5, 10));
        assert!(near.reaches_border(0, 6, 10));
        // Without a border the bases only have to be there.
        assert!(!near.reaches_border(0, 15, 0));
        assert!(near.reaches_border(0, 16, 0));
    }

    #[test]
    fn the_same_before_the_match_and_each_side_with_its_own_number() {
        // The match begins at place 14: four bases before it are clear
        // of a border of ten.
        let near_start = Room::of(14, 60, 100);
        assert!(near_start.reaches_border(6, 0, 10));
        assert!(near_start.reaches_border(5, 0, 10));
        assert!(!near_start.reaches_border(4, 0, 10));
        // Forty bases follow the match, thirty of them clear.
        assert!(!near_start.reaches_border(4, 30, 10));
        assert!(near_start.reaches_border(4, 31, 10));
    }

    #[test]
    fn a_read_that_ends_before_the_bases_is_rejected_like_one_whose_bases_reach_the_border() {
        // The allele ends with the read: none of the 7 bases is there.
        let at_end = Room::of(39, 100, 100);
        assert!(at_end.reaches_border(0, 7, 10));
        // The read ends 4 bases after the allele.
        let cut = Room::of(39, 96, 100);
        assert!(cut.reaches_border(0, 7, 10));
        // The same at the start of a read.
        let at_start = Room::of(0, 50, 100);
        assert!(at_start.reaches_border(7, 0, 10));
        // Exactly clear: the bases at the places 83 to 89, the border
        // begins at place 90.
        let clear = Room::of(39, 83, 100);
        assert!(!clear.reaches_border(0, 7, 10));
        assert!(clear.reaches_border(0, 8, 10));
        // A border longer than the read leaves no base clear.
        assert!(Room::of(20, 30, 50).reaches_border(0, 1, 60));
    }

    #[test]
    fn nothing_to_report_is_never_in_the_way() {
        // A gene whose bases were shortened to none (--adjust-rss-side)
        // keeps every read, wherever the allele lies.
        assert!(!Room::of(39, 100, 100).reaches_border(0, 0, 10));
        assert!(!Room::of(0, 50, 100).reaches_border(0, 0, 10));
        // A match that is said to end after its read has no room there.
        assert_eq!(Room::of(5, 70, 60).after, 0);
    }

    #[test]
    fn the_clear_bases_are_what_the_room_leaves_beside_the_border() {
        // 14 bases before the match, 15 after it, a border of 10.
        let room = Room::of(14, 85, 100);
        assert_eq!(room.clear_bases(20, 10), (4, 5));
        assert_eq!(room.clear_bases(3, 10), (3, 3));
        assert_eq!(room.clear_bases(20, 30), (0, 0));
        // As many as are clear are never in the way, and one more is.
        let (before, after) = room.clear_bases(20, 10);
        assert!(!room.reaches_border(before, after, 10));
        assert!(room.reaches_border(before + 1, 0, 10));
        assert!(room.reaches_border(0, after + 1, 10));
    }

    #[test]
    fn the_bases_of_a_gene_are_those_chosen_for_it_or_those_asked_for() {
        let mut chosen = PerGeneExtension::default();
        chosen.before.insert("G1".to_string(), 3);
        chosen.after.insert("G2".to_string(), 0);
        assert_eq!(chosen.bases_for("G1", 10), (3, 10));
        assert_eq!(chosen.bases_for("G2", 10), (10, 0));
        assert_eq!(chosen.bases_for("G3", 10), (10, 10));
        assert_eq!(chosen.n_genes(), 2);
    }

    #[test]
    fn quantile_targets_safe_fraction() {
        let values = [10, 2, 8, 6, 4, 10, 10, 10, 10, 10];
        // Every match is clear with the fewest bases any of them has.
        assert_eq!(safe_quantile(&values, 1.0, 99), 2);
        // The share that stays clear is never below the one asked for:
        // with 2 bases all ten matches stay clear, with 4 nine of ten.
        assert_eq!(safe_quantile(&values, 0.9, 99), 2);
        assert_eq!(safe_quantile(&values, 0.8, 99), 4);
        for share in [0.5, 0.7, 0.8, 0.9, 1.0] {
            let bases = safe_quantile(&values, share, 99);
            let clear = values.iter().filter(|&&value| value >= bases).count();
            assert!(clear as f64 >= share * values.len() as f64, "{share}");
        }
        assert_eq!(safe_quantile(&[], 0.9, 99), 99);
    }
}
