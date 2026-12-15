//! The limits an overlap must keep, and the limits that say something.
//!
//! An overlap counts for a pair when both reads have read enough of its
//! bases and agree on enough of them ([`Limits::keeps`]). Nothing else
//! decides: every way of laying the reads that keeps the limits counts,
//! and a pair is merged when exactly one does.
//!
//! That only works with limits that chance does not keep. Two reads
//! that have nothing in common agree on a quarter of their bases, and
//! on a short overlap they agree on far more often enough: on all of
//! four bases in one way of 256. Limits that unrelated reads keep
//! somewhere in more than one pair of a thousand
//! ([`MOST_BY_CHANCE`]) are therefore refused ([`Limits::are_sure`]),
//! and with the limits that are accepted an overlap that keeps them is
//! an overlap of the fragment for sure.
//!
//! The same measure says what is wrong with a pair that has no overlap
//! within the limits ([`Widest`]): its reads may overlap all the same,
//! on fewer bases or with more differences than the limits allow, as
//! long as chance would not give that much.

/// Whether reads that agree on `agreeing` of the `compared` bases agree
/// on at least the share `least` of them (0 to 1).
///
/// This is the one place where a share of an overlap is tested. The
/// share is one division, rounded to the nearest number that can be
/// written, so that 135 of 150 bases are 0.9 and not a little less; a
/// share that is truly below the limit is never rounded up to it unless
/// the two differ by less than one part in a thousand million million.
pub fn agree_on(agreeing: usize, compared: usize, least: f64) -> bool {
    compared > 0 && agreeing as f64 / compared as f64 >= least
}

/// The highest whole per cent of `compared` bases on which reads that
/// agree on `agreeing` of them agree: 87 for 21 of 24 (87.5 %).
pub fn whole_percent(agreeing: usize, compared: usize) -> usize {
    if compared == 0 {
        return 0;
    }
    let agrees = |percent: usize| agree_on(agreeing, compared, percent as f64 / 100.0);
    let mut percent = (100 * agreeing.min(compared) / compared).min(100);
    while percent < 100 && agrees(percent + 1) {
        percent += 1;
    }
    while percent > 0 && !agrees(percent) {
        percent -= 1;
    }
    percent
}

/// The share of the pairs of unrelated reads that may keep the limits
/// somewhere by chance: with more, the limits are refused.
pub const MOST_BY_CHANCE: f64 = 0.001;

/// No overlap is looked for beyond this many bases when the chance of a
/// set of limits is worked out: far more than a read has.
const LONGEST_OVERLAP: usize = 100_000;

/// What an overlap must keep to count.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Fewest bases of the overlap that both reads must have read.
    pub min_overlap: usize,
    /// Smallest share of these bases on which the reads must agree (0
    /// to 1).
    pub min_identity: f64,
    /// Most of these bases at which the reads may differ; `None`: any
    /// number.
    pub max_differences: Option<usize>,
}

impl Limits {
    /// Whether an overlap in which both reads have read `compared`
    /// bases and differ at `differences` of them keeps the limits on
    /// its differences: the share and, when it is set, the number.
    pub fn allows(&self, compared: usize, differences: usize) -> bool {
        differences <= compared
            && agree_on(compared - differences, compared, self.min_identity)
            && self.max_differences.is_none_or(|most| differences <= most)
    }

    /// Whether such an overlap keeps all limits.
    pub fn keeps(&self, compared: usize, differences: usize) -> bool {
        compared >= self.min_overlap && self.allows(compared, differences)
    }

    /// The fewest of `compared` bases on which the reads must agree to
    /// keep the limits on the differences.
    fn least_agreeing(&self, compared: usize) -> usize {
        let by_share = {
            let mut agreeing =
                ((self.min_identity * compared as f64).ceil() as usize).min(compared);
            while agreeing > 0 && agree_on(agreeing - 1, compared, self.min_identity) {
                agreeing -= 1;
            }
            while agreeing < compared && !agree_on(agreeing, compared, self.min_identity) {
                agreeing += 1;
            }
            agreeing
        };
        match self.max_differences {
            Some(most) => by_share.max(compared.saturating_sub(most)),
            None => by_share,
        }
    }

    /// How many ways of laying two unrelated reads on each other keep
    /// the limits, as a mean over the pairs; 1 for one or more. As long
    /// as it is small it is the share of such pairs that keep the
    /// limits somewhere.
    ///
    /// The reads are taken to be long, without unread bases, and to
    /// agree at any place with a chance of one in four. They can then
    /// be laid in two ways for every number of shared bases: with the
    /// start of the second read on the end of the first, and with its
    /// end on the start of the first.
    pub fn kept_by_chance(&self) -> f64 {
        // From here on the rest adds nothing that could be told from
        // rounding.
        const NOTHING: f64 = 1e-15;
        const IN_A_ROW: usize = 64;
        let mut total = 0.0;
        let mut nothing_in_a_row = 0;
        for compared in self.min_overlap.max(1)..=LONGEST_OVERLAP {
            let ways = 2.0 * chance_of_agreeing(compared, self.least_agreeing(compared));
            total += ways;
            if total >= 1.0 {
                return 1.0;
            }
            nothing_in_a_row = if ways < NOTHING {
                nothing_in_a_row + 1
            } else {
                0
            };
            if nothing_in_a_row == IN_A_ROW {
                break;
            }
        }
        total
    }

    /// Whether an overlap that keeps the limits is an overlap for sure:
    /// unrelated reads keep them in no more than [`MOST_BY_CHANCE`] of
    /// the pairs.
    pub fn are_sure(&self) -> bool {
        self.kept_by_chance() <= MOST_BY_CHANCE
    }

    /// The fewest bases, not below `from`, that make the limits sure as
    /// their shortest overlap, the limits on the differences as they
    /// are; `None` when no number of bases does.
    pub fn least_sure_overlap(&self, from: usize) -> Option<usize> {
        let sure = |min_overlap: usize| {
            Limits {
                min_overlap,
                ..*self
            }
            .are_sure()
        };
        // A longer shortest overlap leaves fewer ways: look for the
        // first that is sure between a bound that is not and one that is.
        let mut refused = from.max(1);
        if sure(refused) {
            return Some(refused);
        }
        let mut accepted = refused;
        loop {
            accepted = accepted.checked_mul(2)?;
            if accepted > LONGEST_OVERLAP {
                return None;
            }
            if sure(accepted) {
                break;
            }
            refused = accepted;
        }
        while accepted - refused > 1 {
            let middle = refused + (accepted - refused) / 2;
            if sure(middle) {
                accepted = middle;
            } else {
                refused = middle;
            }
        }
        Some(accepted)
    }

    /// The lowest whole per cent that makes the limits sure as their
    /// share, the other limits as they are; `None` when not even 100
    /// does.
    pub fn least_sure_percent(&self) -> Option<usize> {
        let sure = |percent: usize| {
            Limits {
                min_identity: percent as f64 / 100.0,
                ..*self
            }
            .are_sure()
        };
        if !sure(100) {
            return None;
        }
        // A higher share leaves fewer ways.
        let (mut refused, mut accepted) = (0, 100);
        if sure(refused) {
            return Some(refused);
        }
        while accepted - refused > 1 {
            let middle = refused + (accepted - refused) / 2;
            if sure(middle) {
                accepted = middle;
            } else {
                refused = middle;
            }
        }
        Some(accepted)
    }

    /// The widest limits that are still sure, beside these.
    pub fn widest(&self) -> Widest {
        let share_alone = Limits {
            max_differences: None,
            ..*self
        };
        Widest {
            min_identity: share_alone
                .least_sure_percent()
                .map(|percent| percent as f64 / 100.0),
            min_overlap: self.least_sure_overlap(1),
        }
    }
}

/// How far a set of limits can be widened and still be sure: what tells
/// reads that overlap outside the limits from reads that do not overlap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Widest {
    /// The lowest share that is sure with the shortest overlap of the
    /// limits and no limit on the number of differences; `None` when no
    /// share is.
    pub min_identity: Option<f64>,
    /// The shortest overlap that is sure with the limits on the
    /// differences as they are; `None` when none is.
    pub min_overlap: Option<usize>,
}

impl Widest {
    /// Whether an overlap that does not keep `limits` is one all the
    /// same: long enough, with the reads agreeing on a share that
    /// chance does not give ("the reads differ too much"), or within
    /// the limits on the differences on fewer bases than asked for, but
    /// on more than chance gives ("the overlap is too short").
    pub fn holds(&self, limits: &Limits, compared: usize, differences: usize) -> bool {
        if differences > compared {
            return false;
        }
        if compared >= limits.min_overlap {
            self.min_identity
                .is_some_and(|share| agree_on(compared - differences, compared, share))
        } else {
            self.min_overlap.is_some_and(|least| compared >= least)
                && limits.allows(compared, differences)
        }
    }
}

/// The chance that two unrelated reads agree on at least `agreeing` of
/// `compared` bases, each with a chance of one in four.
fn chance_of_agreeing(compared: usize, agreeing: usize) -> f64 {
    if agreeing == 0 {
        return 1.0;
    }
    if agreeing > compared {
        return 0.0;
    }
    let n = compared as f64;
    // The chance of agreeing on exactly `k` bases:
    // C(n, k) (1/4)^k (3/4)^(n - k), through logarithms.
    let exactly = |k: usize| {
        let k = k as f64;
        (libm::lgamma(n + 1.0) - libm::lgamma(k + 1.0) - libm::lgamma(n - k + 1.0)
            + (n - k) * 3f64.ln()
            - n * 4f64.ln())
        .exp()
    };
    if 4 * agreeing > compared {
        // Above what is expected: the terms fall from the first on.
        let mut term = exactly(agreeing);
        let mut sum = 0.0;
        for k in agreeing..=compared {
            sum += term;
            term *= (compared - k) as f64 / (3.0 * (k + 1) as f64);
            if term < sum * 1e-18 {
                break;
            }
        }
        sum.min(1.0)
    } else {
        // At or below what is expected: one less the chance of agreeing
        // on fewer, whose terms fall from the last one down.
        let mut term = exactly(agreeing - 1);
        let mut sum = 0.0;
        for k in (0..agreeing).rev() {
            sum += term;
            term *= 3.0 * k as f64 / (compared - k + 1) as f64;
            if term < sum * 1e-18 {
                break;
            }
        }
        (1.0 - sum).clamp(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The chance of agreeing on at least `agreeing` of `compared`
    /// bases, added up in whole numbers: the ways of choosing the bases
    /// that agree, times three ways of differing at each of the others,
    /// out of four to the power of the number of bases.
    fn chance_in_whole_numbers(compared: u32, agreeing: u32) -> f64 {
        let mut ways: u128 = 0;
        for k in agreeing..=compared {
            let mut choose: u128 = 1;
            for step in 0..k {
                choose = choose * u128::from(compared - step) / u128::from(step + 1);
            }
            ways += choose * 3u128.pow(compared - k);
        }
        ways as f64 / 4f64.powi(compared as i32)
    }

    #[test]
    fn the_chance_of_agreeing_is_that_of_tossing_for_every_base() {
        // By hand: all of 4 bases, 1 in 256; at least 1 of 2: 7 in 16.
        assert!((chance_of_agreeing(4, 4) - 1.0 / 256.0).abs() < 1e-15);
        assert!((chance_of_agreeing(2, 1) - 7.0 / 16.0).abs() < 1e-15);
        assert_eq!(chance_of_agreeing(10, 0), 1.0);
        assert_eq!(chance_of_agreeing(10, 11), 0.0);
        for compared in 1..=40u32 {
            for agreeing in 0..=compared {
                let exact = chance_in_whole_numbers(compared, agreeing);
                let got = chance_of_agreeing(compared as usize, agreeing as usize);
                assert!(
                    (got - exact).abs() <= 1e-12 * exact.max(1e-30) + 1e-15,
                    "{agreeing} of {compared}: {got} for {exact}"
                );
            }
        }
        // Far more bases than whole numbers hold: nearly sure below what
        // is expected, nearly impossible far above it.
        assert!(chance_of_agreeing(5000, 1) > 0.999_999);
        assert!(chance_of_agreeing(5000, 1200) > 0.9);
        assert!(chance_of_agreeing(5000, 2500) < 1e-100);
    }

    #[test]
    fn a_share_is_tested_on_whole_bases() {
        // Nine tenths of 150 bases are 135, not a little more.
        assert!(agree_on(135, 150, 0.9) && !agree_on(134, 150, 0.9));
        assert!(agree_on(9, 10, 0.9) && agree_on(27, 30, 0.9) && !agree_on(26, 30, 0.9));
        // For every number of bases, the fewest that are the share are
        // the same as in whole numbers: k of n is at least p per cent
        // when 100 k >= p n.
        for compared in 1..=600usize {
            for percent in [50usize, 69, 70, 80, 85, 87, 90, 95, 99, 100] {
                for agreeing in 0..=compared {
                    assert_eq!(
                        agree_on(agreeing, compared, percent as f64 / 100.0),
                        100 * agreeing >= percent * compared,
                        "{agreeing} of {compared} at {percent} %"
                    );
                }
            }
        }
        // A share with more digits is taken as it is written: 7 of 8
        // are 0.875, and no more.
        assert!(agree_on(7, 8, 0.875) && !agree_on(7, 8, 0.876) && agree_on(7, 8, 0.874));
        // No bases, no agreement.
        assert!(!agree_on(0, 0, 0.0));
        assert_eq!(whole_percent(21, 24), 87);
        assert_eq!(whole_percent(135, 150), 90);
        assert_eq!(whole_percent(16, 16), 100);
        assert_eq!(whole_percent(0, 16), 0);
        assert_eq!(whole_percent(0, 0), 0);
        for compared in 1..=300usize {
            for agreeing in 0..=compared {
                assert_eq!(
                    whole_percent(agreeing, compared),
                    100 * agreeing / compared,
                    "{agreeing} of {compared}"
                );
            }
        }
    }

    #[test]
    fn an_overlap_keeps_the_limits_that_are_set() {
        let usual = Limits {
            min_overlap: 16,
            min_identity: 0.9,
            max_differences: None,
        };
        assert!(usual.keeps(16, 1) && !usual.keeps(16, 2) && !usual.keeps(15, 0));
        assert!(usual.keeps(130, 13) && !usual.keeps(130, 14));
        // The limits on the differences alone: an overlap that is too
        // short can keep them.
        assert!(usual.allows(15, 0) && usual.allows(10, 1) && !usual.allows(10, 2));
        // With a number too, both must hold.
        let both = Limits {
            max_differences: Some(5),
            ..usual
        };
        assert!(both.keeps(100, 5) && !both.keeps(100, 6) && !both.keeps(40, 5));
        let by_number = Limits {
            min_identity: 0.0,
            max_differences: Some(12),
            ..usual
        };
        assert!(by_number.keeps(20, 12) && !by_number.keeps(200, 13));
        // More differing bases than bases is no overlap.
        assert!(!usual.allows(3, 4));
        // The fewest agreeing bases that keep the limits.
        assert_eq!(usual.least_agreeing(16), 15);
        assert_eq!(usual.least_agreeing(20), 18);
        assert_eq!(usual.least_agreeing(150), 135);
        assert_eq!(both.least_agreeing(150), 145);
        assert_eq!(by_number.least_agreeing(10), 0);
        assert_eq!(by_number.least_agreeing(20), 8);
    }

    /// The mean number of ways in which two unrelated reads keep the
    /// limits, added up from the chances in whole numbers: two ways for
    /// every number of shared bases up to `longest`.
    fn by_chance_in_whole_numbers(limits: &Limits, longest: u32) -> f64 {
        (limits.min_overlap as u32..=longest)
            .map(|compared| {
                let needed = (0..=compared)
                    .find(|agreeing| {
                        limits.allows(compared as usize, (compared - agreeing) as usize)
                    })
                    .unwrap_or(compared + 1);
                2.0 * chance_in_whole_numbers(compared, needed)
            })
            .sum()
    }

    #[test]
    fn what_chance_keeps_is_added_up_over_every_way() {
        let limits = |min_overlap, min_identity, max_differences| Limits {
            min_overlap,
            min_identity,
            max_differences,
        };
        for limits in [
            limits(16, 0.9, None),
            limits(16, 0.8, None),
            limits(16, 0.7, None),
            limits(8, 0.9, None),
            limits(6, 1.0, None),
            limits(10, 0.0, Some(1)),
            limits(16, 0.5, Some(3)),
            limits(20, 0.75, Some(4)),
        ] {
            // Up to 60 bases in whole numbers; what lies beyond is far
            // below what is compared here.
            let exact = by_chance_in_whole_numbers(&limits, 60);
            let got = limits.kept_by_chance();
            assert!(
                (got - exact).abs() <= 1e-6 * exact,
                "{limits:?}: {got} for {exact}"
            );
        }
        // By hand, without differences: all of n bases agree in one of
        // 4^n ways; over n = 6, 7, 8, ... that is (4/3) / 4^6, twice.
        let alike = limits(6, 1.0, None).kept_by_chance();
        assert!(
            (alike - 2.0 * (4.0 / 3.0) / 4096.0).abs() < 1e-12,
            "{alike}"
        );
        // From one base on, nine in ten: all of 1 to 9 bases, which
        // is (2/3) (1 - 4^-9) = 0.66666 over both ways, and a little
        // from 10 bases on, where one may differ.
        let from_one = limits(1, 0.9, None).kept_by_chance();
        assert!((0.66667..0.6668).contains(&from_one), "{from_one}");
        // Limits that every pair keeps by chance.
        assert_eq!(limits(1, 0.0, None).kept_by_chance(), 1.0);
        assert_eq!(limits(16, 0.25, None).kept_by_chance(), 1.0);
        assert_eq!(limits(16, 0.0, None).kept_by_chance(), 1.0);
    }

    #[test]
    fn limits_that_chance_keeps_are_not_sure() {
        let limits = |min_overlap, min_identity| Limits {
            min_overlap,
            min_identity,
            max_differences: None,
        };
        // As they are without options, and as the guide proposes them.
        assert!(limits(16, 0.9).are_sure());
        assert!(limits(16, 0.8).are_sure());
        assert!(limits(16, 0.7).are_sure());
        assert!(limits(8, 0.9).are_sure());
        // A few bases agree by chance; so does half of sixteen.
        assert!(!limits(4, 0.9).are_sure());
        assert!(!limits(1, 1.0).are_sure());
        assert!(!limits(16, 0.5).are_sure());
        // A number of differences makes a low share sure.
        let with_number = Limits {
            max_differences: Some(2),
            ..limits(16, 0.5)
        };
        assert!(with_number.are_sure());

        // The lowest share and the shortest overlap that are sure are
        // the first that the same test accepts.
        for min_overlap in [6, 8, 10, 16, 20, 30, 50, 100] {
            let least = limits(min_overlap, 0.9).least_sure_percent().unwrap();
            assert!(limits(min_overlap, least as f64 / 100.0).are_sure());
            assert!(least == 0 || !limits(min_overlap, (least - 1) as f64 / 100.0).are_sure());
        }
        for share in [0.6, 0.7, 0.8, 0.9, 1.0] {
            let least = limits(1, share).least_sure_overlap(1).unwrap();
            assert!(limits(least, share).are_sure(), "{share}");
            assert!(
                least == 1 || !limits(least - 1, share).are_sure(),
                "{share}"
            );
            // Asked from further up, it is where it is asked from.
            assert_eq!(
                limits(1, share).least_sure_overlap(least + 5),
                Some(least + 5)
            );
        }
        // No share makes three bases sure, and no overlap a share that
        // unrelated reads have.
        assert_eq!(limits(3, 0.9).least_sure_percent(), None);
        assert_eq!(limits(16, 0.25).least_sure_overlap(1), None);
    }

    #[test]
    fn an_overlap_outside_the_limits_is_one_when_chance_does_not_give_it() {
        let limits = Limits {
            min_overlap: 16,
            min_identity: 0.9,
            max_differences: None,
        };
        let widest = limits.widest();
        let share = widest.min_identity.unwrap();
        let shortest = widest.min_overlap.unwrap();
        assert!(share < 0.9 && share > 0.5, "{share}");
        assert!((2..16).contains(&shortest), "{shortest}");
        // Long enough, and the reads agree on a share chance does not
        // give: they differ too much.
        assert!(widest.holds(&limits, 40, 6));
        assert!(widest.holds(&limits, 150, 40));
        // Half of the bases is what chance gives.
        assert!(!widest.holds(&limits, 40, 20));
        // Too short, within the limits on the differences.
        assert!(widest.holds(&limits, 15, 1));
        assert!(widest.holds(&limits, shortest, 0));
        assert!(!widest.holds(&limits, shortest - 1, 0));
        // Too short and differing too much.
        assert!(!widest.holds(&limits, 15, 2));
        // The number of differences is no part of the widest share.
        let with_number = Limits {
            max_differences: Some(5),
            ..limits
        };
        assert_eq!(with_number.widest().min_identity, Some(share));
        assert!(with_number.widest().holds(&with_number, 100, 8));
    }
}
