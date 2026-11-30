//! Quality of a base that both reads of a pair cover.
//!
//! A quality `Q` stands for the probability `p = 10^(-Q/10)` that the base
//! is wrong. When both reads show a base of the fragment, the two
//! observations are combined (Edgar and Flyvbjerg 2015, equations 2 to 5),
//! assuming that a wrong base is any of the three others with the same
//! probability:
//!
//! * the reads agree: the base is wrong only when both reads made the same
//!   error, `p = (p1 p2 / 3) / (1 - p1 - p2 + 4 p1 p2 / 3)`;
//! * the reads differ: the base of the read with the smaller error
//!   probability `p1` is kept, and it is wrong with
//!   `p = p1 (1 - p2 / 3) / (p1 + p2 - 4 p1 p2 / 3)`.
//!
//! The result is rounded to the nearest whole quality and limited to the
//! highest quality that is written.

/// Qualities are written as characters starting at `!` for 0.
pub const OFFSET: u8 = 33;

/// Highest quality a character can stand for (`~`).
pub const HIGHEST: u8 = 93;

const SIZE: usize = HIGHEST as usize + 1;

/// Probability that a base of quality `q` is wrong.
pub fn error_probability(q: u8) -> f64 {
    10f64.powf(-f64::from(q) / 10.0)
}

/// Whole quality of an error probability: rounded to the nearest, not
/// above `highest`.
fn whole_quality(p: f64, highest: u8) -> u8 {
    let q = (-10.0 * p.log10() + 0.5).floor();
    if q <= 0.0 {
        0
    } else if q >= f64::from(highest) {
        highest
    } else {
        q as u8
    }
}

/// The two probabilities of a wrong base in the merged read, for a column
/// where the reads agree and for one where they differ. `kept` is the
/// error probability of the read with the higher quality.
fn merged_errors(kept: f64, other: f64) -> (f64, f64) {
    let both_right = (1.0 - kept) * (1.0 - other);
    let only_other_wrong = (1.0 - kept) * other;
    let only_kept_wrong = (1.0 - other) * kept;
    let both_wrong_differently = (2.0 / 3.0) * kept * other;
    let both_wrong_alike = (1.0 / 3.0) * kept * other;
    let agree = both_wrong_alike / (both_right + both_wrong_alike);
    let differ = (only_kept_wrong + both_wrong_differently)
        / (only_other_wrong + only_kept_wrong + both_wrong_differently);
    (agree, differ)
}

/// Qualities of merged bases for every pair of read qualities.
#[derive(Debug, Clone)]
pub struct Qualities {
    agree: Vec<u8>,
    differ: Vec<u8>,
}

impl Qualities {
    /// Tables for merged qualities up to `highest`.
    pub fn new(highest: u8) -> Self {
        let highest = highest.min(HIGHEST);
        let mut agree = vec![0u8; SIZE * SIZE];
        let mut differ = vec![0u8; SIZE * SIZE];
        for high in 0..=HIGHEST {
            for low in 0..=high {
                let (p_agree, p_differ) =
                    merged_errors(error_probability(high), error_probability(low));
                for (a, b) in [(high, low), (low, high)] {
                    let cell = usize::from(a) * SIZE + usize::from(b);
                    agree[cell] = whole_quality(p_agree, highest);
                    differ[cell] = whole_quality(p_differ, highest);
                }
            }
        }
        Qualities { agree, differ }
    }

    /// Quality of a base both reads agree on. `q1`, `q2` at most
    /// [`HIGHEST`].
    #[inline]
    pub fn agree(&self, q1: u8, q2: u8) -> u8 {
        self.agree[usize::from(q1) * SIZE + usize::from(q2)]
    }

    /// Quality of the kept base where the reads differ.
    #[inline]
    pub fn differ(&self, q1: u8, q2: u8) -> u8 {
        self.differ[usize::from(q1) * SIZE + usize::from(q2)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tables as one number (FNV-1a over both, row by row).
    fn fingerprint(tables: &Qualities) -> u64 {
        let mut hash = 0xcbf2_9ce4_8422_2325u64;
        for value in tables.agree.iter().chain(&tables.differ) {
            hash ^= u64::from(*value);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        hash
    }

    #[test]
    fn agreeing_bases_gain_quality_and_differing_bases_lose_it() {
        let tables = Qualities::new(42);
        // Rows computed apart from this program, from the formulas above.
        let agree_with_20: [u8; 18] = [
            0, 19, 22, 25, 27, 28, 29, 31, 32, 33, 34, 35, 36, 38, 39, 40, 41, 42,
        ];
        let differ_from_20: [u8; 24] = [
            22, 20, 19, 18, 17, 16, 14, 13, 12, 11, 11, 10, 9, 8, 7, 6, 5, 5, 4, 4, 3, 4, 4, 5,
        ];
        for (other, expected) in agree_with_20.iter().enumerate() {
            assert_eq!(tables.agree(20, other as u8), *expected, "agree 20/{other}");
            assert_eq!(tables.agree(other as u8, 20), *expected);
        }
        for (other, expected) in differ_from_20.iter().enumerate() {
            assert_eq!(
                tables.differ(20, other as u8),
                *expected,
                "differ 20/{other}"
            );
            assert_eq!(tables.differ(other as u8, 20), *expected);
        }
        // Two good bases that agree reach the highest quality written;
        // two equally good bases that differ leave a coin toss (Q 3).
        assert_eq!(tables.agree(37, 37), 42);
        assert_eq!(tables.differ(37, 37), 3);
        assert_eq!(tables.differ(40, 2), 39);
    }

    #[test]
    fn whole_tables_are_as_computed_from_the_published_formulas() {
        assert_eq!(fingerprint(&Qualities::new(42)), 0xce2a_3eda_0520_8d98);
        assert_eq!(fingerprint(&Qualities::new(41)), 0x6d59_e663_1a73_e39b);
    }

    #[test]
    fn written_quality_never_exceeds_the_limit() {
        for highest in [30u8, 41, 42, 93] {
            let tables = Qualities::new(highest);
            assert!(tables
                .agree
                .iter()
                .chain(&tables.differ)
                .all(|q| *q <= highest));
        }
        assert_eq!(Qualities::new(200).agree(93, 93), 93);
    }
}
