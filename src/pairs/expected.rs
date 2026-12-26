//! The expected number of errors of a read.
//!
//! The sum of the error probabilities of its bases (Edgar and Flyvbjerg
//! 2015): a read with qualities 20, 20 and 30 is expected to hold
//! 0.01 + 0.01 + 0.001 = 0.021 wrong bases. Unlike a mean quality, it
//! says directly how likely a read is to be free of errors: with 0.5
//! expected errors, most such reads have none.
//!
//! The number is counted to four decimal places ([`DECIMALS`]), which
//! is more than qualities can say. It is this number that is written
//! into the name of a read, as `;ee=0.1234;`, written into tables and
//! held against a limit, so that a read has the same expected errors
//! whether they are worked out from its qualities or read back from
//! its name, where qualities are not kept.

use std::sync::OnceLock;

use super::quality::{self, error_probability, HIGHEST};

/// Decimal places to which the expected errors of a read are counted.
pub const DECIMALS: usize = 4;

/// A number of expected errors to [`DECIMALS`] decimal places.
pub fn counted(expected_errors: f64) -> f64 {
    let places = 10f64.powi(DECIMALS as i32);
    (expected_errors * places).round() / places
}

fn probabilities() -> &'static [f64; HIGHEST as usize + 1] {
    static TABLE: OnceLock<[f64; HIGHEST as usize + 1]> = OnceLock::new();
    TABLE.get_or_init(|| std::array::from_fn(|q| error_probability(q as u8)))
}

/// Expected number of errors of a read with these quality characters,
/// to [`DECIMALS`] decimal places. Characters that stand for no quality
/// count as the nearest one that does.
pub fn expected_errors(quality: &[u8]) -> f64 {
    let table = probabilities();
    counted(
        quality
            .iter()
            .filter_map(|character| table.get(usize::from(quality::of(*character))))
            .sum(),
    )
}

/// A number of expected errors as it is written into a name: with its
/// [`DECIMALS`] decimal places, without zeros at the end (`0.1234`,
/// `0.5`, `2`).
fn written(expected_errors: f64) -> String {
    let text = format!("{:.DECIMALS$}", counted(expected_errors));
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// `name` with the expected errors added: `name;ee=0.1234;`.
pub fn annotated(name: &str, expected_errors: f64) -> String {
    let separator = if name.is_empty() || name.ends_with(';') {
        ""
    } else {
        ";"
    };
    format!("{name}{separator}ee={};", written(expected_errors))
}

/// `name` as merging leaves it: with the expected errors of the merged
/// read, the length of the overlap of its two reads and the number of
/// bases on which they differed:
/// `name;ee=0.1234;overlap=145;differences=3;`.
pub fn annotated_as_merged(
    name: &str,
    expected_errors: f64,
    overlap: usize,
    differences: usize,
) -> String {
    format!(
        "{}overlap={overlap};differences={differences};",
        annotated(name, expected_errors)
    )
}

/// What a read name holds as `key=<value>`, the field standing at the
/// start of the name or after a semicolon. Of several fields with one
/// key the last counts: what is written into a name is put at its end
/// ([`annotated`]), so it is what was found last.
fn field_of<'a>(name: &'a str, key: &str) -> Option<&'a str> {
    name.rsplit(';')
        .find_map(|field| field.strip_prefix(key)?.strip_prefix('='))
}

/// The name of a read without what merging added at its end
/// ([`annotated_as_merged`]): the name of the pair it was merged from. A
/// read that was not merged keeps its name.
pub fn name_of_pair(name: &str) -> &str {
    let mut left = name;
    for key in ["differences", "overlap", "ee"] {
        let fields = left.strip_suffix(';').unwrap_or(left);
        let start = fields.rfind(';').map_or(0, |at| at + 1);
        let is_field = fields
            .get(start..)
            .and_then(|field| field.strip_prefix(key))
            .is_some_and(|rest| rest.starts_with('='));
        if !is_field {
            return name;
        }
        left = left.get(..start).unwrap_or(left);
    }
    left.strip_suffix(';').unwrap_or(left)
}

/// A whole number written into a read name as `key=<number>`
/// ([`field_of`]).
pub fn count_in(name: &str, key: &str) -> Option<usize> {
    field_of(name, key).and_then(|value| value.parse::<usize>().ok())
}

/// The expected errors written into a read name as `ee=<number>`
/// ([`field_of`]); to [`DECIMALS`] decimal places, like those worked out
/// from qualities.
pub fn annotation_of(name: &str) -> Option<f64> {
    field_of(name, "ee")
        .and_then(|value| value.parse::<f64>().ok())
        .filter(|value| value.is_finite() && *value >= 0.0)
        .map(counted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expected_errors_are_the_sum_of_the_error_probabilities() {
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(close(expected_errors(b"55?"), 0.021)); // Q 20, 20, 30
        assert!(close(expected_errors(b""), 0.0));
        assert!(close(expected_errors(b"!"), 1.0)); // Q 0: surely wrong
                                                    // Five bases of Q 2: 5 x 0.630957... = 3.154786..., to four
                                                    // decimal places.
        assert!(close(expected_errors(b"#####"), 3.1548));
        // Forty bases of Q 40 are expected to hold 0.004 errors.
        assert!(close(expected_errors(&[b'I'; 40]), 0.004));
        // Three bases of Q 42 hold 0.000189...: 0.0002 to four places.
        assert!(close(expected_errors(b"KKK"), 0.0002));
        // A character that stands for no quality: the nearest one.
        assert!(close(expected_errors(b" "), 1.0));
    }

    #[test]
    fn a_merged_read_has_the_name_of_its_pair() {
        for name in ["read7", "read7;sample=A", "A00:1:2:3"] {
            for (errors, overlap) in [(0.1234, 145), (2.0, 20)] {
                let merged = annotated_as_merged(name, errors, overlap, 3);
                assert_eq!(name_of_pair(&merged), name);
            }
            // A read that was not merged, and one that says nothing of
            // an overlap.
            assert_eq!(name_of_pair(name), name);
            let read = annotated(name, 0.5);
            assert_eq!(name_of_pair(&read), read);
        }
        assert_eq!(name_of_pair(""), "");
    }

    #[test]
    fn the_number_is_written_to_four_decimal_places() {
        for (value, text) in [
            (0.0, "0"),
            (0.00004, "0"),
            (0.00005, "0.0001"),
            (0.0012, "0.0012"),
            (0.01691, "0.0169"),
            (0.1, "0.1"),
            (0.12, "0.12"),
            (0.12344, "0.1234"),
            (0.12346, "0.1235"),
            (1.0, "1"),
            (1.5, "1.5"),
            (12.34567, "12.3457"),
            (1234.5, "1234.5"),
        ] {
            assert_eq!(written(value), text, "{value}");
        }
    }

    /// What is written into a name is read back as the same number,
    /// bit for bit: a limit on the expected errors leaves out the same
    /// reads whether it is held against the qualities or the names.
    #[test]
    fn the_number_read_back_from_a_name_is_the_number_of_the_qualities() {
        let mut state = 0x0EE0_5EEDu64;
        let mut next = |below: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % below
        };
        for _ in 0..2000 {
            let length = next(400) as usize;
            let quality: Vec<u8> = (0..length).map(|_| b'!' + next(42) as u8).collect();
            let from_qualities = expected_errors(&quality);
            let name = annotated("read", from_qualities);
            let from_name = annotation_of(&name).unwrap();
            assert_eq!(from_name.to_bits(), from_qualities.to_bits(), "{name}");
            // The sum itself, added up here, to four decimal places.
            let sum: f64 = quality
                .iter()
                .map(|q| 10f64.powf(-f64::from(q - b'!') / 10.0))
                .sum();
            assert!((from_qualities - sum).abs() <= 0.00005 + 1e-9, "{name}");
        }
    }

    #[test]
    fn the_number_goes_into_the_name_and_comes_back() {
        assert_eq!(annotated("read7", 0.1234), "read7;ee=0.1234;");
        assert_eq!(annotated("read7", 0.12), "read7;ee=0.12;");
        assert_eq!(annotated("read7;sample=A;", 2.0), "read7;sample=A;ee=2;");
        assert_eq!(annotation_of("read7;ee=0.12;"), Some(0.12));
        // What merging adds to a name, and how it is read back.
        let merged = annotated_as_merged("read7", 0.1234, 145, 3);
        assert_eq!(merged, "read7;ee=0.1234;overlap=145;differences=3;");
        assert_eq!(annotation_of(&merged), Some(0.1234));
        assert_eq!(count_in(&merged, "overlap"), Some(145));
        assert_eq!(count_in(&merged, "differences"), Some(3));
        assert_eq!(count_in("read7;ee=0.12;", "overlap"), None);
        assert_eq!(count_in("read7;overlaps=5;", "overlap"), None);
        assert_eq!(count_in("read7;overlap=many;", "overlap"), None);
        // A name that had its numbers before the read was merged: those
        // of the merged read count.
        let again = annotated_as_merged("read7;ee=2.5;overlap=9;", 0.1234, 145, 3);
        assert_eq!(annotation_of(&again), Some(0.1234));
        assert_eq!(count_in(&again, "overlap"), Some(145));
        // A number written by another program, in any form of a number:
        // to four decimal places like every other.
        assert_eq!(
            annotation_of("read7;sample=A;ee=1.2e-03;size=3;"),
            Some(0.0012)
        );
        assert_eq!(annotation_of("read7;ee=0.123456;"), Some(0.1235));
        assert_eq!(annotation_of("ee=3;"), Some(3.0));
        assert_eq!(annotation_of("read7"), None);
        assert_eq!(annotation_of("read7;free=2;"), None);
        assert_eq!(annotation_of("read7;ee=many;"), None);
        assert_eq!(annotation_of("read7;ee=-1;"), None);
    }
}
