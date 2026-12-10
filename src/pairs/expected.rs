//! The expected number of errors of a read.
//!
//! The sum of the error probabilities of its bases (Edgar and Flyvbjerg
//! 2015): a read with qualities 20, 20 and 30 is expected to hold
//! 0.01 + 0.01 + 0.001 = 0.021 wrong bases. Unlike a mean quality, it
//! says directly how likely a read is to be free of errors: with 0.5
//! expected errors, most such reads have none.
//!
//! usearch can write the number into the name of a read, as `;ee=0.12;`
//! (`-fastq_eeout`). The same form is written and read here, so that the
//! number survives where qualities are not kept.

use std::sync::OnceLock;

use super::quality::{error_probability, HIGHEST, OFFSET};

fn probabilities() -> &'static [f64; HIGHEST as usize + 1] {
    static TABLE: OnceLock<[f64; HIGHEST as usize + 1]> = OnceLock::new();
    TABLE.get_or_init(|| std::array::from_fn(|q| error_probability(q as u8)))
}

/// Expected number of errors of a read with these quality characters.
/// Characters that stand for no quality count as the nearest one that
/// does.
pub fn expected_errors(quality: &[u8]) -> f64 {
    let table = probabilities();
    quality
        .iter()
        .map(|q| table[usize::from(q.saturating_sub(OFFSET).min(HIGHEST))])
        .sum()
}

/// A number with two significant digits, as C writes it with `%.2g`
/// (the form usearch uses): `0.12`, `1.5`, `12`, `0.0012`, `1.2e-05`.
fn two_significant(value: f64) -> String {
    if value == 0.0 || !value.is_finite() {
        return "0".to_string();
    }
    // "d.de<exponent>", rounded to two digits.
    let scientific = format!("{value:.1e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a whole exponent");
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let (first, second) = digits.split_at(1);
    let trimmed = |text: String| -> String {
        if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            text
        }
    };
    match exponent {
        -4..=-1 => trimmed(format!(
            "0.{}{first}{second}",
            "0".repeat((-exponent - 1) as usize)
        )),
        0 => trimmed(format!("{first}.{second}")),
        1 => format!("{first}{second}"),
        _ => format!(
            "{}e{}{:02}",
            trimmed(format!("{first}.{second}")),
            if exponent < 0 { '-' } else { '+' },
            exponent.abs()
        ),
    }
}

/// `name` with the expected errors added the way usearch adds them:
/// `name;ee=0.12;`.
pub fn annotated(name: &str, expected_errors: f64) -> String {
    let separator = if name.is_empty() || name.ends_with(';') {
        ""
    } else {
        ";"
    };
    format!("{name}{separator}ee={};", two_significant(expected_errors))
}

/// `name` as merging leaves it: with the expected errors of the merged
/// read, the length of the overlap of its two reads and the number of
/// bases on which they differed: `name;ee=0.12;overlap=145;differences=3;`.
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

/// A whole number written into a read name as `key=<number>`, the field
/// standing at the start of the name or after a semicolon.
pub fn count_in(name: &str, key: &str) -> Option<usize> {
    name.split(';')
        .find_map(|field| field.strip_prefix(key)?.strip_prefix('='))
        .and_then(|value| value.parse::<usize>().ok())
}

/// The expected errors written into a read name as `ee=<number>`, the
/// field standing at the start of the name or after a semicolon.
pub fn annotation_of(name: &str) -> Option<f64> {
    name.split(';')
        .find_map(|field| field.strip_prefix("ee="))
        .and_then(|value| value.parse::<f64>().ok())
        .filter(|value| value.is_finite() && *value >= 0.0)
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
        assert!(close(expected_errors(b"#####"), 5.0 * 10f64.powf(-0.2)));
        // Forty bases of Q 40 are expected to hold 0.004 errors.
        assert!(close(expected_errors(&[b'I'; 40]), 0.004));
    }

    #[test]
    fn numbers_are_written_as_usearch_writes_them() {
        // Pairs of a value and C's "%.2g" of it.
        for (value, written) in [
            (0.0, "0"),
            (1.234e-05, "1.2e-05"),
            (0.00012, "0.00012"),
            (0.0012, "0.0012"),
            (0.0996, "0.1"),
            (0.1, "0.1"),
            (0.12, "0.12"),
            (0.125, "0.12"),
            (0.995, "0.99"),
            (1.0, "1"),
            (1.5, "1.5"),
            (9.95, "9.9"),
            (9.96, "10"),
            (12.3, "12"),
            (99.4, "99"),
            (99.6, "1e+02"),
            (123.0, "1.2e+02"),
            (1234.5, "1.2e+03"),
        ] {
            assert_eq!(two_significant(value), written, "{value}");
        }
    }

    #[test]
    fn the_number_goes_into_the_name_and_comes_back() {
        assert_eq!(annotated("read7", 0.1234), "read7;ee=0.12;");
        assert_eq!(annotated("read7;sample=A;", 2.0), "read7;sample=A;ee=2;");
        assert_eq!(annotation_of("read7;ee=0.12;"), Some(0.12));
        // What merging adds to a name, and how it is read back.
        let merged = annotated_as_merged("read7", 0.1234, 145, 3);
        assert_eq!(merged, "read7;ee=0.12;overlap=145;differences=3;");
        assert_eq!(annotation_of(&merged), Some(0.12));
        assert_eq!(count_in(&merged, "overlap"), Some(145));
        assert_eq!(count_in(&merged, "differences"), Some(3));
        assert_eq!(count_in("read7;ee=0.12;", "overlap"), None);
        assert_eq!(count_in("read7;overlaps=5;", "overlap"), None);
        assert_eq!(count_in("read7;overlap=many;", "overlap"), None);
        assert_eq!(
            annotation_of("read7;sample=A;ee=1.2e-05;size=3;"),
            Some(1.2e-05)
        );
        assert_eq!(annotation_of("ee=3;"), Some(3.0));
        assert_eq!(annotation_of("read7"), None);
        assert_eq!(annotation_of("read7;free=2;"), None);
        assert_eq!(annotation_of("read7;ee=many;"), None);
        assert_eq!(annotation_of("read7;ee=-1;"), None);
    }
}
