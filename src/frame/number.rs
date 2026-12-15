//! What number a text stands for.
//!
//! There is one answer for the whole program. The reader of tables asks
//! it when it finds the kind of a column ([`super::infer_column`]), and
//! the table commands ask it where they compare or order cells as
//! numbers.
//!
//! A number is written as digits, with or without a sign before them, a
//! decimal point among them and an exponent after them: `7`, `-3`, `+7`,
//! `007`, `0.50`, `.5`, `5.`, `1e5`, `2.5E-3`. `NaN`, `Inf` and
//! `Infinity`, in capital or small letters and with or without a sign,
//! are what the program writes for a number that is none and for one
//! beyond all numbers, and they are read as that. Nothing else is a
//! number: no blank, no comma, no `0x10`, no `1_000`.
//!
//! Digits alone are a whole number, which is held and compared exactly,
//! as far as a whole number of the program reaches (19 digits). Every
//! other number is held as the float nearest to it. A text whose value
//! no float is near to is no number: `1e400` is larger than the largest
//! float, and `1e-400` is not zero and nearer to zero than the smallest.
//! Read as the nearest float they would be `Inf` and `0`, and two of
//! them would count as equal though they are not.

/// The number a text stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Number {
    /// Digits alone, with or without a sign.
    Whole(i64),
    /// Any other number.
    Float(f64),
}

impl Number {
    /// The number `text` stands for, if it is written as one.
    pub fn read(text: &str) -> Option<Number> {
        let unsigned = text.strip_prefix(['+', '-']).unwrap_or(text);
        let digits_alone = !unsigned.is_empty() && unsigned.bytes().all(|b| b.is_ascii_digit());
        if digits_alone {
            if let Ok(whole) = text.parse() {
                return Some(Number::Whole(whole));
            }
        }
        let special = ["nan", "inf", "infinity"]
            .iter()
            .any(|word| unsigned.eq_ignore_ascii_case(word));
        // The words are told from the digits first: what else Rust reads
        // as a float is what is described above.
        let starts_as_digits = unsigned
            .bytes()
            .next()
            .is_some_and(|b| b.is_ascii_digit() || b == b'.');
        if !special && !starts_as_digits {
            return None;
        }
        let value: f64 = text.parse().ok()?;
        if special {
            return Some(Number::Float(value));
        }
        // The digits before the exponent say whether the number is zero.
        let mantissa = unsigned.split(['e', 'E']).next().unwrap_or("");
        let written_as_zero = !mantissa.bytes().any(|b| (b'1'..=b'9').contains(&b));
        let held = value.is_finite() && (value != 0.0 || written_as_zero);
        held.then_some(Number::Float(value))
    }

    /// The number as a float: the nearest one, for a whole number of
    /// more digits than a float keeps.
    pub fn as_f64(self) -> f64 {
        match self {
            Number::Whole(whole) => whole as f64,
            Number::Float(float) => float,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digits_alone_are_a_whole_number() {
        for (text, whole) in [
            ("7", 7),
            ("-3", -3),
            ("+7", 7),
            ("007", 7),
            ("0", 0),
            ("-0", 0),
            ("9223372036854775807", i64::MAX),
            ("-9223372036854775808", i64::MIN),
        ] {
            assert_eq!(Number::read(text), Some(Number::Whole(whole)), "{text}");
        }
        // One more than the largest whole number is the float nearest to it.
        assert_eq!(
            Number::read("9223372036854775808"),
            Some(Number::Float(9_223_372_036_854_775_808.0))
        );
    }

    #[test]
    fn a_point_or_an_exponent_makes_a_float() {
        for (text, float) in [
            ("0.50", 0.5),
            (".5", 0.5),
            ("5.", 5.0),
            ("-2.25", -2.25),
            ("+1.5", 1.5),
            ("1e5", 100_000.0),
            ("2.5E-3", 0.0025),
            ("1e+2", 100.0),
            ("007.5", 7.5),
            ("0e400", 0.0),
            ("0.000e-999", 0.0),
        ] {
            assert_eq!(Number::read(text), Some(Number::Float(float)), "{text}");
        }
        assert_eq!(Number::read("7").map(Number::as_f64), Some(7.0));
    }

    #[test]
    fn the_words_for_no_number_and_for_beyond_all_numbers_are_read() {
        for text in ["NaN", "nan", "-NaN", "+nan"] {
            let read = Number::read(text).map(Number::as_f64);
            assert!(read.is_some_and(f64::is_nan), "{text}");
        }
        for text in ["Inf", "inf", "+Inf", "Infinity", "INFINITY"] {
            assert_eq!(
                Number::read(text),
                Some(Number::Float(f64::INFINITY)),
                "{text}"
            );
        }
        assert_eq!(Number::read("-inf"), Some(Number::Float(f64::NEG_INFINITY)));
    }

    #[test]
    fn what_is_written_otherwise_is_no_number() {
        for text in [
            "",
            " ",
            " 7",
            "7 ",
            "1 000",
            "1,5",
            "1_000",
            "0x10",
            "e5",
            ".",
            "+",
            "-",
            "--1",
            "1e",
            "1.2.3",
            "seven",
            "infinite",
            "na",
            "IGHV1-2*02",
            "12a",
            "½",
        ] {
            assert_eq!(Number::read(text), None, "{text:?}");
        }
    }

    #[test]
    fn a_value_no_float_is_near_to_is_no_number() {
        for text in ["1e400", "-1e400", "1e-400", "0.1e-999", "123456789e999"] {
            assert_eq!(Number::read(text), None, "{text}");
        }
        // The largest and the smallest float are numbers.
        assert_eq!(
            Number::read("1.7976931348623157e308"),
            Some(Number::Float(f64::MAX))
        );
        assert_eq!(Number::read("5e-324"), Some(Number::Float(5e-324)));
    }
}
