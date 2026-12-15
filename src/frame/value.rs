//! The values of the cells of a table, their order and their equality.
//!
//! There is one order ([`Value::total_cmp`]) and one equality
//! ([`Value::key`]), and they agree: two values have the same key exactly
//! when neither comes before the other. So sorting, grouping and joining
//! never depend on the order of the rows.
//!
//! * Numbers come first, in the order of their values, whether they are
//!   written as whole numbers or not: 1 and 1.0 are one value. Zero with
//!   a minus sign (`-0.0`) is a value of its own, just before zero, as
//!   it is written differently. `NaN` comes after every other number and
//!   is equal to itself.
//! * Text comes after the numbers, in the order of its bytes (capital
//!   letters before small ones, `10` before `9`).
//! * An empty cell comes last and is equal to itself.

use std::cmp::Ordering;

use super::float_fmt::format_float;

/// A borrowed view of one table cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Value<'a> {
    Missing,
    Int(i64),
    Float(f64),
    Bool(bool),
    Str(&'a str),
}

impl<'a> Value<'a> {
    pub fn is_missing(&self) -> bool {
        matches!(self, Value::Missing)
    }

    /// Numeric view (`Bool` counts as 0/1).
    pub fn as_f64(&self) -> Option<f64> {
        match *self {
            Value::Int(v) => Some(v as f64),
            Value::Float(v) => Some(v),
            Value::Bool(v) => Some(if v { 1.0 } else { 0.0 }),
            _ => None,
        }
    }

    /// The value as text, as it is written into a table. An empty cell
    /// is the empty text: no word stands in for it, so that what was
    /// empty stays empty and nothing is ever called "missing".
    pub fn text(&self) -> String {
        match *self {
            Value::Missing => String::new(),
            Value::Int(v) => v.to_string(),
            Value::Float(v) => format_float(v),
            Value::Bool(v) => v.to_string(),
            Value::Str(s) => s.to_string(),
        }
    }

    /// Hashable identity used for grouping, de-duplication and joins.
    pub fn key(&self) -> Key<'a> {
        match *self {
            Value::Missing => Key::Missing,
            Value::Int(v) => Key::Int(v),
            Value::Bool(v) => Key::Int(v as i64),
            Value::Float(v) => float_key(v),
            Value::Str(s) => Key::Str(s),
        }
    }

    /// The total order described at the top of this file.
    pub fn total_cmp(&self, other: &Value<'_>) -> Ordering {
        match (self.rank(), other.rank()) {
            (a, b) if a != b => a.cmp(&b),
            _ => match (self, other) {
                (Value::Str(a), Value::Str(b)) => a.as_bytes().cmp(b.as_bytes()),
                (Value::Int(a), Value::Int(b)) => a.cmp(b),
                (Value::Bool(a), Value::Bool(b)) => a.cmp(b),
                (Value::Missing, Value::Missing) => Ordering::Equal,
                _ => match (self.number(), other.number()) {
                    (Number::Whole(a), Number::Whole(b)) => a.cmp(&b),
                    (Number::Other(a), Number::Other(b)) => cmp_numbers(a, b),
                    (Number::Whole(a), Number::Other(b)) => cmp_whole(a, b),
                    (Number::Other(a), Number::Whole(b)) => cmp_whole(b, a).reverse(),
                },
            },
        }
    }

    /// The value as a number: a whole number where it is one (a truth
    /// value is 0 or 1), so that whole numbers of any size are compared
    /// exactly. What is no number at all is compared like `NaN`; values
    /// of different kinds never get here ([`Value::rank`]).
    fn number(&self) -> Number {
        match *self {
            Value::Int(v) => Number::Whole(v),
            Value::Bool(v) => Number::Whole(i64::from(v)),
            Value::Float(v) => match whole(v) {
                Some(v) => Number::Whole(v),
                None => Number::Other(v),
            },
            Value::Str(_) | Value::Missing => Number::Other(f64::NAN),
        }
    }

    /// Numbers before text, text before empty cells.
    fn rank(&self) -> u8 {
        match self {
            Value::Int(_) | Value::Float(_) | Value::Bool(_) => 0,
            Value::Str(_) => 1,
            Value::Missing => 2,
        }
    }
}

/// A number as it is compared.
enum Number {
    Whole(i64),
    /// A number with a fraction, one too large for a whole number of a
    /// cell, zero with a minus sign, an infinity or `NaN`.
    Other(f64),
}

/// The whole number `v` is, if it is one that a cell of whole numbers
/// can hold. Zero with a minus sign is none.
fn whole(v: f64) -> Option<i64> {
    // 2^63: the first number above the whole numbers of a cell. Every
    // float below it and not below its negative, without a fraction, is
    // one of them exactly.
    const END: f64 = 9_223_372_036_854_775_808.0;
    let is_whole =
        v.fract() == 0.0 && (-END..END).contains(&v) && !(v == 0.0 && v.is_sign_negative());
    is_whole.then_some(v as i64)
}

/// The order of two numbers of which at least one is no whole number:
/// `NaN` after everything, `-0.0` before `0.0`.
fn cmp_numbers(a: f64, b: f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (false, false) => a.total_cmp(&b),
    }
}

/// The order of a whole number and a number that is none ([`whole`]).
fn cmp_whole(a: i64, b: f64) -> Ordering {
    const END: f64 = 9_223_372_036_854_775_808.0;
    if b.is_nan() || b >= END {
        Ordering::Less
    } else if b < -END {
        Ordering::Greater
    } else {
        // `b` lies between two whole numbers a cell can hold, or is zero
        // with a minus sign, which comes just before zero.
        let below = b.floor() as i64;
        if a <= below && !(b == 0.0 && a == 0) {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    }
}

/// What makes two values equal: values with the same key are one value
/// for grouping, for telling rows apart and for joining.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Key<'a> {
    Missing,
    /// A whole number, however it is written (`1`, `1.0`, `true`).
    Int(i64),
    /// The bits of a number that is no whole number; every `NaN` has the
    /// same.
    Float(u64),
    Str(&'a str),
}

fn float_key<'a>(v: f64) -> Key<'a> {
    if v.is_nan() {
        return Key::Float(f64::NAN.to_bits());
    }
    match whole(v) {
        Some(v) => Key::Int(v),
        None => Key::Float(v.to_bits()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_come_before_text_and_empty_cells_last() {
        assert_eq!(Value::Int(1).total_cmp(&Value::Float(1.5)), Ordering::Less);
        assert_eq!(
            Value::Float(f64::NAN).total_cmp(&Value::Float(1e300)),
            Ordering::Greater
        );
        assert_eq!(
            Value::Missing.total_cmp(&Value::Str("zzz")),
            Ordering::Greater
        );
        assert_eq!(
            Value::Float(7.5).total_cmp(&Value::Str("7")),
            Ordering::Less
        );
        // Text is in the order of its bytes, not of the numbers it shows.
        assert_eq!(Value::Str("10").total_cmp(&Value::Str("9")), Ordering::Less);
        assert_eq!(Value::Str("Z").total_cmp(&Value::Str("a")), Ordering::Less);
    }

    #[test]
    fn a_number_is_the_same_however_it_is_written() {
        assert_eq!(Value::Int(1).key(), Value::Float(1.0).key());
        assert_eq!(Value::Bool(true).key(), Value::Int(1).key());
        assert_ne!(Value::Float(0.0).key(), Value::Float(-0.0).key());
        assert_eq!(Value::Float(f64::NAN).key(), Value::Float(-f64::NAN).key());
        // Whole numbers too large to be told apart as floats are told
        // apart as what they are.
        let large = 9_007_199_254_740_993_i64; // 2^53 + 1
        assert_eq!(
            Value::Int(large).total_cmp(&Value::Int(large - 1)),
            Ordering::Greater
        );
        assert_eq!(
            Value::Int(large).total_cmp(&Value::Float(9_007_199_254_740_992.0)),
            Ordering::Greater
        );
        assert_ne!(
            Value::Int(large).key(),
            Value::Float(9_007_199_254_740_992.0).key()
        );
        assert_eq!(
            Value::Int(1 << 60).key(),
            Value::Float((1u64 << 60) as f64).key()
        );
    }

    #[test]
    fn two_values_have_one_key_exactly_when_neither_comes_first() {
        let values = [
            Value::Missing,
            Value::Int(0),
            Value::Int(1),
            Value::Int(-1),
            Value::Int(i64::MAX),
            Value::Int(i64::MIN),
            Value::Int(9_007_199_254_740_993),
            Value::Bool(false),
            Value::Bool(true),
            Value::Float(0.0),
            Value::Float(-0.0),
            Value::Float(1.0),
            Value::Float(-1.0),
            Value::Float(0.5),
            Value::Float(-0.5),
            Value::Float(9_007_199_254_740_992.0),
            Value::Float(9_223_372_036_854_775_808.0),
            Value::Float(-9_223_372_036_854_775_808.0),
            Value::Float(1e300),
            Value::Float(f64::INFINITY),
            Value::Float(f64::NEG_INFINITY),
            Value::Float(f64::NAN),
            Value::Str(""),
            Value::Str("1"),
            Value::Str("a"),
        ];
        for a in &values {
            for b in &values {
                let (ab, ba) = (a.total_cmp(b), b.total_cmp(a));
                assert_eq!(ab, ba.reverse(), "{a:?} {b:?}");
                assert_eq!(a.key() == b.key(), ab == Ordering::Equal, "{a:?} {b:?}");
                // The order is one order: what comes before a value
                // comes before everything after it.
                for c in &values {
                    if ab != Ordering::Greater && b.total_cmp(c) != Ordering::Greater {
                        assert_ne!(a.total_cmp(c), Ordering::Greater, "{a:?} {b:?} {c:?}");
                    }
                }
            }
        }
    }
}
