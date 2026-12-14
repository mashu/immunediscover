//! Column type inference for delimited text.
//!
//! A column's type is detected from its first value and promoted as
//! later values disagree, so the result can depend on value order:
//!
//! * the first value decides between integer, float, boolean and text;
//! * an integer column becomes float when a float appears;
//! * any other disagreement turns the column into text (cells verbatim).
//!
//! A table that is read and written again must hold the same names, so a
//! cell is a whole number or a truth value only when it is written as
//! the program writes one: `7` and `-3` are whole numbers, `true` and
//! `false` truth values. `007`, `+5`, a padded ` 7`, a number too long
//! for a whole number, `T` and `TRUE` are what names look like, and stay
//! text. (CSV.jl, which this module followed at first, reads `007` as 7
//! and `T` as true; a donor called `007` then left a command as `7`.)
//! Numbers with a decimal point or an exponent keep their value and may
//! be written differently (`0.50` as `0.5`).

use super::column::Column;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Int,
    Float,
    Bool,
    Text,
}

/// A whole number written as the program writes one: digits, a minus
/// sign for a negative number, no padding, no plus sign and no leading
/// zeros. Writing the value gives the cell back.
fn parse_int(cell: &str) -> Option<i64> {
    let digits = cell.strip_prefix('-').unwrap_or(cell);
    let plain = match digits.as_bytes() {
        [] => false,
        [b'0'] => digits.len() == cell.len(),
        [b'0', ..] => false,
        all => all.iter().all(u8::is_ascii_digit),
    };
    if !plain {
        return None;
    }
    cell.parse().ok()
}

/// A number with a decimal point or an exponent, `NaN` or `Inf`. Digits
/// alone are a whole number or, with leading zeros or too many of them,
/// a name: they are no float.
fn parse_float(cell: &str) -> Option<f64> {
    let trimmed = cell.trim_matches(' ');
    let unsigned = trimmed.strip_prefix(['+', '-']).unwrap_or(trimmed);
    let special = ["nan", "inf", "infinity"]
        .iter()
        .any(|s| unsigned.eq_ignore_ascii_case(s));
    let whole = unsigned.split(['.', 'e', 'E']).next().unwrap_or("");
    let looks_numeric = unsigned
        .bytes()
        .next()
        .is_some_and(|b| b.is_ascii_digit() || b == b'.')
        && whole.len() < unsigned.len()
        && !(whole.len() > 1 && whole.starts_with('0'));
    if !(special || looks_numeric) {
        return None;
    }
    trimmed.parse().ok()
}

/// A cell of a column of floats: a float, or a whole number among them.
fn parse_number(cell: &str) -> Option<f64> {
    parse_float(cell).or_else(|| parse_int(cell).map(|whole| whole as f64))
}

fn parse_bool(cell: &str) -> Option<bool> {
    match cell {
        "true" => Some(true),
        "false" => Some(false),
        _ => None,
    }
}

/// Type suggested by a single value.
fn detect(cell: &str) -> Kind {
    if parse_int(cell).is_some() {
        Kind::Int
    } else if parse_float(cell).is_some() {
        Kind::Float
    } else if parse_bool(cell).is_some() {
        Kind::Bool
    } else {
        Kind::Text
    }
}

/// Column type after seeing `cell` in a column currently typed `kind`.
fn promote(kind: Kind, cell: &str) -> Kind {
    match kind {
        Kind::Int if parse_int(cell).is_some() => Kind::Int,
        Kind::Int | Kind::Float if parse_number(cell).is_some() => Kind::Float,
        Kind::Bool if parse_bool(cell).is_some() => Kind::Bool,
        _ => Kind::Text,
    }
}

/// Whether a value reads as text. A column with one such value is a
/// text column, its cells kept as written.
pub fn reads_as_text(cell: &str) -> bool {
    detect(cell) == Kind::Text
}

/// Turn raw cells (`None` = empty, unquoted field) into a typed column.
///
/// With `force_text` the cells are kept verbatim (CSV.jl `types=String`).
pub fn infer_column(cells: Vec<Option<String>>, force_text: bool) -> Column {
    if force_text {
        return Column::Str(cells);
    }
    let mut kind: Option<Kind> = None;
    for cell in cells.iter().flatten() {
        kind = Some(match kind {
            None => detect(cell),
            Some(kind) => promote(kind, cell),
        });
        if kind == Some(Kind::Text) {
            break;
        }
    }
    match kind {
        Some(Kind::Int) => Column::Int(
            cells
                .iter()
                .map(|c| c.as_deref().and_then(parse_int))
                .collect(),
        ),
        Some(Kind::Float) => Column::Float(
            cells
                .iter()
                .map(|c| c.as_deref().and_then(parse_number))
                .collect(),
        ),
        Some(Kind::Bool) => Column::Bool(
            cells
                .iter()
                .map(|c| c.as_deref().and_then(parse_bool))
                .collect(),
        ),
        // Text, or a column with no values at all.
        Some(Kind::Text) | None => Column::Str(cells),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn infer(cells: &[&str]) -> Column {
        infer_column(
            cells
                .iter()
                .map(|c| (!c.is_empty()).then(|| c.to_string()))
                .collect(),
            false,
        )
    }

    #[test]
    fn a_whole_number_is_one_written_as_the_program_writes_it() {
        assert_eq!(
            infer(&["7", "-3", "0", "12"]),
            Column::from_ints([7, -3, 0, 12])
        );
        // What a name looks like stays as it is written, in whatever
        // order the cells come.
        for names in [
            ["007", "12", "1"],
            ["12", "007", "1"],
            ["+5", "-3", "3"],
            [" 5", "6 ", "7"],
            ["-0", "1", "2"],
            ["1", "2", "99999999999999999999"],
            ["99999999999999999999", "1", "2"],
        ] {
            assert_eq!(infer(&names), Column::from_strings(names), "{names:?}");
        }
    }

    #[test]
    fn floats_include_special_values_and_promote_ints() {
        assert_eq!(
            infer(&["1.0", "2", "3.50"]),
            Column::from_floats([1.0, 2.0, 3.5])
        );
        assert_eq!(
            infer(&["1e5", ".5", "5."]),
            Column::from_floats([1e5, 0.5, 5.0])
        );
        assert_eq!(infer(&["1", "2.5"]), Column::from_floats([1.0, 2.5]));
        assert_eq!(
            infer(&["2.5", "1", "-3"]),
            Column::from_floats([2.5, 1.0, -3.0])
        );
        assert_eq!(infer(&["1E5", "0.50"]), Column::from_floats([1e5, 0.5]));
        // Leading zeros before the point are not how a number is written.
        assert_eq!(
            infer(&["007.5", "1.5"]),
            Column::from_strings(["007.5", "1.5"])
        );
        assert_eq!(infer(&["1.5", "007"]), Column::from_strings(["1.5", "007"]));
        let special = infer(&["NaN", "Inf", "-Inf"]);
        let values = special.to_f64().unwrap();
        assert!(values[0].unwrap().is_nan());
        assert_eq!(values[1], Some(f64::INFINITY));
        assert_eq!(values[2], Some(f64::NEG_INFINITY));
    }

    #[test]
    fn truth_values_are_the_two_words_the_program_writes() {
        assert_eq!(infer(&["true", "false"]), Column::from_bools([true, false]));
        // A column of bases, or of the letters of another program, is text.
        for names in [
            ["T", "F", "T"],
            ["TRUE", "FALSE", "TRUE"],
            ["true", "1", "0"],
        ] {
            assert_eq!(infer(&names), Column::from_strings(names), "{names:?}");
        }
    }

    #[test]
    fn detection_depends_on_value_order() {
        // An integer column does not become boolean.
        assert!(matches!(infer(&["1", "T"]), Column::Str(_)));
        assert!(matches!(infer(&["1", "abc"]), Column::Str(_)));
        assert!(matches!(infer(&["T", "A"]), Column::Str(_)));
        assert!(matches!(infer(&["1.5", "true"]), Column::Str(_)));
    }

    #[test]
    fn missing_cells_are_preserved() {
        assert_eq!(
            infer(&["1", "", "3"]),
            Column::Int(vec![Some(1), None, Some(3)])
        );
        assert_eq!(infer(&["", ""]), Column::Str(vec![None, None]));
    }

    #[test]
    fn forced_text_keeps_cells_verbatim() {
        let c = infer_column(vec![Some("007".into()), Some("8".into())], true);
        assert_eq!(c, Column::from_strings(["007", "8"]));
    }
}
