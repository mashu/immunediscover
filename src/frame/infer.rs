//! Finding the kind of a column from its cells.
//!
//! The kind of a column follows from its filled cells, whatever their
//! order:
//!
//! * whole numbers, when every cell is one;
//! * numbers, when every cell is a number and one of them is written
//!   with a decimal point or an exponent;
//! * truth values, when every cell is `true` or `false`;
//! * text in every other case, and when no cell is filled: every cell is
//!   then kept as it is written.
//!
//! What number a text stands for is said in one place
//! ([`super::number`]). A table that is read and written again must
//! hold the same names, so a cell is a whole number or a truth value
//! here only when it is also written as the program writes one: `7` and
//! `-3` are whole numbers, `true` and `false` truth values. `007`, `+5`,
//! a number too long for a whole number, `T` and `TRUE` are what names
//! look like, and stay text; a donor called `007` must not leave a
//! command as `7`. Numbers with a decimal point or an exponent keep
//! their value and may be written differently (`0.50` as `0.5`), unless
//! zeros stand before them (`007.5`). A cell that is no number
//! (`1e400`, which no number of the program is near to, or a padded
//! ` 7`) is text, and is kept as it is written.

use super::column::Column;
use super::number::Number;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Int,
    Float,
    Bool,
    Text,
}

/// A whole number written as the program writes one: digits, a minus
/// sign for a negative number, no plus sign and no leading zeros.
/// Writing the value gives the cell back.
fn parse_int(cell: &str) -> Option<i64> {
    match Number::read(cell)? {
        Number::Whole(whole) if whole.to_string() == cell => Some(whole),
        _ => None,
    }
}

/// A number with a decimal point or an exponent, `NaN` or `Inf`. Digits
/// alone are a whole number or, with leading zeros or too many of them,
/// a name: they are no float here.
fn parse_float(cell: &str) -> Option<f64> {
    let Number::Float(value) = Number::read(cell)? else {
        return None;
    };
    let unsigned = cell.strip_prefix(['+', '-']).unwrap_or(cell);
    let digits_alone = unsigned.bytes().all(|b| b.is_ascii_digit());
    let before_the_point = unsigned.split(['.', 'e', 'E']).next().unwrap_or("");
    let leading_zeros = before_the_point.len() > 1 && before_the_point.starts_with('0');
    (!digits_alone && !leading_zeros).then_some(value)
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

/// The column of the cells of a table as they are written (`None`: an
/// empty cell), of the kind its cells have.
///
/// With `force_text` the column is text whatever its cells look like,
/// and every cell is kept as it is written.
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
            [" 1.5", "2.5", "3"],
            ["1.5 ", "2.5", "3"],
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
    fn a_number_no_float_can_hold_is_text() {
        // Larger than the largest float, and nearer to zero than the
        // smallest: read as numbers they would be written as `Inf` and
        // `0.0`, which is not what the cells say.
        for names in [
            ["1e400", "1.5", "2"],
            ["1.5", "-1e400", "2"],
            ["1e-400", "1.5", "2"],
            ["1.5", "0.1e-999", "2"],
        ] {
            assert_eq!(infer(&names), Column::from_strings(names), "{names:?}");
        }
        // Zero is zero with any exponent, and the largest and smallest
        // floats are numbers.
        assert_eq!(
            infer(&["0e400", "0.0e-400", "1.7976931348623157e308", "5e-324"]),
            Column::from_floats([0.0, 0.0, f64::MAX, 5e-324])
        );
    }

    #[test]
    fn the_kind_of_a_column_does_not_depend_on_the_order_of_its_cells() {
        // Every order of the same cells gives the same kind of column.
        fn kind(column: &Column) -> &'static str {
            column.type_name()
        }
        for cells in [
            ["1", "2.5", "3"],
            ["1", "true", "3"],
            ["1.5", "true", "x"],
            ["true", "false", "1"],
            ["007", "1", "2.5"],
            ["1", "", "2.5"],
            ["", "", "true"],
        ] {
            let orders = [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ];
            let first = kind(&infer(&cells));
            for order in orders {
                let shuffled: Vec<&str> = order.iter().map(|&i| cells[i]).collect();
                assert_eq!(kind(&infer(&shuffled)), first, "{shuffled:?}");
            }
        }
        // One cell that is no number makes the column text.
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
    fn a_column_read_as_text_keeps_every_cell_as_written() {
        let c = infer_column(vec![Some("007".into()), Some("8".into())], true);
        assert_eq!(c, Column::from_strings(["007", "8"]));
    }
}
