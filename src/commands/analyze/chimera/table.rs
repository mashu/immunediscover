//! What `analyze chimera` writes beside the rows it was given.

use super::verdict::{Answer, Verdict};
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};

/// The column that is added with `--error-rate-from-plate`.
const ERROR_RATE_COLUMN: &str = "chimera_error_rate";

/// Add to every row the verdict of its sequence and what holds in its
/// well.
pub fn add_columns(table: &mut Frame, judged: &[(Verdict, Answer)]) -> Result<()> {
    let texts = |value: &dyn Fn(&Verdict) -> Option<String>| {
        Column::Str(judged.iter().map(|(verdict, _)| value(verdict)).collect())
    };
    let numbers = |value: &dyn Fn(&Verdict) -> Option<usize>| {
        let number = |(verdict, _): &(Verdict, Answer)| value(verdict).map(|n| n as i64);
        Column::Int(judged.iter().map(number).collect())
    };
    let shares = |value: &dyn Fn(&Verdict) -> Option<f64>| {
        let share = |(verdict, _): &(Verdict, Answer)| value(verdict).map(|x| round_digits(x, 4));
        Column::Float(judged.iter().map(share).collect())
    };
    let in_well = |(_, here): &(Verdict, Answer)| Some(here.label().to_string());
    let join = |v: &Verdict| v.join.clone();
    for (name, column) in [
        (
            "chimera",
            texts(&|v| Some(v.cause.answer().label().to_string())),
        ),
        ("chimera_reason", texts(&|v| Some(v.reason.clone()))),
        (
            "chimera_in_donor",
            Column::Str(judged.iter().map(in_well).collect()),
        ),
        (
            "chimera_start",
            texts(&|v| v.parents.as_ref().map(|(start, _)| start.clone())),
        ),
        (
            "chimera_end",
            texts(&|v| v.parents.as_ref().map(|(_, end)| end.clone())),
        ),
        ("chimera_overlap", numbers(&|v| v.overlap)),
        (
            "chimera_overlap_first",
            numbers(&|v| join(v).map(|join| join.stretch.0)),
        ),
        (
            "chimera_overlap_last",
            numbers(&|v| join(v).map(|join| join.stretch.1)),
        ),
        (
            "chimera_start_differences",
            texts(&|v| join(v).map(|join| join.from_start)),
        ),
        (
            "chimera_end_differences",
            texts(&|v| join(v).map(|join| join.from_end)),
        ),
        ("chimera_donors", numbers(&|v| Some(v.donors))),
        ("chimera_other_donors", numbers(&|v| Some(v.other_donors))),
        ("chimera_parent_ratio", shares(&|v| v.parent_ratio)),
        ("chimera_probability", shares(&|v| v.probability)),
    ] {
        table.set_column(name, column)?;
    }
    Ok(())
}

/// Say in every row which error rate the probabilities rest on; nothing
/// where it could not be measured.
pub fn add_error_rate(table: &mut Frame, per_base: Option<f64>) -> Result<()> {
    let rate = per_base.map(|rate| round_digits(rate, 6));
    table.set_column(ERROR_RATE_COLUMN, Column::Float(vec![rate; table.nrows()]))?;
    Ok(())
}
