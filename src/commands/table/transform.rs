//! `table transform`: rewrite a column from regex capture groups.

use std::path::Path;

use super::common::{load, regex, save_gz};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::info;

/// Rewrite one cell: the first match of `regex` is replaced by
/// `replacement`, in which `\\1`, `\\2`, ... stand for the capture groups;
/// text around the match is kept. Returns `(new value, concatenated
/// captures)`; a cell without a match is returned unchanged.
fn rewrite(regex: &fancy_regex::Regex, value: &str, replacement: &str) -> (String, String) {
    let Ok(Some(captures)) = regex.captures(value) else {
        return (value.to_string(), String::new());
    };
    let matched = captures.get(0).expect("group 0 is the whole match");
    let substitute = expand(replacement, captures.len() - 1, |group| {
        captures.get(group).map_or("", |c| c.as_str())
    });
    let mut extracted = String::new();
    for group in 1..captures.len() {
        if let Some(capture) = captures.get(group) {
            extracted.push_str(capture.as_str());
        }
    }
    let result = format!(
        "{}{}{}",
        &value[..matched.start()],
        substitute,
        &value[matched.end()..]
    );
    (result, extracted)
}

/// The replacement with every `\\1`, `\\2`, ... put in place: the number
/// after a backslash is read as far as it names a group of the pattern
/// (`\\10` is group 10 when there are ten groups, else group 1 followed by
/// `0`). The replacement is read once from left to right, so the text of
/// a group is never read as a reference itself. A backslash that names
/// no group stays as it is.
fn expand<'a>(replacement: &str, groups: usize, text_of: impl Fn(usize) -> &'a str) -> String {
    let mut out = String::with_capacity(replacement.len());
    let mut rest = replacement;
    while let Some(at) = rest.find('\\') {
        out.push_str(&rest[..at]);
        let after = &rest[at + 1..];
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        // The longest number that names a group.
        let named = (1..=digits)
            .rev()
            .find_map(|length| match after[..length].parse::<usize>() {
                Ok(group) if (1..=groups).contains(&group) => Some((length, group)),
                _ => None,
            });
        match named {
            Some((length, group)) => {
                out.push_str(text_of(group));
                rest = &after[length..];
            }
            None => {
                out.push('\\');
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// Transform `column` of `input`; optionally store the captured text in
/// `new_column`.
pub fn run(
    input: &Path,
    output: &Path,
    column: &str,
    pattern: &str,
    replacement: &str,
    new_column: Option<&str>,
) -> Result<Frame> {
    let mut table = load(input, output)?;
    info!("Transforming column '{column}' using pattern: {pattern}");
    let regex = regex(pattern)?;
    if let Some(name) = new_column.filter(|name| table.has_column(name)) {
        return Err(Error::invalid(format!(
            "--new-column: the table already has a column '{name}', and it would be written over. Give the new column a name the table does not have"
        )));
    }
    // The cells as they stand in the file; an empty cell is the empty
    // text, which a pattern such as `^$` finds.
    let original: Vec<String> = table
        .strs(column)?
        .iter()
        .map(|cell| cell.clone().unwrap_or_default())
        .collect();
    let (transformed, extracted): (Vec<String>, Vec<String>) = original
        .iter()
        .map(|value| rewrite(&regex, value, replacement))
        .unzip();
    let changed = original
        .iter()
        .zip(&transformed)
        .filter(|(before, after)| before != after)
        .count();
    info!("Transformed {changed} values in column '{column}'");
    table.set_column(column, Column::from_strings(transformed))?;
    if let Some(name) = new_column {
        table.set_column(name, Column::from_strings(extracted))?;
        info!("Added new column '{name}'");
    }
    let saved = save_gz(output, &table)?;
    info!("Transformed data saved to: {}", saved.display());
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_match_is_replaced() {
        let regex = regex("(.*)_(.*)").unwrap();
        assert_eq!(
            rewrite(&regex, "ABC_123", "\\1-\\2"),
            ("ABC-123".into(), "ABC123".into())
        );
        let digits = super::regex("(\\d+)").unwrap();
        assert_eq!(rewrite(&digits, "ID_123_x", "<\\1>").0, "ID_<123>_x");
        assert_eq!(
            rewrite(&digits, "none", "\\1"),
            ("none".into(), String::new())
        );
        // A group that did not take part in the match expands to nothing.
        let optional = super::regex("a(b)?c").unwrap();
        assert_eq!(rewrite(&optional, "xacx", "[\\1]").0, "x[]x");
    }

    /// The replacement is read once: what a group holds is put in as it
    /// is, also when it looks like a reference. (Group after group was
    /// replaced in the whole text, so `\\1` inside the text of group 2
    /// was replaced as well.)
    #[test]
    fn the_text_of_a_group_is_never_read_as_a_reference() {
        let two = regex(r"(\w+) (.+)").unwrap();
        assert_eq!(rewrite(&two, r"A B\1C", r"\2-\1").0, r"B\1C-A");
        // A number that names no group stays, and so does a lone backslash.
        assert_eq!(rewrite(&two, "A B", r"\3|\1|\x|\").0, r"\3|A|\x|\");
        // `\10` is group 1 and a nought when the pattern has two groups.
        assert_eq!(rewrite(&two, "A B", r"\10").0, "A0");
        let ten = regex("(a)(b)(c)(d)(e)(f)(g)(h)(i)(j)").unwrap();
        assert_eq!(rewrite(&ten, "abcdefghij", r"\10\1").0, "ja");
    }
}
