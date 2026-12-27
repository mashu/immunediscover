//! Names that were others in earlier versions: the columns and the
//! options that 0.17.0 renamed, and what is said where an old name is met.
//!
//! Up to 0.16.0 the tables called the donor `case` in some columns and
//! `donor` in others; since 0.17.0 it is `donor` everywhere. A table of
//! an earlier version is not read as if it had the new names, and an old
//! option is not taken for the new one: where a column is needed under
//! its new name and the table has it under the old one, or where an old
//! option is given, the message names both and says how to go on.
//!
//! Both lists are also in the guide (`docs/columns.md`, "Names of
//! earlier versions"), from which the page has them
//! (`web/js/columns.js`); a test holds the program and the page to the
//! same lists.

/// The version that renamed them.
pub const SINCE: &str = "0.17.0";

/// Columns of the tables, by their name up to 0.16.0 and their name now.
pub const COLUMNS: [(&str, &str); 11] = [
    ("case", "donor"),
    ("case_count", "donor_count"),
    ("allele_share_of_case", "allele_share_of_donor"),
    ("gene_share_of_case", "gene_share_of_donor"),
    ("cross_case_median_count", "cross_donor_median_count"),
    (
        "cross_case_median_allele_count",
        "cross_donor_median_allele_count",
    ),
    (
        "cross_case_median_gene_count",
        "cross_donor_median_gene_count",
    ),
    (
        "allele_to_cross_case_median_ratio",
        "allele_to_cross_donor_median_ratio",
    ),
    (
        "gene_to_cross_case_median_ratio",
        "gene_to_cross_donor_median_ratio",
    ),
    (
        "case_to_cross_case_median_ratio",
        "donor_to_cross_donor_median_ratio",
    ),
    ("other_case", "other_donor"),
];

/// Options, by their name up to 0.16.0 and their name now.
pub const OPTIONS: [(&str, &str); 5] = [
    ("--case-column", "--donor-column"),
    ("--case-pattern", "--donor-pattern"),
    ("--min-cases", "--min-donors"),
    ("--min-case-median-ratio", "--min-donor-median-ratio"),
    ("--workdir", "--work-dir"),
];

/// What to say of a table that is needed with the column `wanted` and
/// has, among `columns`, the name that column had before [`SINCE`]. `None`
/// when `wanted` was not renamed or the table does not have its old name.
pub fn column_note<S: AsRef<str>>(wanted: &str, columns: &[S]) -> Option<String> {
    let (old, new) = COLUMNS.iter().find(|(_, new)| *new == wanted)?;
    columns.iter().any(|name| name.as_ref() == *old).then(|| {
        format!(
            "The column '{old}' is called '{new}' since immunediscover {SINCE}, and the table is of an earlier version. Make it again with this version, or rename the column in the first line of the file"
        )
    })
}

/// What to say of an option of the command line that is called otherwise
/// since [`SINCE`]: `given` as it was written, with or without its value
/// (`--case-column=name`).
pub fn option_note(given: &str) -> Option<String> {
    let name = given.split('=').next().unwrap_or(given);
    let (old, new) = OPTIONS.iter().find(|(old, _)| *old == name)?;
    Some(format!(
        "'{old}' is called '{new}' since immunediscover {SINCE}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_old_column_is_named_with_the_new_one_and_what_to_do() {
        let note = column_note("donor", &["well", "case", "name"]).unwrap();
        assert_eq!(
            note,
            "The column 'case' is called 'donor' since immunediscover 0.17.0, and the table is of an earlier version. Make it again with this version, or rename the column in the first line of the file"
        );
        assert!(column_note("other_donor", &["other_case"]).is_some());
        // A table without the old name lacks the column, and that is all.
        assert_eq!(column_note("donor", &["well", "name"]), None);
        // A column that was not renamed has nothing to say.
        assert_eq!(column_note("well", &["case"]), None);
    }

    #[test]
    fn an_old_option_is_named_with_the_new_one() {
        assert_eq!(
            option_note("--case-column").as_deref(),
            Some("'--case-column' is called '--donor-column' since immunediscover 0.17.0")
        );
        assert_eq!(
            option_note("--min-cases=2").as_deref(),
            Some("'--min-cases' is called '--min-donors' since immunediscover 0.17.0")
        );
        assert_eq!(option_note("--donor-column"), None);
        assert_eq!(option_note("--case"), None);
    }

    #[test]
    fn every_name_is_renamed_once_and_to_a_name_with_donor() {
        for (old, new) in COLUMNS.iter().chain(&OPTIONS) {
            assert_ne!(old, new);
            assert!(!new.contains("case"), "{new}");
        }
        let olds: std::collections::BTreeSet<&str> = COLUMNS
            .iter()
            .chain(&OPTIONS)
            .map(|(old, _)| *old)
            .collect();
        assert_eq!(olds.len(), COLUMNS.len() + OPTIONS.len());
    }
}
