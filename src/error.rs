//! Crate-wide error type.
//!
//! Messages are written for the person at the keyboard: they name the
//! file, say what is wrong with it and, where there is one, the remedy.

use std::path::PathBuf;

/// Convenience alias used throughout the crate.
pub type Result<T> = std::result::Result<T, Error>;

/// Every failure the library can report.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{}: {}", path.display(), describe_io(source))]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("{}", describe_io(.0))]
    BareIo(#[from] std::io::Error),

    #[error("{}: {message}", path.display())]
    Parse { path: PathBuf, message: String },

    /// Files named on the command line that cannot be used; found before
    /// any work starts. `misplaced` is set when they look like each
    /// other's kind, so that the order of the arguments can be shown.
    #[error("{}", describe_inputs(problems))]
    Inputs {
        problems: Vec<String>,
        misplaced: bool,
    },

    #[error("{}", describe_missing_column(file.as_deref(), column, available))]
    MissingColumn {
        /// The file the table was read from, when it is known.
        file: Option<String>,
        column: String,
        available: Vec<String>,
    },

    #[error(
        "the column '{column}' holds {}, but {} needed",
        kind_in_words(found),
        kind_needed(expected)
    )]
    ColumnType {
        column: String,
        expected: &'static str,
        found: &'static str,
    },

    #[error("'{pattern}' is not a valid pattern (regular expression): {message}")]
    Regex { pattern: String, message: String },

    #[error("{tool}: {message}")]
    ExternalTool { tool: &'static str, message: String },

    #[error("{0}")]
    Invalid(String),

    /// The settings of a command cannot be used as they are: two of them
    /// contradict each other, or one asks for what another rules out.
    /// No file has to be looked at to see it, so the command line is
    /// what is wrong, and the run is refused like any mistyped command
    /// line.
    #[error("{0}")]
    Settings(String),

    /// No failure: the result the command was asked for is already there,
    /// written by the same command on the same files
    /// (the record of the run, `io::record`). The run ends well, and says
    /// so.
    #[error("{0}")]
    AlreadyDone(String),

    /// No failure: what the command prints on standard output is read by
    /// nobody any more (`... | head -1` has what it wanted and closed the
    /// pipe). Raised where standard output is written
    /// (`logging::streams`); the command ends quietly.
    #[error("what the command prints is read no further")]
    ReaderGone,
}

impl Error {
    /// Free-form validation failure.
    pub fn invalid(message: impl Into<String>) -> Self {
        Error::Invalid(message.into())
    }

    /// Settings that cannot be used together, whatever the files hold.
    pub fn settings(message: impl Into<String>) -> Self {
        Error::Settings(message.into())
    }

    /// Whether the command line is what has to change: the settings are
    /// wrong in themselves, not the files they were used on.
    pub fn is_wrong_command_line(&self) -> bool {
        matches!(self, Error::Settings(_))
    }

    /// Wrap an I/O error with the path it happened on.
    pub fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Error::Io {
            path: path.into(),
            source,
        }
    }

    /// Malformed file content.
    pub fn parse(path: impl Into<PathBuf>, message: impl Into<String>) -> Self {
        Error::Parse {
            path: path.into(),
            message: message.into(),
        }
    }

    /// Failure of an external program (blastn, makeblastdb, curl).
    pub fn tool(tool: &'static str, message: impl Into<String>) -> Self {
        Error::ExternalTool {
            tool,
            message: message.into(),
        }
    }

    /// Whether the files of the command line may be in the wrong order.
    pub fn is_misplaced_input(&self) -> bool {
        matches!(
            self,
            Error::Inputs {
                misplaced: true,
                ..
            }
        )
    }
}

/// An I/O failure in plain words.
pub fn describe_io(error: &std::io::Error) -> String {
    use std::io::ErrorKind;
    match error.kind() {
        ErrorKind::NotFound => "there is no such file or folder".to_string(),
        ErrorKind::PermissionDenied => {
            "permission denied: you are not allowed to read or write it".to_string()
        }
        ErrorKind::IsADirectory => "this is a folder, not a file".to_string(),
        ErrorKind::StorageFull => "the disk is full".to_string(),
        ErrorKind::InvalidData => format!("the content cannot be read ({error})"),
        ErrorKind::UnexpectedEof => {
            "the file ends too early; it may be incomplete or damaged".to_string()
        }
        _ => error.to_string(),
    }
}

/// The content of a column in words, from the short type names.
fn kind_in_words(kind: &str) -> &str {
    match kind {
        "String" => "text",
        "Int" => "whole numbers",
        "Float" | "numeric" => "numbers",
        "Bool" => "true/false values",
        other => other,
    }
}

fn kind_needed(kind: &str) -> String {
    match kind_in_words(kind) {
        "text" => "text is".to_string(),
        words => format!("{words} are"),
    }
}

fn describe_inputs(problems: &[String]) -> String {
    match problems {
        [only] => only.clone(),
        many => {
            let mut text = format!("{} files cannot be used:", many.len());
            for problem in many {
                text.push_str("\n  - ");
                text.push_str(problem);
            }
            text
        }
    }
}

fn describe_missing_column(file: Option<&str>, column: &str, available: &[String]) -> String {
    let place = match file {
        Some(file) => format!("{file}: there is no column '{column}'"),
        None => format!("there is no column '{column}'"),
    };
    if available.is_empty() {
        return format!("{place}; the table has no columns at all");
    }
    if let Some(note) = crate::renamed::column_note(column, available) {
        return format!("{place}. {note}");
    }
    let near = nearest_name(column, available)
        .map(|name| format!(" Did you mean '{name}'?"))
        .unwrap_or_default();
    format!(
        "{place}.{near} The table has the columns: {}",
        available.join(", ")
    )
}

/// The column name the user most likely meant: the same letters in
/// another case, or one or two typing errors away.
fn nearest_name<'a>(wanted: &str, available: &'a [String]) -> Option<&'a str> {
    let lower = wanted.to_lowercase();
    if let Some(same) = available.iter().find(|name| name.to_lowercase() == lower) {
        return Some(same);
    }
    let allowed = if wanted.chars().count() > 5 { 2 } else { 1 };
    available
        .iter()
        .map(|name| {
            (
                crate::distance::text_distance(&lower, &name.to_lowercase()),
                name,
            )
        })
        .filter(|(distance, _)| *distance <= allowed)
        .min_by_key(|(distance, _)| *distance)
        .map(|(_, name)| name.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(names: &[&str]) -> Vec<String> {
        names.iter().map(|n| n.to_string()).collect()
    }

    #[test]
    fn a_missing_column_says_where_and_what_was_meant() {
        let error = Error::MissingColumn {
            file: Some("plate.tsv".to_string()),
            column: "allele_nmae".to_string(),
            available: names(&["well", "donor", "allele_name"]),
        };
        assert_eq!(
            error.to_string(),
            "plate.tsv: there is no column 'allele_nmae'. Did you mean 'allele_name'? \
             The table has the columns: well, donor, allele_name"
        );
        let error = Error::MissingColumn {
            file: None,
            column: "Donor".to_string(),
            available: names(&["well", "donor"]),
        };
        assert!(error.to_string().contains("Did you mean 'donor'?"));
        let error = Error::MissingColumn {
            file: None,
            column: "zzz".to_string(),
            available: names(&["well", "donor"]),
        };
        assert_eq!(
            error.to_string(),
            "there is no column 'zzz'. The table has the columns: well, donor"
        );
    }

    #[test]
    fn several_unusable_files_are_listed() {
        let error = Error::Inputs {
            problems: vec!["a.tsv (reads): the file is empty.".to_string()],
            misplaced: false,
        };
        assert_eq!(error.to_string(), "a.tsv (reads): the file is empty.");
        let error = Error::Inputs {
            problems: vec!["a: x".to_string(), "b: y".to_string()],
            misplaced: true,
        };
        assert_eq!(
            error.to_string(),
            "2 files cannot be used:\n  - a: x\n  - b: y"
        );
        assert!(error.is_misplaced_input());
    }

    #[test]
    fn io_failures_are_said_in_plain_words() {
        let error = Error::io(
            "reads.tsv",
            std::io::Error::from(std::io::ErrorKind::NotFound),
        );
        assert_eq!(
            error.to_string(),
            "reads.tsv: there is no such file or folder"
        );
    }
}
