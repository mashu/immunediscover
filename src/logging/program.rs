//! The name of the program, as it has to be typed.
//!
//! The installer names the program `immunediscover-rs` where another
//! program called `immunediscover` is installed already. Whatever tells
//! the person what to type (the hint under an error, the examples of the
//! help, the command line in the log, the script for the Tab key) names
//! the program as it was started, so that the line starts this program
//! and not the other one.

use std::ffi::OsStr;
use std::path::Path;
use std::sync::OnceLock;

/// The name of the program unless it was started under another.
pub const USUAL_NAME: &str = "immunediscover";

/// The name the installer gives the program where another program
/// called `immunediscover` is installed (`install.sh`).
pub const NAME_BESIDE_ANOTHER: &str = "immunediscover-rs";

static STARTED_AS: OnceLock<String> = OnceLock::new();

/// The name in the first word of a command line: the file without its
/// folders, as the usage line of the help shows it.
fn name_in(first_word: &OsStr) -> Option<&str> {
    Path::new(first_word)
        .file_name()?
        .to_str()
        .filter(|name| !name.is_empty())
}

/// Note the name the program was started under, from the first word of
/// its command line. The program does this once, when it starts; code
/// that uses the commands as a library does not, and its messages name
/// the program as it is usually called.
pub fn started_as(first_word: Option<&OsStr>) {
    if let Some(name) = first_word.and_then(name_in) {
        let _ = STARTED_AS.set(name.to_string());
    }
}

/// What to type to start this program.
pub fn name() -> &'static str {
    STARTED_AS.get().map_or(USUAL_NAME, String::as_str)
}

/// `text`, written with the usual name of the program, for a program
/// called `name`: `name` stands wherever the usual name is a word of its
/// own, so that examples and hints are right for the person who reads
/// them. Where the usual name is part of another name
/// (`immunediscover.log`, the address of the guide, `immunediscover-rs`)
/// it stays.
pub fn renamed(text: &str, name: &str) -> String {
    if name == USUAL_NAME {
        return text.to_string();
    }
    let part_of_a_name = |c: char| c.is_alphanumeric() || "-_./".contains(c);
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find(USUAL_NAME) {
        let (before, found) = rest.split_at(at);
        let after = &found[USUAL_NAME.len()..];
        let stands_alone = !before.chars().next_back().is_some_and(part_of_a_name)
            && !after.chars().next().is_some_and(part_of_a_name);
        out.push_str(before);
        out.push_str(if stands_alone { name } else { USUAL_NAME });
        rest = after;
    }
    out.push_str(rest);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_name_is_the_file_the_program_was_started_as() {
        fn name(word: &str) -> Option<&str> {
            name_in(OsStr::new(word))
        }
        assert_eq!(name("immunediscover"), Some("immunediscover"));
        assert_eq!(
            name("/home/ada/.local/bin/immunediscover-rs"),
            Some("immunediscover-rs")
        );
        assert_eq!(
            name("./target/debug/immunediscover"),
            Some("immunediscover")
        );
        // Nothing to go by: the usual name is used.
        assert_eq!(name(""), None);
        assert_eq!(name("/"), None);
    }

    #[test]
    fn what_to_type_follows_the_name_and_other_names_stay() {
        let text = "Example:\n  immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv\n\
                    The log is immunediscover.log. \
                    Guide: https://mashu.github.io/immunediscover/commands/\n\
                    eval \"$(immunediscover completions bash)\"";
        assert_eq!(renamed(text, "immunediscover"), text);
        assert_eq!(
            renamed(text, "immunediscover-rs"),
            "Example:\n  immunediscover-rs search exact demux.tsv.gz IGHV.fasta exact.tsv\n\
             The log is immunediscover.log. \
             Guide: https://mashu.github.io/immunediscover/commands/\n\
             eval \"$(immunediscover-rs completions bash)\""
        );
        // A name that already is the other one is not changed twice.
        assert_eq!(
            renamed("immunediscover-rs serve, or `immunediscover serve`", "imd"),
            "immunediscover-rs serve, or `imd serve`"
        );
    }
}
