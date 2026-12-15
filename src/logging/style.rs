//! Colours on the terminal.
//!
//! Colour is used only where a person is looking: on a terminal, unless
//! it was switched off with `--color never` or the `NO_COLOR` variable.
//! Nothing written to a file or a pipe, and nothing in the log, carries
//! colour codes. The two standard streams are looked at one by one: the
//! help printed into a file is plain while an error on the screen is
//! coloured.

use std::sync::atomic::{AtomicBool, Ordering};

use super::streams::Stream;

static MESSAGES_COLORED: AtomicBool = AtomicBool::new(false);
static RESULTS_COLORED: AtomicBool = AtomicBool::new(false);

fn decision(stream: Stream) -> &'static AtomicBool {
    match stream {
        Stream::Messages => &MESSAGES_COLORED,
        Stream::Results => &RESULTS_COLORED,
    }
}

/// When to use colour.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum When {
    /// On a terminal, unless `NO_COLOR` is set.
    #[default]
    Auto,
    Always,
    Never,
}

/// Whether `choice` means colour for a stream, given whether that stream
/// is a terminal.
fn decide(choice: When, on_terminal: bool, no_color: bool, dumb: bool) -> bool {
    match choice {
        When::Always => true,
        When::Never => false,
        When::Auto => on_terminal && !no_color && !dumb,
    }
}

/// Decide once, at the start of the program, where colour is used: for
/// each of the two standard streams by where that stream goes. Returns
/// the decision for the messages.
pub fn set(choice: When) -> bool {
    let no_color = std::env::var_os("NO_COLOR").is_some_and(|value| !value.is_empty());
    let dumb = std::env::var_os("TERM").is_some_and(|term| term == "dumb");
    for stream in [Stream::Results, Stream::Messages] {
        let colored = decide(choice, stream.is_terminal(), no_color, dumb);
        decision(stream).store(colored, Ordering::Relaxed);
    }
    colored()
}

/// Whether messages are coloured.
pub fn colored() -> bool {
    colored_on(Stream::Messages)
}

/// Whether what is written to `stream` is coloured.
pub fn colored_on(stream: Stream) -> bool {
    decision(stream).load(Ordering::Relaxed)
}

/// What a piece of text is, which decides how it looks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Style {
    /// The word `error:`.
    Error,
    /// The word `warning:`.
    Warning,
    /// The word that ends a run well.
    Good,
    /// A heading.
    Strong,
    /// Text of less weight, such as a scale.
    Faint,
    /// The bar of a chart.
    Bar,
    /// The bar of a value that is low.
    LowBar,
}

impl Style {
    fn code(self) -> &'static str {
        match self {
            Style::Error => "1;31",
            Style::Warning => "1;33",
            Style::Good => "1;32",
            Style::Strong => "1",
            Style::Faint => "2",
            Style::Bar => "36",
            Style::LowBar => "33",
        }
    }
}

/// `text` in the look of `style`, or unchanged where colour is off.
pub fn paint(style: Style, text: &str) -> String {
    painted(colored(), style, text)
}

pub(super) fn painted(colored: bool, style: Style, text: &str) -> String {
    if colored {
        format!("\x1b[{}m{text}\x1b[0m", style.code())
    } else {
        text.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colour_is_for_people_at_a_terminal() {
        assert!(decide(When::Auto, true, false, false));
        assert!(!decide(When::Auto, false, false, false), "a file or pipe");
        assert!(!decide(When::Auto, true, true, false), "NO_COLOR");
        assert!(!decide(When::Auto, true, false, true), "TERM=dumb");
        assert!(decide(When::Always, false, true, true));
        assert!(!decide(When::Never, true, false, false));
    }

    #[test]
    fn text_is_unchanged_without_colour() {
        assert_eq!(painted(false, Style::Error, "error:"), "error:");
        assert_eq!(
            painted(true, Style::Error, "error:"),
            "\x1b[1;31merror:\x1b[0m"
        );
        assert_eq!(painted(true, Style::Bar, "██"), "\x1b[36m██\x1b[0m");
    }
}
