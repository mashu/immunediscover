//! What the program tells the person running it.
//!
//! Messages go to stderr, so that commands printing results to stdout
//! (`fasta add-hash`, `fasta diff`) stay pipe-friendly, and to the log of
//! the run ([`run_log`]). On a terminal, warnings and errors are coloured
//! ([`style`]); the log never is.

pub mod chart;
mod progress;
pub mod run_log;
pub mod style;

pub use progress::Progress;

use std::sync::atomic::{AtomicBool, Ordering};

use run_log::Mark;
use style::{paint, Style};

static QUIET: AtomicBool = AtomicBool::new(false);

/// Whether informational messages are silenced on the screen.
pub fn is_quiet() -> bool {
    QUIET.load(Ordering::Relaxed)
}

#[doc(hidden)]
pub fn emit_info(message: std::fmt::Arguments<'_>) {
    let message = message.to_string();
    run_log::write(Mark::Info, &message);
    if !QUIET.load(Ordering::Relaxed) {
        eprintln!("{message}");
    }
}

#[doc(hidden)]
pub fn emit_warn(message: std::fmt::Arguments<'_>) {
    let message = message.to_string();
    run_log::write(Mark::Warning, &message);
    eprintln!("{} {message}", paint(Style::Warning, "warning:"));
}

/// The line that reports a failure, with `error:` in colour on a
/// terminal.
pub fn error_line(report: &str) -> String {
    match report.strip_prefix("error:") {
        Some(rest) => format!("{}{rest}", paint(Style::Error, "error:")),
        None => report.to_string(),
    }
}

/// A message about what the program is doing or has found.
#[macro_export]
macro_rules! info {
    ($($arg:tt)*) => { $crate::logging::emit_info(format_args!($($arg)*)) };
}

/// A warning: the run goes on, but the person should know.
#[macro_export]
macro_rules! warn {
    ($($arg:tt)*) => { $crate::logging::emit_warn(format_args!($($arg)*)) };
}

/// `1234567` as `1,234,567`.
pub fn with_thousands(number: usize) -> String {
    let digits = number.to_string();
    let mut text = String::with_capacity(digits.len() + digits.len() / 3);
    for (i, digit) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

/// A number with what it counts: `1 row`, `2 rows`, `0 rows`.
pub fn counted(number: usize, one: &str, many: &str) -> String {
    format!("{number} {}", if number == 1 { one } else { many })
}

/// A span of time as people say it: `8.4 s`, `2 min 41 s`, `1 h 05 min`.
pub fn spoken_duration(seconds: f64) -> String {
    let whole = seconds.round() as u64;
    if seconds < 60.0 {
        format!("{seconds:.1} s")
    } else if whole < 3600 {
        format!("{} min {:02} s", whole / 60, whole % 60)
    } else {
        format!("{} h {:02} min", whole / 3600, whole % 3600 / 60)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_and_durations_read_naturally() {
        assert_eq!(with_thousands(0), "0");
        assert_eq!(with_thousands(999), "999");
        assert_eq!(with_thousands(1000), "1,000");
        assert_eq!(with_thousands(1234567), "1,234,567");
        assert_eq!(counted(1, "row", "rows"), "1 row");
        assert_eq!(counted(0, "row", "rows"), "0 rows");
        assert_eq!(counted(1295, "row", "rows"), "1295 rows");
        assert_eq!(spoken_duration(8.44), "8.4 s");
        assert_eq!(spoken_duration(161.2), "2 min 41 s");
        assert_eq!(spoken_duration(3900.0), "1 h 05 min");
    }
}
