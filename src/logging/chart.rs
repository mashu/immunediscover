//! Bar charts on the terminal.
//!
//! A chart shows one number per label as a bar, so that what stands out
//! is seen at a glance: a well with hardly any reads, a gene that did
//! not amplify, a threshold that removes most candidates.
//!
//! On a terminal the chart is drawn with coloured bars. Where the
//! messages go to a file or a pipe, the same numbers are written as
//! plain lines. The log of the run always gets the plain lines.

use std::io::IsTerminal;
use std::sync::atomic::{AtomicBool, Ordering};

use super::run_log::{self, Mark};
use super::style::{colored, Style};
use super::with_thousands;

static HIDDEN: AtomicBool = AtomicBool::new(false);

/// Do not show charts on the screen (`--no-plot`); the numbers still go
/// to the log.
pub fn hide(hidden: bool) {
    HIDDEN.store(hidden, Ordering::Relaxed);
}

/// Narrowest and widest bar, in characters.
const BAR_RANGE: (usize, usize) = (10, 40);
/// Width assumed when the terminal does not say (`COLUMNS`).
const DEFAULT_WIDTH: usize = 80;
/// Parts of a character a bar can end on.
const EIGHTHS: [char; 8] = [' ', '▏', '▎', '▍', '▌', '▋', '▊', '▉'];

/// One bar: a label, its number, and a word or two after it.
#[derive(Debug, Clone, PartialEq)]
pub struct Bar {
    pub label: String,
    pub value: usize,
    pub note: String,
    /// Shown in the colour for values that deserve a look.
    pub low: bool,
}

impl Bar {
    pub fn new(label: impl Into<String>, value: usize) -> Self {
        Bar {
            label: label.into(),
            value,
            note: String::new(),
            low: false,
        }
    }

    /// Words shown after the number.
    pub fn note(mut self, note: impl Into<String>) -> Self {
        self.note = note.into();
        self
    }
}

/// A chart of horizontal bars under a title.
#[derive(Debug, Clone, PartialEq)]
pub struct Bars {
    title: String,
    bars: Vec<Bar>,
}

impl Bars {
    pub fn new(title: impl Into<String>, bars: Vec<Bar>) -> Self {
        Bars {
            title: title.into(),
            bars,
        }
    }

    /// Mark the bars far below the usual value: less than `share` of the
    /// median. Their note says "low" and their bar takes another colour.
    pub fn mark_low(mut self, share: f64) -> Self {
        let mut values: Vec<usize> = self.bars.iter().map(|bar| bar.value).collect();
        if values.len() < 3 {
            return self;
        }
        values.sort_unstable();
        let median = values[values.len() / 2] as f64;
        for bar in &mut self.bars {
            if (bar.value as f64) < share * median {
                bar.low = true;
                bar.note = if bar.note.is_empty() {
                    "low".to_string()
                } else {
                    format!("low, {}", bar.note)
                };
            }
        }
        self
    }

    /// How many bars are marked as low.
    pub fn low_count(&self) -> usize {
        self.bars.iter().filter(|bar| bar.low).count()
    }

    fn label_width(&self) -> usize {
        self.bars
            .iter()
            .map(|bar| bar.label.chars().count())
            .max()
            .unwrap_or(0)
    }

    fn numbers(&self) -> Vec<String> {
        self.bars
            .iter()
            .map(|bar| with_thousands(bar.value))
            .collect()
    }

    /// The numbers as plain lines: label, number, note.
    pub fn plain_lines(&self) -> Vec<String> {
        let label_width = self.label_width();
        let numbers = self.numbers();
        let number_width = numbers.iter().map(String::len).max().unwrap_or(0);
        let mut lines = vec![self.title.clone()];
        for (bar, number) in self.bars.iter().zip(&numbers) {
            let line = format!(
                "  {:<label_width$}  {number:>number_width$}  {}",
                bar.label, bar.note
            );
            lines.push(line.trim_end().to_string());
        }
        lines
    }

    /// The chart as lines of at most `width` characters, with colour
    /// codes if `colored`.
    pub fn drawn_lines(&self, width: usize, colored: bool) -> Vec<String> {
        let paint = |style: Style, text: &str| {
            if colored {
                super::style::painted(true, style, text)
            } else {
                text.to_string()
            }
        };
        let label_width = self.label_width();
        let numbers = self.numbers();
        let number_width = numbers.iter().map(String::len).max().unwrap_or(0);
        let note_width = self
            .bars
            .iter()
            .map(|bar| bar.note.chars().count())
            .max()
            .unwrap_or(0);
        // "  label  bar number  note"
        let taken = 2 + label_width + 2 + 1 + number_width + 2 + note_width;
        let bar_width = width.saturating_sub(taken).clamp(BAR_RANGE.0, BAR_RANGE.1);
        let largest = self.bars.iter().map(|bar| bar.value).max().unwrap_or(0);
        let mut lines = vec![paint(Style::Strong, &self.title)];
        for (bar, number) in self.bars.iter().zip(&numbers) {
            let drawn = bar_of(bar.value, largest, bar_width);
            let filler = " ".repeat(bar_width - drawn.chars().count());
            let style = if bar.low { Style::LowBar } else { Style::Bar };
            let note = if bar.note.is_empty() {
                String::new()
            } else if bar.low {
                paint(Style::LowBar, &bar.note)
            } else {
                paint(Style::Faint, &bar.note)
            };
            let line = format!(
                "  {:<label_width$}  {}{filler} {number:>number_width$}  {note}",
                bar.label,
                paint(style, &drawn)
            );
            lines.push(line.trim_end().to_string());
        }
        lines
    }

    /// Show the chart: drawn on a terminal, as plain lines elsewhere, and
    /// always as plain lines in the log.
    pub fn show(&self) {
        if self.bars.is_empty() {
            return;
        }
        for line in self.plain_lines() {
            run_log::write(Mark::Info, &line);
        }
        if HIDDEN.load(Ordering::Relaxed) || super::is_quiet() {
            return;
        }
        let lines = if std::io::stderr().is_terminal() {
            self.drawn_lines(terminal_width(), colored())
        } else {
            self.plain_lines()
        };
        eprintln!();
        for line in lines {
            eprintln!("{line}");
        }
        eprintln!();
    }
}

/// Order of names with numbers in them as people read them: IGHV1-2
/// before IGHV1-18, IGHD2-2 before IGHD10-1.
pub fn natural_order(a: &str, b: &str) -> std::cmp::Ordering {
    fn pieces(name: &str) -> Vec<(String, u64)> {
        let mut pieces = Vec::new();
        let mut rest = name;
        while !rest.is_empty() {
            let text_end = rest
                .find(|c: char| c.is_ascii_digit())
                .unwrap_or(rest.len());
            let (text, tail) = rest.split_at(text_end);
            let digits_end = tail
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(tail.len());
            let (digits, tail) = tail.split_at(digits_end);
            pieces.push((text.to_string(), digits.parse().unwrap_or(0)));
            rest = tail;
        }
        pieces
    }
    pieces(a).cmp(&pieces(b)).then_with(|| a.cmp(b))
}

/// A bar for `value` where `largest` fills `width` characters. A value
/// above zero always shows.
fn bar_of(value: usize, largest: usize, width: usize) -> String {
    if largest == 0 || value == 0 {
        return String::new();
    }
    let eighths = ((value as f64 / largest as f64) * (width * 8) as f64).round() as usize;
    let eighths = eighths.clamp(1, width * 8);
    let mut bar = "█".repeat(eighths / 8);
    if eighths % 8 > 0 {
        bar.push(EIGHTHS[eighths % 8]);
    }
    bar
}

fn terminal_width() -> usize {
    std::env::var("COLUMNS")
        .ok()
        .and_then(|columns| columns.parse::<usize>().ok())
        .filter(|columns| *columns >= 40)
        .unwrap_or(DEFAULT_WIDTH)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chart() -> Bars {
        Bars::new(
            "Reads per donor",
            vec![
                Bar::new("D01", 12_000),
                Bar::new("D02", 6_000),
                Bar::new("D03", 300).note("well 3"),
                Bar::new("D04", 0),
            ],
        )
    }

    #[test]
    fn bars_are_as_long_as_their_share_of_the_largest() {
        assert_eq!(bar_of(40, 40, 10), "██████████");
        assert_eq!(bar_of(20, 40, 10), "█████");
        assert_eq!(bar_of(10, 40, 10), "██▌");
        assert_eq!(bar_of(0, 40, 10), "");
        // A value above zero is never invisible.
        assert_eq!(bar_of(1, 1_000_000, 10), "▏");
        assert_eq!(bar_of(5, 0, 10), "");
    }

    #[test]
    fn a_chart_lines_up_labels_bars_and_numbers() {
        let lines = chart().drawn_lines(32, false);
        assert_eq!(
            lines,
            vec![
                "Reads per donor",
                "  D01  ██████████ 12,000",
                "  D02  █████       6,000",
                "  D03  ▎             300  well 3",
                "  D04                  0",
            ]
        );
        assert!(lines.iter().all(|line| line.chars().count() <= 32));
        // A wide terminal gives longer bars, up to a limit.
        let wide = chart().drawn_lines(200, false);
        assert_eq!(wide[1].matches('█').count(), BAR_RANGE.1);
    }

    #[test]
    fn names_are_ordered_as_people_read_them() {
        let mut genes = vec![
            "IGHV1-18",
            "IGHV3-9",
            "IGHV1-2",
            "IGHV10-1",
            "IGHV3-30-3",
            "IGHV3-30",
        ];
        genes.sort_by(|a, b| natural_order(a, b));
        assert_eq!(
            genes,
            vec![
                "IGHV1-2",
                "IGHV1-18",
                "IGHV3-9",
                "IGHV3-30",
                "IGHV3-30-3",
                "IGHV10-1"
            ]
        );
    }

    #[test]
    fn low_values_are_marked() {
        let marked = chart().mark_low(0.1);
        assert_eq!(marked.low_count(), 2);
        let lines = marked.plain_lines();
        assert_eq!(
            lines,
            vec![
                "Reads per donor",
                "  D01  12,000",
                "  D02   6,000",
                "  D03     300  low, well 3",
                "  D04       0  low",
            ]
        );
        let drawn = marked.drawn_lines(60, true);
        assert!(drawn[0].starts_with("\x1b[1m"));
        assert!(drawn[1].contains("\x1b[36m█"), "an ordinary bar");
        assert!(drawn[3].contains("\x1b[33m"), "a low bar: {}", drawn[3]);
        assert!(drawn[4].contains("\x1b[33mlow\x1b[0m"));
        // Two bars say nothing about what is usual.
        let two = Bars::new("x", vec![Bar::new("a", 100), Bar::new("b", 1)]).mark_low(0.1);
        assert_eq!(two.low_count(), 0);
    }
}
