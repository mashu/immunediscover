//! Progress of a long step.

use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use super::streams::{self, Stream};
use super::{emit_info, spoken_duration, with_thousands};

/// Progress of a long step, shown on stderr.
///
/// On a terminal one line is redrawn a few times per second, with a bar,
/// the speed and the time left. When stderr goes to a file, a plain line
/// is written every ten seconds instead. [`Progress::finish`] always
/// writes the total time, the number of threads the work was spread over
/// and the average speed.
///
/// [`Progress::add`] may be called from many threads; it costs one atomic
/// addition unless a line is due. When the amount of work is not known
/// beforehand (`total` 0), the line shows what is done and the speed.
///
/// A step that stops on an error never reaches [`Progress::finish`]: the
/// line that was being redrawn is then taken off the screen when the
/// value is dropped, so that the error does not stand behind it.
pub struct Progress {
    doing: &'static str,
    done_as: &'static str,
    unit: &'static str,
    total: usize,
    done: AtomicUsize,
    /// Milliseconds since `started` at which the last line was written.
    last_line: AtomicU64,
    started: std::time::Instant,
    on_terminal: bool,
    /// Whether a redrawn line stands on the screen.
    line_on_screen: AtomicBool,
}

const BAR_WIDTH: usize = 24;

/// Back to the start of the line, and erase what stands there.
const ERASE_LINE: &str = "\r\x1b[K";

impl Progress {
    /// Start counting `total` items of `unit` ("reads"). `doing` and
    /// `done_as` name the step while it runs and afterwards ("Aligning",
    /// "Aligned").
    pub fn new(
        doing: &'static str,
        done_as: &'static str,
        unit: &'static str,
        total: usize,
    ) -> Self {
        Progress {
            doing,
            done_as,
            unit,
            total,
            done: AtomicUsize::new(0),
            last_line: AtomicU64::new(0),
            started: std::time::Instant::now(),
            on_terminal: Stream::Messages.is_terminal(),
            line_on_screen: AtomicBool::new(false),
        }
    }

    /// Milliseconds between two lines.
    fn interval(&self) -> u64 {
        if self.on_terminal {
            200
        } else {
            10_000
        }
    }

    /// Count `count` more items as done.
    pub fn add(&self, count: usize) {
        let done = self.done.fetch_add(count, Ordering::Relaxed) + count;
        let now = self.started.elapsed().as_millis() as u64;
        let last = self.last_line.load(Ordering::Relaxed);
        if now < last + self.interval() {
            return;
        }
        // Only the thread that moves the clock forward writes.
        let moved =
            self.last_line
                .compare_exchange(last, now, Ordering::Relaxed, Ordering::Relaxed);
        if moved.is_ok() {
            self.write_line(done, now as f64 / 1000.0);
        }
    }

    fn line(&self, done: usize, seconds: f64) -> String {
        if self.total == 0 {
            let rate = if seconds > 0.0 {
                done as f64 / seconds
            } else {
                0.0
            };
            return format!(
                "{}: {} {}, {} {} per second",
                self.doing,
                with_thousands(done),
                self.unit,
                with_thousands(rate.round() as usize),
                self.unit
            );
        }
        let done = done.min(self.total);
        let share = if self.total == 0 {
            1.0
        } else {
            done as f64 / self.total as f64
        };
        let rate = if seconds > 0.0 {
            done as f64 / seconds
        } else {
            0.0
        };
        let left = if rate > 0.0 {
            format!(
                ", about {} left",
                spoken_duration((self.total - done) as f64 / rate)
            )
        } else {
            String::new()
        };
        let counts = format!(
            "{:>3.0}%  {} of {} {}, {} {} per second{left}",
            100.0 * share,
            with_thousands(done),
            with_thousands(self.total),
            self.unit,
            with_thousands(rate.round() as usize),
            self.unit,
        );
        if self.on_terminal {
            let filled = (share * BAR_WIDTH as f64).round() as usize;
            format!(
                "{} [{}{}] {counts}",
                self.doing,
                "#".repeat(filled),
                "-".repeat(BAR_WIDTH - filled)
            )
        } else {
            format!("{}: {counts}", self.doing)
        }
    }

    /// What is written when a line is due: on a terminal the line that
    /// takes the place of the one before, elsewhere a line of its own.
    fn next_line(&self, done: usize, seconds: f64) -> String {
        let line = self.line(done, seconds);
        if self.on_terminal {
            // Back to the start of the line, write, erase what is left of
            // the line before.
            self.line_on_screen.store(true, Ordering::Relaxed);
            format!("\r{line}\x1b[K")
        } else {
            format!("{line}\n")
        }
    }

    fn write_line(&self, done: usize, seconds: f64) {
        streams::say_part(&self.next_line(done, seconds));
    }

    /// What takes the redrawn line off the screen, when one stands
    /// there; afterwards none does.
    fn erasing(&self) -> Option<&'static str> {
        self.line_on_screen
            .swap(false, Ordering::Relaxed)
            .then_some(ERASE_LINE)
    }

    /// End the step: the total time and the average speed are written.
    pub fn finish(self) {
        let seconds = self.started.elapsed().as_secs_f64();
        if let Some(erase) = self.erasing() {
            streams::say_part(erase);
        }
        let done = self.done.load(Ordering::Relaxed);
        let rate = if seconds > 0.0 {
            done as f64 / seconds
        } else {
            done as f64
        };
        // Through the messages, so that the log has the time and speed.
        emit_info(format_args!(
            "{}",
            finished_line(
                self.done_as,
                done,
                self.unit,
                seconds,
                rate,
                rayon::current_num_threads()
            )
        ));
    }
}

impl Drop for Progress {
    fn drop(&mut self) {
        if let Some(erase) = self.erasing() {
            streams::say_part(erase);
        }
    }
}

/// The line that ends a step: what was done, how long it took, on how
/// many threads and how fast.
fn finished_line(
    done_as: &str,
    done: usize,
    unit: &str,
    seconds: f64,
    rate: f64,
    threads: usize,
) -> String {
    format!(
        "{done_as} {} {unit} in {} on {threads} thread{} ({} {unit} per second)",
        with_thousands(done),
        spoken_duration(seconds),
        if threads == 1 { "" } else { "s" },
        with_thousands(rate.round() as usize),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_progress_line_tells_share_speed_and_time_left() {
        let mut progress = Progress::new("Aligning", "Aligned", "reads", 200_000);
        progress.on_terminal = false;
        assert_eq!(
            progress.line(50_000, 10.0),
            "Aligning:  25%  50,000 of 200,000 reads, 5,000 reads per second, about 30.0 s left"
        );
        progress.on_terminal = true;
        assert_eq!(
            progress.line(50_000, 10.0),
            "Aligning [######------------------]  25%  50,000 of 200,000 reads, 5,000 reads per second, about 30.0 s left"
        );
        // Without a known amount of work: what is done, and the speed.
        let open = Progress::new("Searching", "Searched", "bases", 0);
        assert_eq!(
            open.line(3_000_000, 2.0),
            "Searching: 3,000,000 bases, 1,500,000 bases per second"
        );
        // Nothing done yet: no speed to tell the time left from.
        assert!(!progress.line(0, 0.0).contains("left"));
        progress.add(123);
        assert_eq!(progress.done.load(Ordering::Relaxed), 123);
    }

    #[test]
    fn a_redrawn_line_is_taken_off_the_screen_once() {
        // On a terminal the line of a step stands on the screen until
        // the step ends, by `finish` or by an error: then it is erased,
        // and nothing is erased a second time.
        let mut progress = Progress::new("Aligning", "Aligned", "reads", 10);
        progress.on_terminal = true;
        assert_eq!(progress.erasing(), None, "no line was drawn yet");
        let drawn = progress.next_line(5, 1.0);
        assert!(
            drawn.starts_with("\rAligning [") && drawn.ends_with("\x1b[K"),
            "{drawn:?}"
        );
        assert_eq!(progress.erasing(), Some("\r\x1b[K"));
        assert_eq!(progress.erasing(), None);
        // In a file every line stays: there is nothing to erase.
        let mut logged = Progress::new("Aligning", "Aligned", "reads", 10);
        logged.on_terminal = false;
        assert_eq!(
            logged.next_line(5, 1.0),
            "Aligning:  50%  5 of 10 reads, 5 reads per second, about 1.0 s left\n"
        );
        assert_eq!(logged.erasing(), None);
    }

    #[test]
    fn the_last_line_says_how_many_threads_worked() {
        assert_eq!(
            finished_line("Aligned", 194_128, "reads", 8.5, 22_838.6, 8),
            "Aligned 194,128 reads in 8.5 s on 8 threads (22,839 reads per second)"
        );
        assert_eq!(
            finished_line("Merged", 10, "pairs", 2.0, 5.0, 1),
            "Merged 10 pairs in 2.0 s on 1 thread (5 pairs per second)"
        );
    }
}
