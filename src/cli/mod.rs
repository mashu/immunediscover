//! Command-line interface: argument definitions and dispatch.
//!
//! Each argument struct only translates the command line into the plain
//! parameter struct of the corresponding [`crate::commands`] module.
//! Commands are named after what they do and options after what they
//! set; the same thing has the same name in every command (`--min-count`,
//! `--min-ratio`, `--name-column`, `<READS>`, `<ALLELES>`).

mod analyze;
mod discover;
mod fasta;
mod preprocess;
pub mod presets;
mod renamed;
mod search;
mod table;
mod validators;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::builder::styling::{AnsiColor, Effects, Styles};
use clap::error::{ContextKind, ErrorKind};
use clap::{CommandFactory, FromArgMatches, Parser, Subcommand, ValueEnum};

use crate::error::{Error, Result};
use crate::logging::run_log::{self, DEFAULT_LOG_FILE};
use crate::logging::style::{self, paint, Style, When};
use crate::logging::{error_line, spoken_duration};

/// Version written to the log of a run.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// What `--version` prints after the program name. The "(Rust)" tells this
/// program apart from the Julia tool of the same name; the installer
/// looks for it before it replaces an `immunediscover` already installed.
const DISPLAYED_VERSION: &str = concat!(env!("CARGO_PKG_VERSION"), " (Rust)");

const USUAL_ORDER: &str = "\
The usual order of work:
  1. preprocess demultiplex   split the reads of a plate into donors
  2. search exact             count the known alleles in every donor
  3. discover alleles         find alleles that are not in the database
  4. search genome            check that new alleles lie on the right chromosome
  5. analyze haplotype        genotype every donor

Every command explains itself: immunediscover <group> <command> --help
Guide: https://mashu.github.io/immunediscover/";

#[derive(Debug, Parser)]
#[command(
    name = "immunediscover",
    version = DISPLAYED_VERSION,
    about = "Germline allele discovery for immune receptor genes from plate-based genomic libraries",
    after_help = USUAL_ORDER,
    subcommand_required = true,
    arg_required_else_help = true
)]
pub struct Cli {
    #[command(subcommand)]
    command: Command,

    /// Where the log of the run is kept: the command, every message and
    /// how the run ended are added to this file
    /// [default: immunediscover.log in the folder the command is run from]
    #[arg(
        verbatim_doc_comment,
        long = "log",
        value_name = "FILE",
        global = true,
        help_heading = GENERAL
    )]
    log: Option<PathBuf>,
    /// Keep no log of this run
    #[arg(
        long = "no-log",
        global = true,
        conflicts_with = "log",
        help_heading = GENERAL
    )]
    no_log: bool,
    /// Do not draw charts on the screen; their numbers still go to the log
    #[arg(
        long = "no-plot",
        global = true,
        help_heading = GENERAL
    )]
    no_plot: bool,
    /// Colour for warnings, errors, charts and the help: `auto` uses it
    /// on a terminal only
    #[arg(
        verbatim_doc_comment,
        long = "color",
        value_name = "WHEN",
        value_enum,
        default_value_t = ColorWhen::Auto,
        global = true,
        help_heading = GENERAL
    )]
    color: ColorWhen,
}

const GENERAL: &str = "General";

/// When messages are coloured.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ColorWhen {
    /// On a terminal, unless the variable NO_COLOR is set
    Auto,
    Always,
    Never,
}

impl From<ColorWhen> for When {
    fn from(when: ColorWhen) -> Self {
        match when {
            ColorWhen::Auto => When::Auto,
            ColorWhen::Always => When::Always,
            ColorWhen::Never => When::Never,
        }
    }
}

/// How the help looks where colour is on.
fn help_styles() -> Styles {
    Styles::styled()
        .header(AnsiColor::Yellow.on_default() | Effects::BOLD)
        .usage(AnsiColor::Yellow.on_default() | Effects::BOLD)
        .literal(AnsiColor::Cyan.on_default() | Effects::BOLD)
        .placeholder(AnsiColor::Cyan.on_default())
        .error(AnsiColor::Red.on_default() | Effects::BOLD)
        .valid(AnsiColor::Green.on_default())
        .invalid(AnsiColor::Yellow.on_default())
}

/// The colour choice on the command line, read before the rest so that
/// the help and the answer to a mistyped command follow it too.
fn color_choice(args: &[String]) -> When {
    let mut choice = When::Auto;
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let value = match arg.strip_prefix("--color") {
            Some("") => args.next().map(String::as_str),
            Some(rest) => rest.strip_prefix('='),
            None => None,
        };
        match value {
            Some("always") => choice = When::Always,
            Some("never") => choice = When::Never,
            Some("auto") => choice = When::Auto,
            _ => {}
        }
    }
    choice
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Prepare the reads of a plate (demultiplex)
    #[command(subcommand, verbatim_doc_comment)]
    Preprocess(preprocess::PreprocessCommand),
    /// Look for known sequences in the reads or in a genome
    ///
    /// In the reads: `exact`, `nearest`, `heptamer`. In a genome: `genome`.
    #[command(subcommand, verbatim_doc_comment)]
    Search(search::SearchCommand),
    /// Find new alleles, by alignment or with a hidden Markov model
    ///
    /// `alleles` aligns the reads to the known alleles and collects the
    /// sequences that differ from them. `dgenes` finds D genes with a
    /// hidden semi-Markov model of their recombination signals.
    #[command(subcommand, verbatim_doc_comment)]
    Discover(discover::DiscoverCommand),
    /// Analyse the alleles found across donors (cooccurrence, haplotype)
    #[command(subcommand, verbatim_doc_comment)]
    Analyze(analyze::AnalyzeCommand),
    /// Work with result tables (select, filter, sort, join, to-fasta, ...)
    #[command(subcommand, verbatim_doc_comment)]
    Table(table::TableCommand),
    /// Work with FASTA files (merge, diff, add-hash)
    #[command(subcommand, verbatim_doc_comment)]
    Fasta(fasta::FastaCommand),
}

impl Cli {
    /// Execute the selected command.
    pub fn run(self) -> Result<()> {
        match self.command {
            Command::Preprocess(command) => command.run(),
            Command::Search(command) => command.run(),
            Command::Discover(command) => command.run(),
            Command::Analyze(command) => command.run(),
            Command::Table(command) => command.run(),
            Command::Fasta(command) => command.run(),
        }
    }
}

/// Parse the process arguments, run the command and report how it
/// went, on the screen and in the log. Returns the exit status: 0 when
/// the command finished, 1 when it stopped, 2 when the command line was
/// wrong.
pub fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let colored = style::set(color_choice(&args));
    let command = Cli::command().styles(help_styles()).color(if colored {
        clap::ColorChoice::Always
    } else {
        clap::ColorChoice::Never
    });
    let cli = match command
        .try_get_matches()
        .and_then(|matches| Cli::from_arg_matches(&matches))
    {
        Ok(cli) => cli,
        Err(error) => {
            // Help, version and mistyped command lines are answered by
            // clap; a name from before the renaming gets the new one.
            let note = renamed_note(&error, &args);
            let _ = error.print();
            if let Some(note) = note {
                eprintln!("\n  {} {note}", paint(Style::Strong, "note:"));
            }
            return ExitCode::from(error.exit_code().clamp(0, 255) as u8);
        }
    };
    if let Err(error) = cli.start_log(&args) {
        eprintln!("{}", error_line(&failure_report(&error, &args)));
        return ExitCode::FAILURE;
    }
    crate::logging::chart::hide(cli.no_plot);
    let started = std::time::Instant::now();
    match cli.run() {
        Ok(()) => {
            run_log::finish(None);
            let seconds = started.elapsed().as_secs_f64();
            // Quick commands end without a word.
            if seconds >= 1.0 && !crate::logging::is_quiet() {
                eprintln!(
                    "{} in {}",
                    paint(Style::Good, "Finished"),
                    spoken_duration(seconds)
                );
            }
            ExitCode::SUCCESS
        }
        Err(error) => {
            run_log::finish(Some(&format!("error: {error}")));
            eprintln!("{}", error_line(&failure_report(&error, &args)));
            ExitCode::FAILURE
        }
    }
}

impl Cli {
    /// Start the log of the run, unless it was switched off. A log that
    /// cannot be written stops the run only when its file was named.
    fn start_log(&self, args: &[String]) -> Result<()> {
        if self.no_log {
            return Ok(());
        }
        match &self.log {
            Some(path) => run_log::start(path, VERSION, args).map_err(|error| {
                Error::invalid(format!(
                    "{} (log): the log cannot be written: {}. Name another file with --log, or use --no-log",
                    path.display(),
                    crate::error::describe_io(&error)
                ))
            }),
            None => {
                // The default log is a convenience: a folder that cannot
                // be written to is no reason to stop.
                let _ = run_log::start(std::path::Path::new(DEFAULT_LOG_FILE), VERSION, args);
                Ok(())
            }
        }
    }
}

/// The command the arguments name, and its words ("search exact").
fn command_named(args: &[String]) -> (clap::Command, Vec<String>) {
    let mut command = Cli::command();
    let mut words = Vec::new();
    for arg in args {
        // Options may stand before the command (`--no-log search exact`).
        let Some(sub) = command
            .get_subcommands()
            .find(|sub| sub.get_name() == arg)
            .cloned()
        else {
            continue;
        };
        words.push(sub.get_name().to_string());
        command = sub;
    }
    (command, words)
}

/// If the command line failed on a name that was changed, the new name.
fn renamed_note(error: &clap::Error, args: &[String]) -> Option<String> {
    let (_, words) = command_named(args);
    let path = words.join(" ");
    let context = |kind| error.get(kind).map(|value| value.to_string());
    match error.kind() {
        ErrorKind::InvalidSubcommand => {
            let given = context(ContextKind::InvalidSubcommand)?;
            let old = if path.is_empty() {
                given
            } else {
                format!("{path} {given}")
            };
            renamed::COMMANDS
                .iter()
                .find(|(was, _)| *was == old)
                .map(|(was, now)| format!("'{was}' is now '{now}'"))
        }
        ErrorKind::UnknownArgument => {
            let given = context(ContextKind::InvalidArg)?;
            let given = given.split('=').next().unwrap_or(&given);
            renamed::OPTIONS
                .iter()
                .filter(|(command, ..)| *command == path)
                .find_map(|&(_, was, now, short_was, short_now)| {
                    if given == was && was != now {
                        Some(format!("'{was}' is now '{now}'"))
                    } else if !short_was.is_empty() && given == short_was {
                        Some(if short_now.is_empty() {
                            format!("'{short_was}' is no longer a short form; write '{now}'")
                        } else {
                            format!("'{short_was}' is now '{short_now}' ({now})")
                        })
                    } else {
                        None
                    }
                })
        }
        ErrorKind::ValueValidation | ErrorKind::InvalidValue => renamed::REUSED_SHORTS
            .iter()
            .find(|(command, short, _, now)| {
                *command == path
                    && args.iter().any(|arg| arg == short)
                    && context(ContextKind::InvalidArg).is_some_and(|arg| arg.starts_with(now))
            })
            .map(|(_, short, was, now)| {
                format!(
                    "'{short}' now stands for '{now}'; it used to stand for what is now '{was}'"
                )
            }),
        _ => None,
    }
}

/// What is printed when a command fails: the error, the order of the
/// arguments when files seem to have been swapped, and where the help of
/// the command is. The layout follows the messages clap prints for a
/// mistyped command line, so that all errors look alike.
pub fn failure_report(error: &Error, args: &[String]) -> String {
    let (command, words) = command_named(args);
    let path = std::iter::once("immunediscover".to_string())
        .chain(words)
        .collect::<Vec<_>>()
        .join(" ");
    let mut report = format!("error: {error}\n");
    if error.is_misplaced_input() {
        let usage = command
            .bin_name(&path)
            .render_usage()
            .to_string()
            .replacen("Usage: ", "", 1);
        report.push_str(&format!(
            "\nThe files may have been given in the wrong order. The order is:\n  {usage}\n"
        ));
    }
    report.push_str(&format!("\nFor more information, try '{path} --help'."));
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_tree_is_consistent() {
        Cli::command().debug_assert();
    }

    /// The command at `path` ("search exact").
    fn command_at(path: &str) -> clap::Command {
        let mut command = Cli::command();
        for word in path.split(' ') {
            command = command
                .find_subcommand(word)
                .unwrap_or_else(|| panic!("no command '{path}'"))
                .clone();
        }
        command
    }

    #[test]
    fn typical_invocations_parse() {
        let cases: &[&[&str]] = &[
            &["discover", "alleles", "i.tsv", "d.fa", "o.tsv", "-g", "V"],
            &[
                "discover",
                "alleles",
                "i.tsv",
                "d.fa",
                "o.tsv",
                "--blast-args",
                "-task blastn -word_size 7",
                "--partial-as-novel",
            ],
            &["discover", "alleles", "--show-presets"],
            &["discover", "dgenes", "i.tsv", "d.fa", "o.tsv.gz"],
            &["search", "exact", "i.tsv.gz", "d.fa", "o.tsv.gz"],
            &[
                "search",
                "exact",
                "i.tsv.gz",
                "d.fa",
                "o.tsv.gz",
                "--reference-genes",
                "IGHV3-23",
                "IGHV1-2",
                "-g",
                "J",
                "-r",
                "0.2",
            ],
            &[
                "search", "nearest", "r.fa", "d.fa", "o.tsv", "--format", "blast",
            ],
            &[
                "search", "heptamer", "i.tsv.gz", "d.fa", "o.tsv.gz", "s.tsv",
            ],
            &["search", "genome", "i.tsv", "o.tsv", "grch38"],
            &[
                "search", "genome", "i.tsv", "o.tsv", "g1.fa", "g2.fa", "-s", "seq", "-c", "2",
            ],
            &["analyze", "cooccurrence", "i.tsv"],
            &["analyze", "haplotype", "i.tsv", "o.tsv"],
            &["preprocess", "demultiplex", "i.fq", "idx.tsv", "o.tsv"],
            &[
                "table",
                "outer-join",
                "l.tsv",
                "r.tsv",
                "o.tsv",
                "-k",
                "key",
            ],
            &["table", "left-join", "l.tsv", "r.tsv", "o.tsv", "-k", "key"],
            &[
                "table",
                "transform",
                "i.tsv",
                "o.tsv",
                "-c",
                "col",
                "-p",
                "(.*)",
                "-r",
                "\\1",
            ],
            &["table", "count", "i.tsv", "o.tsv", "-g", "col"],
            &["table", "unique", "i.tsv", "o.tsv", "-c", "col"],
            &[
                "table",
                "sort",
                "i.tsv",
                "o.tsv",
                "-c",
                "col",
                "--descending",
            ],
            &[
                "table",
                "filter",
                "i.tsv",
                "o.tsv",
                "-c",
                "col",
                "--pattern",
                "x",
            ],
            &[
                "table",
                "filter",
                "i.tsv",
                "o.tsv",
                "-c",
                "col",
                "--operator",
                ">=",
                "--threshold",
                "-2.5",
            ],
            &["table", "select", "i.tsv", "o.tsv", "-c", "col"],
            &["table", "to-fasta", "i.tsv", "o.fa"],
            &["table", "collect", "*.tsv", "o.tsv"],
            &["table", "exclude", "i.tsv", "o.tsv", "r.fa"],
            &["fasta", "merge", "o.fa", "a.fa", "b.fa"],
            &["fasta", "diff", "a.fa", "b.fa"],
            &["fasta", "add-hash", "i.fa"],
        ];
        for args in cases {
            let full: Vec<&str> = std::iter::once("immunediscover")
                .chain(args.iter().copied())
                .collect();
            Cli::try_parse_from(&full).unwrap_or_else(|e| panic!("{args:?} failed to parse: {e}"));
        }
    }

    #[test]
    fn out_of_range_values_are_rejected() {
        let bad: &[&[&str]] = &[
            &["search", "exact", "i", "d", "o", "--min-ratio", "1.5"],
            &["search", "exact", "i", "d", "o", "--min-count", "0"],
            &["search", "exact", "i", "d", "o", "-g", "X"],
            &["search", "heptamer", "i", "d", "o", "s", "--chain", "TRAV"],
            &["discover", "alleles", "i", "d", "o", "-g", "Q"],
            &["analyze", "cooccurrence", "i", "--cluster-method", "ward"],
            &["table", "filter", "i", "o", "-c", "x", "--operator", "=="],
        ];
        for args in bad {
            let full: Vec<&str> = std::iter::once("immunediscover")
                .chain(args.iter().copied())
                .collect();
            assert!(
                Cli::try_parse_from(&full).is_err(),
                "{args:?} should be rejected"
            );
        }
    }

    #[test]
    fn every_command_and_option_explains_itself() {
        fn walk(command: &clap::Command, path: &str, leaves: &mut usize) {
            assert!(command.get_about().is_some(), "'{path}' has no description");
            for arg in command.get_arguments() {
                let id = arg.get_id().as_str();
                if id == "help" || id == "version" {
                    continue;
                }
                assert!(arg.get_help().is_some(), "'{path}': {id} has no help");
                let takes_value = arg.get_action().takes_values();
                assert!(
                    !takes_value || arg.get_value_names().is_some(),
                    "'{path}': {id} has no value name"
                );
            }
            let subcommands: Vec<_> = command
                .get_subcommands()
                .filter(|sub| sub.get_name() != "help")
                .collect();
            if subcommands.is_empty() {
                *leaves += 1;
                assert!(
                    command.get_after_help().is_some(),
                    "'{path}' shows no example"
                );
            }
            for sub in subcommands {
                walk(sub, &format!("{path} {}", sub.get_name()), leaves);
            }
        }
        let mut leaves = 0;
        walk(&Cli::command(), "immunediscover", &mut leaves);
        assert_eq!(leaves, 23, "commands that do work");
    }

    #[test]
    fn the_same_thing_has_the_same_name_everywhere() {
        fn walk(command: &clap::Command, path: &str, seen: &mut Vec<(String, String)>) {
            for arg in command.get_arguments() {
                if let Some(long) = arg.get_long() {
                    seen.push((path.to_string(), long.to_string()));
                    assert!(
                        long.chars().all(|c| c.is_ascii_lowercase() || c == '-'),
                        "'{path}': --{long} is not written in lower case with hyphens"
                    );
                }
            }
            for sub in command.get_subcommands() {
                walk(sub, &format!("{path} {}", sub.get_name()), seen);
            }
        }
        let mut seen = Vec::new();
        walk(&Cli::command(), "immunediscover", &mut seen);
        // Spellings that were in use for these and must not come back.
        let retired = [
            "mincount",
            "minfullcount",
            "minratio",
            "minfullratio",
            "maxdist",
            "colname",
            "colseq",
            "coldesc",
            "case-col",
            "allele-col",
            "gene-col",
            "mincase",
            "noplot",
            "limit",
            "ratio",
        ];
        for (path, long) in &seen {
            assert!(
                !retired.contains(&long.as_str()),
                "'{path}': --{long} is a retired spelling"
            );
        }
    }

    #[test]
    fn the_table_of_old_names_matches_the_commands() {
        for (was, now) in renamed::COMMANDS {
            command_at(now);
            let (parent, last) = was.rsplit_once(' ').unwrap_or(("", was));
            let parent = if parent.is_empty() {
                Cli::command()
            } else {
                command_at(parent)
            };
            assert!(
                parent.find_subcommand(last).is_none(),
                "'{was}' is listed as renamed but still exists"
            );
        }
        for &(path, was, now, _, short_now) in renamed::OPTIONS {
            let command = command_at(path);
            let root = Cli::command();
            let find = |long: &str| {
                // An option of the command, or one that every command has.
                command
                    .get_arguments()
                    .chain(root.get_arguments())
                    .find(|arg| arg.get_long() == Some(long.trim_start_matches("--")))
            };
            let arg = find(now).unwrap_or_else(|| panic!("'{path}' has no {now}"));
            assert!(
                was == now || find(was).is_none(),
                "'{path}': {was} is listed as renamed but still exists"
            );
            let short = arg.get_short().map(|c| format!("-{c}")).unwrap_or_default();
            assert_eq!(short, short_now, "'{path}': short form of {now}");
        }
    }

    #[test]
    fn an_old_name_is_answered_with_the_new_one() {
        let note = |args: &[&str]| {
            let args: Vec<String> = args.iter().map(|a| a.to_string()).collect();
            let full: Vec<&str> = std::iter::once("immunediscover")
                .chain(args.iter().map(String::as_str))
                .collect();
            let error = Cli::try_parse_from(&full).expect_err("the old name is refused");
            renamed_note(&error, &args)
        };
        assert_eq!(
            note(&["discover", "blast", "i", "d", "o"]).as_deref(),
            Some("'discover blast' is now 'discover alleles'")
        );
        assert_eq!(
            note(&["align", "r", "d", "o"]).as_deref(),
            Some("'align' is now 'search nearest'")
        );
        assert_eq!(
            note(&["search", "bwa", "i", "o", "g"]).as_deref(),
            Some("'search bwa' is now 'search genome'")
        );
        assert_eq!(
            note(&["search", "exact", "i", "d", "o", "--mincount", "3"]).as_deref(),
            Some("'--mincount' is now '--min-count'")
        );
        assert_eq!(
            note(&["discover", "alleles", "i", "d", "o", "-f", "0.2"]).as_deref(),
            Some("'-f' is now '-r' (--min-ratio)")
        );
        assert_eq!(
            note(&["discover", "alleles", "i", "d", "o", "-s", "0.2"]).as_deref(),
            Some("'-s' is no longer a short form; write '--min-coverage'")
        );
        assert_eq!(
            note(&["discover", "dgenes", "i", "d", "o", "--mincount", "3"]).as_deref(),
            Some("'--mincount' is now '--train-min-count'")
        );
        assert_eq!(
            note(&["search", "exact", "i", "d", "o", "-r", "IGHV3-23"]).as_deref(),
            Some("'-r' now stands for '--min-ratio'; it used to stand for what is now '--reference-genes'")
        );
        // A name that was never in use gets no note.
        assert_eq!(note(&["search", "exact", "i", "d", "o", "--nothing"]), None);
    }
}
