//! Command-line interface: argument definitions and dispatch.
//!
//! Each argument struct only translates the command line into the plain
//! parameter struct of the corresponding [`crate::commands`] module.
//! Commands are named after what they do and options after what they
//! set; the same thing has the same name in every command (`--min-count`,
//! `--min-ratio`, `--name-column`, `<READS>`, `<ALLELES>`).

mod analyze;
mod completions;
mod describe;
mod discover;
mod fasta;
mod preprocess;
pub mod presets;
mod search;
mod table;
mod validators;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::builder::styling::{AnsiColor, Effects, Styles};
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
/// The build is the fingerprint of the sources the program was built
/// from (`build.rs`): two programs of one version that were built from
/// different sources show different builds, and the record of a run
/// names the build that wrote it (`io::record`).
const DISPLAYED_VERSION: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (Rust), build ",
    env!("IMMUNEDISCOVER_BUILD")
);

const USUAL_ORDER: &str = "\
The usual order of work:
  1. preprocess demultiplex   split the reads of a plate into donors
  2. search exact             count the known alleles in every donor
  3. discover alleles         find alleles that are not in the database
  4. search genome            check that new alleles lie on the right chromosome
  5. analyze genotype         genotype every donor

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
    /// Compute the result even when it is already there. Without this, a
    /// command that was run before with the same settings on the same
    /// files, and whose result has not changed, computes nothing
    #[arg(
        verbatim_doc_comment,
        long = "again",
        global = true,
        help_heading = GENERAL
    )]
    again: bool,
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
    /// Prepare the reads of a plate (merge read pairs, demultiplex)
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
    /// Analyse the alleles found across donors (chimera, genotype, haplotypes)
    #[command(subcommand, verbatim_doc_comment)]
    Analyze(analyze::AnalyzeCommand),
    /// Work with result tables (select, filter, sort, join, to-fasta, ...)
    #[command(subcommand, verbatim_doc_comment)]
    Table(table::TableCommand),
    /// Work with FASTA files (merge, diff, add-hash)
    #[command(subcommand, verbatim_doc_comment)]
    Fasta(fasta::FastaCommand),
    /// Open the web app on this computer
    ///
    /// Starts a small web server that hands out the page of the web app
    /// and prints its address; open that address in a browser. The page
    /// is the one this program was built with: it has the version of the
    /// program and works without the internet. Analyses run in the
    /// browser, on the computer the browser is on. Ctrl+C stops the
    /// server.
    #[cfg(not(target_family = "wasm"))]
    #[command(verbatim_doc_comment, next_line_help = true, after_help = SERVE_EXAMPLES)]
    Serve(ServeArgs),
    /// Print a script that lets the shell complete commands with Tab
    ///
    /// Once the shell has read the script, the Tab key completes the
    /// commands and options of immunediscover and offers the values of
    /// options that have a fixed set. File names are completed as usual.
    #[command(verbatim_doc_comment, next_line_help = true, after_help = COMPLETIONS_EXAMPLES)]
    Completions(CompletionsArgs),
    /// Print the commands and their options as JSON
    ///
    /// For programs that offer the commands in another form, like the
    /// web app: they read the options from here instead of repeating them.
    #[command(
        verbatim_doc_comment,
        hide = true,
        after_help = "\
Example:
  immunediscover describe > commands.json"
    )]
    Describe,
}

#[cfg(not(target_family = "wasm"))]
const SERVE_EXAMPLES: &str = "\
Examples:
  immunediscover serve
  immunediscover serve --port 9000
  immunediscover serve --workdir analyses

Without --workdir the browser keeps the analyses, those of every address
apart: open the page at the address that is printed, and keep to one
port.

Guide: https://mashu.github.io/immunediscover/web-app/#the-web-app-on-your-own-computer";

/// Options of `serve`.
#[cfg(not(target_family = "wasm"))]
#[derive(Debug, clap::Args)]
pub struct ServeArgs {
    /// The port the page is served on
    #[arg(long = "port", value_name = "PORT", default_value_t = crate::serve::DEFAULT_PORT)]
    port: u16,
    /// The name or address of this computer that the page is served on.
    /// With the default only this computer can open the page
    #[arg(
        verbatim_doc_comment,
        long = "host",
        value_name = "HOST",
        default_value = crate::serve::DEFAULT_HOST
    )]
    host: String,
    /// Keep the analyses in this folder of the computer that serves the
    /// page, instead of in the storage of each browser. Every browser
    /// that opens the page then sees the same analyses, and their files
    /// lie in the folder, a folder per analysis. The folder is made when
    /// it is not there
    #[arg(verbatim_doc_comment, long = "workdir", value_name = "FOLDER")]
    workdir: Option<PathBuf>,
}

impl Command {
    /// Whether the command works on data: such a run is written to the
    /// log and remembered. The script for the shell is read at every
    /// start of a shell, and serving the page computes nothing.
    fn is_a_run(&self) -> bool {
        match self {
            Command::Completions(_) | Command::Describe => false,
            #[cfg(not(target_family = "wasm"))]
            Command::Serve(_) => false,
            _ => true,
        }
    }
}

const COMPLETIONS_EXAMPLES: &str = "\
To switch completion on for good, add one line to the file your shell
reads when it starts:

  bash, in ~/.bashrc:
    eval \"$(immunediscover completions bash)\"

  zsh, in ~/.zshrc:
    eval \"$(immunediscover completions zsh)\"

Guide: https://mashu.github.io/immunediscover/install/#completing-commands-with-the-tab-key";

#[derive(Debug, clap::Args)]
pub struct CompletionsArgs {
    /// The shell to write the script for
    #[arg(value_name = "SHELL", value_enum)]
    shell: completions::Shell,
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
            Command::Completions(args) => {
                // Under the name it was started with, and under both
                // names the installer can give it.
                let started_as = std::env::args()
                    .next()
                    .and_then(|path| {
                        std::path::Path::new(&path)
                            .file_name()
                            .map(|name| name.to_string_lossy().into_owned())
                    })
                    .unwrap_or_default();
                let mut programs = vec!["immunediscover", "immunediscover-rs"];
                if !started_as.is_empty() && !programs.contains(&started_as.as_str()) {
                    programs.push(&started_as);
                }
                print!(
                    "{}",
                    completions::script(args.shell, &Cli::command(), &programs)
                );
                Ok(())
            }
            Command::Describe => {
                println!("{}", describe::describe(&Cli::command(), VERSION));
                Ok(())
            }
            #[cfg(not(target_family = "wasm"))]
            Command::Serve(args) => crate::serve::run(
                &crate::serve::Params {
                    host: args.host,
                    port: args.port,
                    workdir: args.workdir,
                },
                VERSION,
            ),
        }
    }
}

/// Parse the process arguments, run the command and report how it
/// went, on the screen and in the log. Returns the exit status: 0 when
/// the command finished, 1 when it stopped, 2 when the command line was
/// wrong.
pub fn main() -> ExitCode {
    crate::platform::prepare_work_pool();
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
            // clap.
            let _ = error.print();
            return ExitCode::from(error.exit_code().clamp(0, 255) as u8);
        }
    };
    if let Err(error) = cli.start_log(&args) {
        eprintln!("{}", error_line(&failure_report(&error, &args)));
        return ExitCode::FAILURE;
    }
    crate::logging::chart::hide(cli.no_plot);
    if cli.command.is_a_run() {
        let log = match (&cli.log, cli.no_log) {
            (_, true) => None,
            (Some(path), false) => Some(path.clone()),
            (None, false) => Some(std::path::PathBuf::from(DEFAULT_LOG_FILE)),
        };
        crate::io::record::start(VERSION, &args, log.as_deref(), cli.again);
    }
    let started = std::time::Instant::now();
    match cli.run() {
        Err(Error::AlreadyDone(said)) => {
            crate::io::record::abandon();
            crate::info!("{said}");
            run_log::finish(None);
            ExitCode::SUCCESS
        }
        Ok(()) => {
            crate::io::record::finish();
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
            crate::io::record::stopped();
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
        // The completion script is read at every start of a shell: that
        // is no run to keep a record of.
        if self.no_log || !self.command.is_a_run() {
            return Ok(());
        }
        match &self.log {
            Some(path) => {
                // The log is added to the file it names: a file the
                // command reads would get the lines of the log, and so
                // would the result of an earlier run.
                if crate::io::record::given_as(path, args).is_some() {
                    return Err(Error::invalid(format!(
                        "{} (log): this file is also given to the command, and the log of the run would be written into it. Name another file with --log",
                        path.display()
                    )));
                }
                run_log::start(path, VERSION, args).map_err(|error| {
                    Error::invalid(format!(
                        "{} (log): the log cannot be written: {}. Name another file with --log, or use --no-log",
                        path.display(),
                        crate::error::describe_io(&error)
                    ))
                })
            }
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
                "--max-flank-variation",
                "0.2",
                "--min-flank-share",
                "0.1",
                "--flank-max-distance",
                "2",
            ],
            &["discover", "alleles", "--show-presets"],
            &["discover", "dgenes", "i.tsv", "d.fa", "o.tsv.gz"],
            &[
                "preprocess",
                "merge-pairs",
                "r1.fq.gz",
                "r2.fq.gz",
                "m.fastq.gz",
            ],
            &[
                "preprocess",
                "merge-pairs",
                "r1.fq",
                "r2.fq",
                "m.fasta",
                "--max-differences",
                "10",
                "-i",
                "0.8",
                "--discard-staggered",
                "--min-merged-length",
                "300",
            ],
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
            &["analyze", "haplotypes", "i.tsv", "o.tsv"],
            &["analyze", "genotype", "i.tsv", "o.tsv"],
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
            &["table", "exclude", "i.tsv", "o.tsv", "--fasta", "r.fa"],
            &[
                "table",
                "exclude",
                "i.tsv",
                "o.tsv",
                "--excluded",
                "x.tsv",
                "--donors",
                "D1",
                "D2",
                "--alleles",
                "IGHV1-2*02",
            ],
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
            &["preprocess", "merge-pairs", "a", "b", "o", "-i", "90"],
            &[
                "preprocess",
                "demultiplex",
                "r",
                "i",
                "o",
                "--max-expected-errors",
                "-1",
            ],
            &[
                "preprocess",
                "merge-pairs",
                "a",
                "b",
                "o",
                "--min-overlap",
                "0",
            ],
            &[
                "preprocess",
                "merge-pairs",
                "a",
                "b",
                "o",
                "--max-quality",
                "94",
            ],
            &["analyze", "haplotypes", "i", "o", "--min-chromosomes", "0"],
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
        // 29 in the help, and `describe`, which the help does not list.
        assert_eq!(leaves, 29, "commands that do work");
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
}
