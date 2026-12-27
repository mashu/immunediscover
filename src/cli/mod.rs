//! Command-line interface: argument definitions and dispatch.
//!
//! Each argument struct only translates the command line into the plain
//! parameter struct of the corresponding [`crate::commands`] module.
//! Commands are named after what they do and options after what they
//! set. The same thing has the same name in every command (`--min-count`,
//! `--min-ratio`, `--name-column`, `<READS>`, `<ALLELES>`), and a name
//! means one thing and is checked by one rule wherever it stands: the
//! tests of `rules` hold that for the whole tree of commands.

mod analyze;
mod completions;
mod describe;
mod discover;
mod fasta;
mod preprocess;
pub mod presets;
#[cfg(test)]
mod rules;
mod search;
mod table;
pub mod validators;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::builder::styling::{AnsiColor, Effects, Styles};
use clap::{CommandFactory, FromArgMatches, Parser, Subcommand, ValueEnum};

use crate::error::{Error, Result};
use crate::logging::run_log::{self, DEFAULT_LOG_FILE};
use crate::logging::streams::{self, Stream};
use crate::logging::style::{self, paint, Style, When};
use crate::logging::{error_line, program, spoken_duration};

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
    /// command that keeps a record of its runs computes nothing when this
    /// build of the program ran it before with the same settings on the
    /// same files, and its result has not changed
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
  immunediscover serve --work-dir analyses

Without --work-dir the browser keeps the analyses, those of every address
apart: open the page at the address that is printed, and keep to one
port.

Guide: https://mashu.github.io/immunediscover/web-app/#the-web-app-on-your-own-computer";

/// Options of `serve`.
#[cfg(not(target_family = "wasm"))]
#[derive(Debug, clap::Args)]
pub struct ServeArgs {
    /// The port the page is served on
    #[arg(long = "port", value_name = "PORT", default_value_t = crate::serve::DEFAULT_PORT, value_parser = validators::port, allow_negative_numbers = true)]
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
    // A String, as for `discover alleles --work-dir`: the option takes the
    // same values in both commands.
    #[arg(verbatim_doc_comment, long = "work-dir", value_name = "FOLDER")]
    work_dir: Option<String>,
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
                // Under both names the installer can give the program,
                // and under the name it was started with.
                let mut programs = vec![program::USUAL_NAME, program::NAME_BESIDE_ANOTHER];
                if !programs.contains(&program::name()) {
                    programs.push(program::name());
                }
                streams::print(&completions::script(args.shell, &tree(), &programs))
            }
            Command::Describe => {
                streams::print_line(&describe::describe(&tree(), VERSION).to_string())
            }
            #[cfg(not(target_family = "wasm"))]
            Command::Serve(args) => crate::serve::run(
                &crate::serve::Params {
                    host: args.host,
                    port: args.port,
                    work_dir: args.work_dir.map(PathBuf::from),
                },
                VERSION,
            ),
        }
    }
}

/// Parse the process arguments, run the command and report how it
/// went, on the screen and in the log. Returns the exit status: 0 when
/// the command finished (or printed until nobody read it any more), 1
/// when it stopped, 2 when the command line was wrong.
pub fn main() -> ExitCode {
    crate::platform::prepare_work_pool();
    program::started_as(std::env::args_os().next().as_deref());
    let args = arguments();
    let colored = style::set(color_choice(&args));
    let command = tree().styles(help_styles()).color(if colored {
        clap::ColorChoice::Always
    } else {
        clap::ColorChoice::Never
    });
    let cli = match command
        .try_get_matches()
        .and_then(|matches| Cli::from_arg_matches(&matches))
    {
        Ok(cli) => cli,
        // Help, version and mistyped command lines are answered by clap.
        Err(error) => return answer(error, &args),
    };
    let log = match cli.start_log(&args) {
        Ok(log) => log,
        Err(error) => {
            streams::say(&error_line(&failure_report(&error, &args)));
            return ExitCode::FAILURE;
        }
    };
    crate::logging::chart::hide(cli.no_plot);
    if cli.command.is_a_run() {
        crate::io::record::start(VERSION, &args, log.as_deref(), cli.again);
    }
    let started = std::time::Instant::now();
    // The results of a command are put in place when the command has
    // ended well, all of them in one step, and the record of the run is
    // written then (`io::record`).
    match cli.run().and_then(|()| crate::io::record::finish()) {
        Err(Error::AlreadyDone(said)) => {
            crate::io::record::stopped();
            crate::info!("{said}");
            run_log::finish(None);
            ExitCode::SUCCESS
        }
        Err(Error::ReaderGone) => {
            // Nobody reads what the command prints any more: it ends
            // without a word, and has no result to keep a record of.
            crate::io::record::stopped();
            run_log::unread();
            ExitCode::SUCCESS
        }
        Ok(()) => {
            run_log::finish(None);
            let seconds = started.elapsed().as_secs_f64();
            // Quick commands end without a word.
            if seconds >= 1.0 {
                streams::say(&format!(
                    "{} in {}",
                    paint(Style::Good, "Finished"),
                    spoken_duration(seconds)
                ));
            }
            ExitCode::SUCCESS
        }
        Err(error) => {
            // A run that stops removes what it was writing, and nothing
            // else: an earlier result stays as it was, with its record.
            crate::io::record::stopped();
            run_log::finish(Some(&format!("error: {error}")));
            streams::say(&error_line(&failure_report(&error, &args)));
            status_after(&error)
        }
    }
}

impl Cli {
    /// Start the log of the run, unless it was switched off, and say
    /// where it is kept. A log that cannot be kept stops the run only
    /// when its file was named: the log of the folder is a convenience,
    /// and a folder that cannot be written to is no reason to stop.
    ///
    /// The log is added to the file it names. A named file that holds
    /// something else than a log is therefore refused here, before the
    /// command looks at anything; a file the command reads or writes is
    /// refused when the command names it (`io::record`).
    fn start_log(&self, args: &[String]) -> Result<Option<PathBuf>> {
        // The completion script is read at every start of a shell: that
        // is no run to keep a record of.
        if self.no_log || !self.command.is_a_run() {
            return Ok(None);
        }
        let (path, named) = match &self.log {
            Some(path) => (path.clone(), true),
            None => (PathBuf::from(DEFAULT_LOG_FILE), false),
        };
        match run_log::start(&path, VERSION, args, named) {
            Ok(()) => Ok(Some(path)),
            Err(refused) if named => Err(Error::invalid(refused.said_of(&path))),
            Err(_) => Ok(None),
        }
    }
}

/// The commands and their options, as they are told to a person who
/// started the program under `name`: the examples and hints of the help
/// are written with the usual name and get this one.
fn tree_for(name: &str) -> clap::Command {
    fn renamed(command: clap::Command, name: &str) -> clap::Command {
        use clap::builder::StyledStr;
        let told =
            |text: Option<&StyledStr>| text.map(|text| program::renamed(&text.to_string(), name));
        let (about, long_about) = (told(command.get_about()), told(command.get_long_about()));
        let (after, after_long) = (
            told(command.get_after_help()),
            told(command.get_after_long_help()),
        );
        let mut command = command
            .mut_args(|arg| {
                let (help, long_help) = (told(arg.get_help()), told(arg.get_long_help()));
                let arg = match help {
                    Some(help) => arg.help(help),
                    None => arg,
                };
                match long_help {
                    Some(long_help) => arg.long_help(long_help),
                    None => arg,
                }
            })
            .mut_subcommands(|sub| renamed(sub, name));
        if let Some(about) = about {
            command = command.about(about);
        }
        if let Some(long_about) = long_about {
            command = command.long_about(long_about);
        }
        if let Some(after) = after {
            command = command.after_help(after);
        }
        if let Some(after_long) = after_long {
            command = command.after_long_help(after_long);
        }
        command
    }
    if name == program::USUAL_NAME {
        Cli::command()
    } else {
        renamed(Cli::command(), name)
    }
}

/// The commands and their options, told under the name the program was
/// started with.
fn tree() -> clap::Command {
    tree_for(program::name())
}

/// The arguments of the command line as text, for the log, the record
/// of the run and the hints. A file name that is no valid Unicode is
/// written there with the sign for a character that cannot be read; the
/// command itself is given the name as it is.
fn arguments() -> Vec<String> {
    std::env::args_os()
        .skip(1)
        .map(|argument| argument.to_string_lossy().into_owned())
        .collect()
}

/// Answer a command line that is not run, in the words of clap: the
/// help and the version on standard output, what is wrong with the
/// command line on standard error. Each is coloured only where it goes
/// to a terminal. Returns the exit status: 0 for help and version, 2 for
/// a command line that is wrong.
fn answer(mut error: clap::Error, args: &[String]) -> ExitCode {
    use clap::error::{ContextKind, ContextValue};
    // An option of an earlier version is not taken for its new name; the
    // tip names the new one in place of what clap would suggest.
    if let Some(note) = renamed_option(&error) {
        // clap would show the usage with the option it took for a typo.
        error.remove(ContextKind::SuggestedArg);
        error.remove(ContextKind::Usage);
        error.insert(
            ContextKind::Suggested,
            ContextValue::StyledStrs(vec![note.into()]),
        );
    }
    if let Some(tip) = taken_by_an_option(&error, args) {
        let mut tips = match error.remove(ContextKind::Suggested) {
            Some(ContextValue::StyledStrs(tips)) => tips,
            _ => Vec::new(),
        };
        tips.push(tip.into());
        error.insert(ContextKind::Suggested, ContextValue::StyledStrs(tips));
    }
    let rendered = error.render();
    let text = |stream| {
        if style::colored_on(stream) {
            rendered.ansi().to_string()
        } else {
            rendered.to_string()
        }
    };
    if error.use_stderr() {
        streams::say_part(&text(Stream::Messages));
    } else {
        // A reader that has gone has what it wanted of the help.
        let _ = streams::print(&text(Stream::Results));
    }
    ExitCode::from(u8::try_from(error.exit_code()).unwrap_or(2))
}

/// What to say of an option that the command does not know and that is
/// called otherwise since an earlier version (`crate::renamed`).
fn renamed_option(error: &clap::Error) -> Option<String> {
    use clap::error::{ContextKind, ContextValue};
    if error.kind() != clap::error::ErrorKind::UnknownArgument {
        return None;
    }
    match error.get(ContextKind::InvalidArg) {
        Some(ContextValue::String(given)) => crate::renamed::option_note(given),
        _ => None,
    }
}

/// The tip for a command line on which files of the command are missing
/// and an option that takes several values stands: such an option takes
/// every word up to the next option, the files of the command included.
fn taken_by_an_option(error: &clap::Error, args: &[String]) -> Option<String> {
    if error.kind() != clap::error::ErrorKind::MissingRequiredArgument {
        return None;
    }
    let (command, _) = command_named(args);
    let takes_several = |word: &str| {
        let long = word.strip_prefix("--")?.split('=').next()?;
        command
            .get_arguments()
            .find(|arg| arg.get_long() == Some(long))
            .filter(|arg| {
                arg.get_num_args()
                    .is_some_and(|values| values.max_values() > 1)
            })
            .map(|_| format!("--{long}"))
    };
    let (at, option) = args
        .iter()
        .enumerate()
        .rev()
        .find_map(|(at, word)| takes_several(word).map(|option| (at, option)))?;
    let taken: Vec<&str> = args
        .iter()
        .skip(at + 1)
        .map(String::as_str)
        .take_while(|word| !word.starts_with('-'))
        .collect();
    if taken.is_empty() {
        return None;
    }
    Some(format!(
        "'{option}' takes every word that follows it, up to the next option: {}. \
         Give the files of the command before '{option}', or write '--' after its last value",
        taken.join(" ")
    ))
}

/// The exit status of a run that stopped on `error`: 2 when the command
/// line is what has to change, 1 when a file cannot be used or the data
/// does not allow a result.
fn status_after(error: &Error) -> ExitCode {
    if error.is_wrong_command_line() {
        ExitCode::from(2)
    } else {
        ExitCode::FAILURE
    }
}

/// The command the arguments name, and its words ("search exact").
fn command_named(args: &[String]) -> (clap::Command, Vec<String>) {
    let mut command = tree();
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
    let path = std::iter::once(program::name().to_string())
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
                "search",
                "genome",
                "i.tsv",
                "o.tsv",
                "g1.fa",
                "g2.fa",
                "-s",
                "left,seq,right",
                "--chromosome",
                "2",
                "--region",
                "chr2:88500000-90500000",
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
            // The kind of gene in small letters, and no shortest length.
            &[
                "discover",
                "alleles",
                "i.tsv",
                "d.fa",
                "o.tsv",
                "-g",
                "j",
                "--min-length",
                "0",
            ],
            // The column of the donors named as it is by default.
            &[
                "table",
                "to-fasta",
                "i.tsv",
                "o.fa",
                "--donor-column",
                "donor",
                "--description-column",
                "donor",
            ],
            &["table", "filter", "i.tsv", "o.tsv", "-c", "col", "-p", "x"],
            &[
                "table",
                "count",
                "i.tsv",
                "o.tsv",
                "-g",
                "col",
                "--keep-columns",
                "a,b",
                "--count-column",
                "rows",
            ],
            // Several columns that make up the sequence, in the three
            // commands that take them.
            &["table", "to-fasta", "i.tsv", "o.fa", "-s", "left,sequence"],
            &[
                "table",
                "exclude",
                "i.tsv",
                "o.tsv",
                "--fasta",
                "r.fa",
                "-s",
                "left,sequence",
            ],
            &[
                "analyze",
                "chimera",
                "i.tsv",
                "o.tsv",
                "--min-overlap",
                "12",
            ],
            // A pattern may begin with a hyphen; an array index may be
            // left to the program, also as the last word.
            &[
                "preprocess",
                "demultiplex",
                "i.fq",
                "idx.tsv",
                "o.tsv",
                "--donor-pattern",
                "-ctrl$",
                "--forward-array-index",
            ],
            &[
                "preprocess",
                "demultiplex",
                "--more-reads",
                "b.fq",
                "c.fq",
                "--",
                "i.fq",
                "idx.tsv",
                "o.tsv",
            ],
            &["serve", "--port", "0"],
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
            // A sequence is in a table with at least one read.
            &["discover", "alleles", "i", "d", "o", "--min-count", "0"],
            &[
                "discover",
                "alleles",
                "i",
                "d",
                "o",
                "--min-full-count",
                "0",
            ],
            // Numbers that are none.
            &[
                "table",
                "filter",
                "i",
                "o",
                "-c",
                "x",
                "--operator",
                ">",
                "--threshold",
                "inf",
            ],
            &["analyze", "chimera", "i", "o", "--min-overlap", "-1"],
            &["serve", "--port", "65536"],
            // Text that is read by a rule of its command.
            &["search", "exact", "i", "d", "o", "--rss", "banana"],
            &["search", "genome", "i", "o", "g", "--region", "chr2"],
            &["table", "filter", "i", "o", "-c", "x", "-p", "(["],
            // Short letters that stand for another option of the group.
            &["search", "genome", "i", "o", "g", "-c", "14"],
            &["table", "count", "i", "o", "-g", "x", "-c", "rows"],
            &["table", "count", "i", "o", "-g", "x", "-k", "a"],
            &["table", "to-fasta", "i", "o", "-d", "donor"],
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

    /// What a person types follows the name the program was started
    /// with: installed beside another immunediscover it is
    /// immunediscover-rs, and its help must not send its reader to the
    /// other program.
    #[test]
    fn the_help_names_the_program_as_it_was_started() {
        fn texts(command: &clap::Command, out: &mut Vec<String>) {
            let said = [
                command.get_about(),
                command.get_long_about(),
                command.get_after_help(),
                command.get_after_long_help(),
            ];
            out.extend(said.into_iter().flatten().map(|text| text.to_string()));
            for arg in command.get_arguments() {
                out.extend(
                    [arg.get_help(), arg.get_long_help()]
                        .into_iter()
                        .flatten()
                        .map(|text| text.to_string()),
                );
            }
            for sub in command.get_subcommands() {
                texts(sub, out);
            }
        }
        let mut usual = Vec::new();
        texts(&tree_for(program::USUAL_NAME), &mut usual);
        let mut beside = Vec::new();
        texts(&tree_for(program::NAME_BESIDE_ANOTHER), &mut beside);
        assert_eq!(usual.len(), beside.len());
        // The name as a word of a command line is followed by a space
        // (`immunediscover search exact ...`) or closes a `$(...)`.
        let typed = |texts: &[String], name: &str| {
            texts
                .iter()
                .flat_map(|text| text.split(|c: char| c.is_whitespace() || "`'\"$()".contains(c)))
                .filter(|word| *word == name)
                .count()
        };
        let commands = typed(&usual, "immunediscover");
        assert!(commands > 40, "{commands} commands are shown in the help");
        assert_eq!(typed(&beside, "immunediscover-rs"), commands);
        assert_eq!(typed(&beside, "immunediscover"), 0);
        // What is not typed keeps its name: the log, the work folder and
        // the address of the guide.
        for kept in ["immunediscover.log", "mashu.github.io/immunediscover/"] {
            let count = |texts: &[String]| texts.iter().filter(|text| text.contains(kept)).count();
            assert!(count(&usual) > 0, "{kept}");
            assert_eq!(count(&beside), count(&usual), "{kept}");
        }
    }

    /// The words of a command line as the program gets them.
    fn typed(words: &[&str]) -> Vec<String> {
        words.iter().map(|word| word.to_string()).collect()
    }

    /// What clap answers to a command line that it refuses.
    fn refusal(words: &[&str]) -> clap::Error {
        let full = std::iter::once("immunediscover").chain(words.iter().copied());
        Cli::command()
            .try_get_matches_from(full)
            .expect_err("the command line is refused")
    }

    /// An option that takes several values takes the files that follow
    /// it too. The answer then says more than that files are missing.
    #[test]
    fn files_taken_by_an_option_with_several_values_are_pointed_out() {
        let words = [
            "preprocess",
            "demultiplex",
            "--more-reads",
            "second.fastq",
            "plate.fastq",
            "indices.tsv",
            "demux.tsv",
        ];
        let tip = taken_by_an_option(&refusal(&words), &typed(&words));
        assert_eq!(
            tip.as_deref(),
            Some(
                "'--more-reads' takes every word that follows it, up to the next option: \
                 second.fastq plate.fastq indices.tsv demux.tsv. Give the files of the \
                 command before '--more-reads', or write '--' after its last value"
            )
        );
        // Both ways the tip names are taken by the command line.
        for good in [
            &[
                "preprocess",
                "demultiplex",
                "plate.fastq",
                "indices.tsv",
                "demux.tsv",
                "--more-reads",
                "second.fastq",
            ][..],
            &[
                "preprocess",
                "demultiplex",
                "--more-reads",
                "second.fastq",
                "--",
                "plate.fastq",
                "indices.tsv",
                "demux.tsv",
            ][..],
        ] {
            let full = std::iter::once("immunediscover").chain(good.iter().copied());
            Cli::try_parse_from(full).unwrap_or_else(|e| panic!("{good:?}: {e}"));
        }

        let words = [
            "table", "exclude", "t.tsv", "--donors", "D1", "D2", "kept.tsv",
        ];
        let tip = taken_by_an_option(&refusal(&words), &typed(&words)).unwrap_or_default();
        assert!(
            tip.starts_with("'--donors' takes every word that follows it, up to the next option: D1 D2 kept.tsv."),
            "{tip}"
        );

        // Files that are simply missing get no such tip, and neither does
        // another mistake.
        let words = ["search", "exact", "reads.tsv"];
        assert_eq!(taken_by_an_option(&refusal(&words), &typed(&words)), None);
        let words = ["table", "exclude", "--donors", "D1", "--fasta"];
        assert_eq!(taken_by_an_option(&refusal(&words), &typed(&words)), None);
    }
}
