//! The log of what was run, the colours on the terminal, the name the
//! program was started under, and what happens when nobody reads what
//! it prints.

use std::path::Path;
use std::process::{Command, Output, Stdio};

fn folder() -> tempfile::TempDir {
    let dir = tempfile::tempdir().expect("a temporary folder");
    std::fs::write(dir.path().join("t.tsv"), "a\tb\n3\tx\n1\ty\n").expect("a table");
    dir
}

fn run(dir: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .env_remove("NO_COLOR")
        .output()
        .expect("the program starts")
}

fn log(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap_or_default()
}

/// The lines of a log without time and process number.
fn marks(log: &str) -> Vec<String> {
    log.lines()
        .map(|line| {
            let (_, rest) = line.split_once("] ").expect("time and process number");
            rest.to_string()
        })
        .collect()
}

#[test]
fn a_run_is_logged_with_its_command_messages_and_end() {
    let dir = folder();
    let output = run(
        dir.path(),
        &["table", "sort", "t.tsv", "sorted.tsv", "-c", "a"],
    );
    assert!(output.status.success());
    let text = log(dir.path(), "immunediscover.log");
    let lines = marks(&text);
    assert_eq!(
        lines[0],
        "$ immunediscover table sort t.tsv sorted.tsv -c a"
    );
    assert!(lines[1].starts_with(&format!("  version {}, in ", env!("CARGO_PKG_VERSION"))));
    assert!(lines[1].ends_with(
        dir.path()
            .canonicalize()
            .unwrap()
            .file_name()
            .unwrap()
            .to_str()
            .unwrap()
    ));
    assert!(lines.contains(&"  Loading input file: t.tsv".to_string()));
    assert!(lines.last().unwrap().starts_with("= finished in "));
    // Every line starts with the time and the process number.
    for line in text.lines() {
        let (time, rest) = line.split_at(19);
        assert!(
            chrono::NaiveDateTime::parse_from_str(time, "%Y-%m-%d %H:%M:%S").is_ok(),
            "{line}"
        );
        assert!(rest.starts_with(" ["), "{line}");
    }

    // A second run is added below the first.
    run(
        dir.path(),
        &["table", "select", "t.tsv", "one.tsv", "-c", "b"],
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    let commands: Vec<&String> = lines.iter().filter(|line| line.starts_with("$ ")).collect();
    assert_eq!(commands.len(), 2);
    assert_eq!(
        commands[1],
        "$ immunediscover table select t.tsv one.tsv -c b"
    );
}

#[test]
fn the_logged_command_can_be_pasted_into_a_shell() {
    let dir = folder();
    run(
        dir.path(),
        &[
            "table",
            "filter",
            "t.tsv",
            "big.tsv",
            "-c",
            "a",
            "--operator",
            ">=",
            "--threshold",
            "2",
        ],
    );
    run(dir.path(), &["table", "collect", "t*.tsv", "all.tsv"]);
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines.contains(
        &"$ immunediscover table filter t.tsv big.tsv -c a --operator '>=' --threshold 2"
            .to_string()
    ));
    assert!(lines.contains(&"$ immunediscover table collect 't*.tsv' all.tsv".to_string()));
}

#[test]
fn a_failed_run_is_logged_with_its_error() {
    let dir = folder();
    let output = run(
        dir.path(),
        &["table", "select", "t.tsv", "o.tsv", "-c", "zz"],
    );
    assert_eq!(output.status.code(), Some(1));
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines
        .iter()
        .any(|line| line.starts_with("E error: t.tsv: there is no column 'zz'")));
    assert!(lines.last().unwrap().starts_with("= failed after "));

    // A warning is marked.
    std::fs::write(dir.path().join("uneven.tsv"), "a\tb\n1\n").unwrap();
    run(
        dir.path(),
        &["table", "select", "uneven.tsv", "o.tsv", "-c", "a"],
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert!(lines
        .iter()
        .any(|line| line.starts_with("! uneven.tsv: 1 row has not as many fields")));
}

#[test]
fn the_log_can_be_moved_or_switched_off() {
    let dir = folder();
    let sort = ["table", "sort", "t.tsv", "s.tsv", "-c", "a"];
    let with = |extra: &[&'static str]| -> Vec<&'static str> {
        sort.iter().copied().chain(extra.iter().copied()).collect()
    };

    assert!(run(dir.path(), &with(&["--no-log"])).status.success());
    assert!(!dir.path().join("immunediscover.log").exists());

    assert!(run(dir.path(), &with(&["--log", "mine.log"]))
        .status
        .success());
    assert!(!dir.path().join("immunediscover.log").exists());
    assert!(marks(&log(dir.path(), "mine.log"))[0].starts_with("$ immunediscover table sort"));

    // Before the command, too.
    let before = [
        "--log",
        "first.log",
        "table",
        "sort",
        "t.tsv",
        "s.tsv",
        "-c",
        "a",
    ];
    assert!(run(dir.path(), &before).status.success());
    assert!(dir.path().join("first.log").exists());

    // A named log that cannot be written stops the run before any work.
    let refused = run(dir.path(), &with(&["--log", "nowhere/mine.log"]));
    assert_eq!(refused.status.code(), Some(1));
    let said = String::from_utf8_lossy(&refused.stderr);
    assert!(said.starts_with("error: nowhere/mine.log (log): the log cannot be written"));
    assert!(said.contains("use --no-log"));

    // Asking for help or mistyping a command is no run.
    run(dir.path(), &["table", "sort", "--help"]);
    run(dir.path(), &["table", "sort", "t.tsv"]);
    assert!(!dir.path().join("immunediscover.log").exists());
}

#[test]
fn colour_is_used_only_when_asked_for_or_on_a_terminal() {
    let dir = folder();
    let escape = '\u{1b}';
    let failing = ["table", "select", "t.tsv", "o.tsv", "-c", "zz"];

    // The output of a test is no terminal: no colour.
    let plain = run(dir.path(), &failing);
    let said = String::from_utf8_lossy(&plain.stderr);
    assert!(said.contains("error: t.tsv"));
    assert!(!said.contains(escape));

    let colored: Vec<&str> = failing
        .iter()
        .copied()
        .chain(["--color", "always"])
        .collect();
    let output = run(dir.path(), &colored);
    let said = String::from_utf8_lossy(&output.stderr);
    assert!(said.contains("\u{1b}[1;31merror:\u{1b}[0m t.tsv"), "{said}");

    std::fs::write(dir.path().join("uneven.tsv"), "a\tb\n1\n").unwrap();
    let output = run(
        dir.path(),
        &[
            "table",
            "select",
            "uneven.tsv",
            "o.tsv",
            "-c",
            "a",
            "--color=always",
        ],
    );
    let said = String::from_utf8_lossy(&output.stderr);
    assert!(
        said.contains("\u{1b}[1;33mwarning:\u{1b}[0m uneven.tsv"),
        "{said}"
    );

    // The help and the answer to a mistyped command follow the choice.
    let help = run(
        dir.path(),
        &["--color", "always", "table", "sort", "--help"],
    );
    assert!(String::from_utf8_lossy(&help.stdout).contains(escape));
    let help = run(dir.path(), &["table", "sort", "--help"]);
    assert!(!String::from_utf8_lossy(&help.stdout).contains(escape));
    let mistyped = run(
        dir.path(),
        &["table", "sort", "--colour", "--color", "always"],
    );
    assert!(String::from_utf8_lossy(&mistyped.stderr).contains(escape));

    // The log never has colour.
    assert!(!log(dir.path(), "immunediscover.log").contains(escape));
    assert!(log(dir.path(), "immunediscover.log").contains("E error: t.tsv"));
}

/// The help printed into a file is plain while a terminal shows the
/// messages, and the other way round: each of the two standard streams
/// is coloured by where it goes itself. (`--help > help.txt` from a
/// terminal wrote colour codes into the file.)
#[cfg(unix)]
#[test]
fn each_stream_is_coloured_by_where_it_goes_itself() {
    let dir = folder();
    let escape = '\u{1b}';
    let program = env!("CARGO_BIN_EXE_immunediscover");
    // What the terminal shows of a command line run by a shell on it.
    let Some(on_a_terminal) = terminal() else {
        eprintln!(
            "no pseudo-terminal can be made here (the program `script` is missing): not tested"
        );
        return;
    };
    let shown = |command: &str| on_a_terminal(dir.path(), &format!("'{program}' {command}"));

    // The help goes to standard output.
    let screen = shown("table sort --help > help.txt");
    assert!(!log(dir.path(), "help.txt").contains(escape));
    assert!(log(dir.path(), "help.txt").contains("Usage: immunediscover table sort"));
    assert_eq!(screen.trim(), "", "nothing is left for the terminal");
    let screen = shown("table sort --help 2> messages.txt");
    assert!(screen.contains("\u{1b}[1m\u{1b}[33mUsage:"), "{screen:?}");
    assert_eq!(log(dir.path(), "messages.txt"), "");

    // An error goes to standard error.
    let failing = "--no-log table select t.tsv o.tsv -c zz";
    let screen = shown(&format!("{failing} > results.txt"));
    assert!(
        screen.contains("\u{1b}[1;31merror:\u{1b}[0m t.tsv"),
        "{screen:?}"
    );
    shown(&format!("{failing} 2> messages.txt"));
    let said = log(dir.path(), "messages.txt");
    assert!(
        said.contains("error: t.tsv: there is no column 'zz'"),
        "{said}"
    );
    assert!(!said.contains(escape), "{said:?}");

    // The answer to a mistyped command line as well.
    let screen = shown("table sort --colunms a > results.txt");
    assert!(screen.contains("\u{1b}[1m\u{1b}[31merror:"), "{screen:?}");
    shown("table sort --colunms a 2> messages.txt");
    let said = log(dir.path(), "messages.txt");
    assert!(
        said.contains("error: unexpected argument '--colunms'"),
        "{said}"
    );
    assert!(!said.contains(escape), "{said:?}");
}

/// A function that runs a command line in a shell whose standard streams
/// are a terminal, and returns what the terminal showed. The terminal is
/// made by the program `script`; `None` where there is none.
#[cfg(unix)]
fn terminal() -> Option<impl Fn(&Path, &str) -> String> {
    let on_a_terminal = |dir: &Path, command: &str| {
        let mut script = Command::new("script");
        // The same program takes its arguments in two orders.
        if cfg!(target_os = "linux") {
            script.args(["-q", "-e", "-c", command, "/dev/null"]);
        } else {
            script.args(["-q", "/dev/null", "sh", "-c", command]);
        }
        script
            .current_dir(dir)
            .env_remove("NO_COLOR")
            .env("TERM", "xterm")
            .stdin(Stdio::null())
            .output()
            .map(|output| String::from_utf8_lossy(&output.stdout).into_owned())
    };
    // A terminal shows what is written to it.
    let shown = on_a_terminal(Path::new("."), "echo shown").ok()?;
    shown
        .contains("shown")
        .then_some(move |dir: &Path, command: &str| {
            on_a_terminal(dir, command).expect("the terminal was there a moment ago")
        })
}

/// Installed under another name, as the installer does beside another
/// program called immunediscover, the program names itself by that name
/// wherever it says what to type: in the help, in the hint under an
/// error, in a message that names a command, and in the line of the log
/// that can be pasted into a shell.
#[test]
fn what_to_type_follows_the_name_the_program_was_started_as() {
    let dir = folder();
    let renamed = dir
        .path()
        .join(format!("immunediscover-rs{}", std::env::consts::EXE_SUFFIX));
    std::fs::copy(env!("CARGO_BIN_EXE_immunediscover"), &renamed).expect("the program is copied");
    let run = |arguments: &[&str]| {
        Command::new(&renamed)
            .args(arguments)
            .current_dir(dir.path())
            .output()
            .expect("the program starts")
    };

    let help = run(&["table", "sort", "--help"]);
    let help = String::from_utf8_lossy(&help.stdout);
    assert!(
        help.contains("Usage: immunediscover-rs table sort [OPTIONS]"),
        "{help}"
    );
    // The example under the help is a line to type.
    assert!(help.contains("\n  immunediscover-rs table sort "), "{help}");
    assert!(!help.contains("immunediscover table"), "{help}");

    let failed = run(&["table", "select", "t.tsv", "o.tsv", "-c", "zz"]);
    assert_eq!(failed.status.code(), Some(1));
    let said = String::from_utf8_lossy(&failed.stderr);
    assert!(
        said.ends_with("For more information, try 'immunediscover-rs table select --help'.\n"),
        "{said}"
    );
    // The log keeps its name, and its first line is the command as typed.
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert_eq!(
        lines[0],
        "$ immunediscover-rs table select t.tsv o.tsv -c zz"
    );

    // A message that names the command which writes a file.
    let failed = run(&["--no-log", "search", "exact", "t.tsv", "t.tsv", "out.tsv"]);
    let said = String::from_utf8_lossy(&failed.stderr);
    assert!(
        said.contains("the file written by `immunediscover-rs preprocess demultiplex`"),
        "{said}"
    );
    assert!(
        said.contains("\n  immunediscover-rs search exact [OPTIONS] <READS> <ALLELES> <OUTPUT>\n"),
        "{said}"
    );
    assert!(!said.contains("immunediscover "), "{said}");

    // What the program is called does not change what it is.
    let version = run(&["--version"]);
    assert_eq!(
        String::from_utf8_lossy(&version.stdout),
        format!("immunediscover {} (Rust)\n", env!("CARGO_PKG_VERSION"))
    );
    // The Tab key completes both names.
    let completions = run(&["completions", "bash"]);
    assert!(String::from_utf8_lossy(&completions.stdout)
        .contains("complete -o default -F _immunediscover immunediscover immunediscover-rs\n"));
}

/// A pipe whose reader has gone: what `immunediscover ... | head -1`
/// leaves the program with once `head` has read its line.
#[cfg(unix)]
fn unread_pipe() -> Stdio {
    let mut reader = Command::new("true")
        .stdin(Stdio::piped())
        .spawn()
        .expect("the program `true` runs");
    let pipe = reader.stdin.take().expect("the pipe");
    reader.wait().expect("the reader ends");
    Stdio::from(pipe)
}

/// A command that prints its result ends quietly when nobody reads the
/// result any more: that is no failure, and no fault of the program.
/// (The program stopped with a panic and the status 101.)
#[cfg(unix)]
#[test]
fn a_command_that_prints_ends_quietly_when_its_reader_has_gone() {
    let dir = folder();
    std::fs::write(
        dir.path().join("a.fasta"),
        ">IGHV1-1*01\nACGTACGT\n>IGHV1-2*01\nACGTAAAA\n",
    )
    .unwrap();
    let commands: [&[&str]; 8] = [
        &["--help"],
        &["--version"],
        &["table", "sort", "--help"],
        &["completions", "bash"],
        &["describe"],
        &["discover", "alleles", "--show-presets"],
        &["fasta", "add-hash", "a.fasta"],
        &["fasta", "diff", "a.fasta", "a.fasta"],
    ];
    for command in commands {
        let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(command)
            .current_dir(dir.path())
            .stdout(unread_pipe())
            .stderr(Stdio::piped())
            .output()
            .expect("the program starts");
        let said = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{command:?}: {said}");
        assert!(
            !said.contains("panicked") && !said.contains("error"),
            "{command:?}: {said}"
        );
    }
    // The log says how the runs ended, those of the two FASTA commands
    // among them.
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    for command in ["fasta add-hash a.fasta", "fasta diff a.fasta a.fasta"] {
        assert!(
            lines.contains(&format!("$ immunediscover {command}")),
            "{lines:?}"
        );
    }
    let runs = lines.iter().filter(|line| line.starts_with("$ ")).count();
    let ends: Vec<&String> = lines.iter().filter(|line| line.starts_with("= ")).collect();
    assert_eq!(ends.len(), runs, "{lines:?}");
    for end in ends {
        assert!(end.starts_with("= stopped printing after "), "{end}");
        assert!(end.ends_with(": the output was read no further"), "{end}");
    }
}

/// A command that writes files finishes them when nobody reads its
/// messages any more; the log has every message. (A run piped into
/// `head -1` stopped half way and wrote no result.)
#[cfg(unix)]
#[test]
fn a_run_writes_its_result_when_nobody_reads_its_messages() {
    let dir = folder();
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["table", "sort", "t.tsv", "sorted.tsv", "-c", "a"])
        .current_dir(dir.path())
        .stdout(Stdio::piped())
        .stderr(unread_pipe())
        .output()
        .expect("the program starts");
    assert_eq!(output.status.code(), Some(0));
    // The rows of t.tsv by the number in column a: 1 before 3.
    let sorted = Command::new("gzip")
        .args(["-dc", "sorted.tsv.gz"])
        .current_dir(dir.path())
        .output()
        .expect("gzip runs");
    assert_eq!(
        String::from_utf8_lossy(&sorted.stdout),
        "a\tb\n1\ty\n3\tx\n"
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert_eq!(
        lines[0],
        "$ immunediscover table sort t.tsv sorted.tsv -c a"
    );
    assert!(
        lines.contains(&"  Loading input file: t.tsv".to_string()),
        "{lines:?}"
    );
    assert!(
        lines.last().unwrap().starts_with("= finished in "),
        "{lines:?}"
    );
}

/// A file may have a name that is no text (bytes that are not Unicode).
/// The command reads it under that name; the log and the messages write
/// the sign for a character that cannot be read in its place. A value
/// that must be text, such as the name of a column, is refused by the
/// command line. (Such a name stopped the program with a panic.)
#[cfg(target_os = "linux")]
#[test]
fn a_file_name_that_is_no_text_is_a_name_like_any_other() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;

    let dir = folder();
    let name = OsStr::from_bytes(b"t\xff.tsv");
    std::fs::copy(dir.path().join("t.tsv"), dir.path().join(name)).expect("the table is copied");
    let run = |arguments: &[&OsStr]| {
        Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(arguments)
            .current_dir(dir.path())
            .output()
            .expect("the program starts")
    };
    let word = OsStr::new;

    let output = run(&[
        word("table"),
        word("sort"),
        name,
        word("sorted.tsv"),
        word("-c"),
        word("a"),
    ]);
    let said = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{said}");
    assert!(said.contains("Loading input file: t\u{fffd}.tsv"), "{said}");
    let sorted = Command::new("gzip")
        .args(["-dc", "sorted.tsv.gz"])
        .current_dir(dir.path())
        .output()
        .expect("gzip runs");
    assert_eq!(
        String::from_utf8_lossy(&sorted.stdout),
        "a\tb\n1\ty\n3\tx\n"
    );
    let lines = marks(&log(dir.path(), "immunediscover.log"));
    assert_eq!(
        lines[0],
        "$ immunediscover table sort 't\u{fffd}.tsv' sorted.tsv -c a"
    );

    // The name of a column is text.
    let output = run(&[
        word("table"),
        word("select"),
        word("t.tsv"),
        word("o.tsv"),
        word("-c"),
        OsStr::from_bytes(b"a\xff"),
    ]);
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr)
        .starts_with("error: invalid UTF-8 was detected in one or more arguments"));
}
