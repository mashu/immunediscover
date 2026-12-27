//! The rules that every option of every command keeps. They are held
//! here over the whole tree of commands, so that a new option cannot
//! drift from them:
//!
//! - an option name means one thing and is checked by one rule, in
//!   whatever command it stands;
//! - inside a group of commands a short letter stands for one option;
//! - a number is read by the validators of this program, a pattern is
//!   checked before a file is opened;
//! - a value name stands for one kind of file: one that is read or one
//!   that is written, and `<READS>` for the table of reads.

use std::any::TypeId;
use std::collections::BTreeMap;

use clap::{Arg, ArgAction, Command, CommandFactory};

use super::Cli;

/// A command that does work, with the words that lead to it.
struct Leaf {
    words: Vec<String>,
    command: Command,
}

impl Leaf {
    fn name(&self) -> String {
        self.words.join(" ")
    }

    /// Its arguments, without the help that clap adds.
    fn arguments(&self) -> impl Iterator<Item = &Arg> {
        self.command
            .get_arguments()
            .filter(|arg| !matches!(arg.get_id().as_str(), "help" | "version"))
    }
}

/// Every command that does work. The tree is built first: every command
/// then knows the options that all commands share, and every option how
/// many values it takes.
fn leaves() -> Vec<Leaf> {
    fn walk(command: &Command, words: &mut Vec<String>, leaves: &mut Vec<Leaf>) {
        let subcommands: Vec<&Command> = command
            .get_subcommands()
            .filter(|sub| sub.get_name() != "help")
            .collect();
        if subcommands.is_empty() {
            leaves.push(Leaf {
                words: words.clone(),
                command: command.clone(),
            });
        }
        for sub in subcommands {
            words.push(sub.get_name().to_string());
            walk(sub, words, leaves);
            words.pop();
        }
    }
    let mut tree = Cli::command();
    tree.build();
    let mut leaves = Vec::new();
    walk(&tree, &mut Vec::new(), &mut leaves);
    assert!(leaves.len() >= 29, "{} commands were found", leaves.len());
    leaves
}

fn value_names(arg: &Arg) -> Vec<String> {
    arg.get_value_names()
        .unwrap_or_default()
        .iter()
        .map(|name| name.to_string())
        .collect()
}

/// The help of an argument as one line.
fn help(arg: &Arg) -> String {
    let text = arg.get_help().map(|help| help.to_string());
    text.unwrap_or_default()
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
}

/// What the argument makes of a value that is given to it: `Ok` when it
/// is taken, and else what the command line answers. The value is tried
/// on an option that has nothing but the check of `arg`, so that two
/// arguments with one check give the same answer to the letter.
fn verdict(arg: &Arg, value: &str) -> Result<(), String> {
    let alone = Arg::new("value")
        .long("value")
        .action(ArgAction::Set)
        .value_parser(arg.get_value_parser().clone());
    Command::new("probe")
        .no_binary_name(true)
        .arg(alone)
        .try_get_matches_from([format!("--value={value}")])
        .map(|_| ())
        .map_err(|error| error.render().to_string())
}

/// Values of every shape an option of this program is given: numbers
/// inside and outside the ranges, what is no number, names, lists, a
/// pattern that is none, a region.
const PROBES: &[&str] = &[
    "",
    "0",
    "1",
    "-1",
    "2",
    "0.5",
    "1.5",
    "93",
    "94",
    "65536",
    "99999999999999999999",
    "NaN",
    "inf",
    "1e400",
    "10%",
    "x",
    "V",
    "v",
    "a,b",
    "([",
    "heptamer",
    "heptamer,banana",
    "auto",
    "ACGT",
    "chr2:1-10",
    "chr2",
    "table",
    "builtin",
    ">=",
];

/// What an option is like for the person who types it: its letter, the
/// name and number of its values, and what it takes and refuses.
#[derive(PartialEq)]
struct Rule {
    short: Option<char>,
    value_names: Vec<String>,
    /// The fewest and the most values one use of the option takes.
    values: Option<(usize, usize)>,
    /// Whether it may stand several times on a command line.
    repeated: bool,
    hyphen_values: bool,
    negative_numbers: bool,
    choices: Vec<String>,
    verdicts: Vec<Result<(), String>>,
}

impl Rule {
    fn of(arg: &Arg) -> Self {
        Rule {
            short: arg.get_short(),
            value_names: value_names(arg),
            values: arg
                .get_num_args()
                .map(|values| (values.min_values(), values.max_values())),
            repeated: matches!(arg.get_action(), ArgAction::Append | ArgAction::Count),
            hyphen_values: arg.is_allow_hyphen_values_set(),
            negative_numbers: arg.is_allow_negative_numbers_set(),
            choices: arg
                .get_possible_values()
                .iter()
                .map(|value| value.get_name().to_string())
                .collect(),
            verdicts: if arg.get_action().takes_values() {
                PROBES.iter().map(|value| verdict(arg, value)).collect()
            } else {
                Vec::new()
            },
        }
    }

    /// In what this rule is another one than `other`, in words.
    fn differences(&self, other: &Rule) -> Vec<String> {
        let mut found = Vec::new();
        let mut compare = |what: &str, here: String, there: String| {
            if here != there {
                found.push(format!("{what}: {here} / {there}"));
            }
        };
        let said = |verdict: &Result<(), String>| match verdict {
            Ok(()) => "taken".to_string(),
            Err(answer) => answer.lines().next().unwrap_or_default().to_string(),
        };
        compare(
            "the short letter",
            format!("{:?}", self.short),
            format!("{:?}", other.short),
        );
        compare(
            "the name of the value",
            self.value_names.join(" "),
            other.value_names.join(" "),
        );
        compare(
            "the fewest and most values",
            format!("{:?}", self.values),
            format!("{:?}", other.values),
        );
        compare(
            "given several times",
            self.repeated.to_string(),
            other.repeated.to_string(),
        );
        compare(
            "a value that starts with a hyphen",
            self.hyphen_values.to_string(),
            other.hyphen_values.to_string(),
        );
        compare(
            "a number below zero",
            self.negative_numbers.to_string(),
            other.negative_numbers.to_string(),
        );
        compare(
            "the values to choose from",
            self.choices.join(" "),
            other.choices.join(" "),
        );
        for (value, (here, there)) in PROBES.iter().zip(self.verdicts.iter().zip(&other.verdicts)) {
            compare(&format!("the value '{value}'"), said(here), said(there));
        }
        found
    }
}

#[test]
fn an_option_name_means_one_thing_in_every_command() {
    // The rule of every name, with the first command that has it.
    let mut known: BTreeMap<String, (Rule, String)> = BTreeMap::new();
    let mut shared = 0;
    for leaf in leaves() {
        for arg in leaf.arguments() {
            let Some(long) = arg.get_long() else { continue };
            assert!(
                long.chars().all(|c| c.is_ascii_lowercase() || c == '-'),
                "'{}': --{long} is not written in lower case with hyphens",
                leaf.name()
            );
            let rule = Rule::of(arg);
            match known.get(long) {
                None => {
                    known.insert(long.to_string(), (rule, leaf.name()));
                }
                Some((first, there)) => {
                    assert!(
                        &rule == first,
                        "--{long} is one thing in '{}' and another in '{there}':\n  {}",
                        leaf.name(),
                        rule.differences(first).join("\n  ")
                    );
                    // The options of every command are one definition.
                    if !arg.is_global_set() {
                        shared += 1;
                    }
                }
            }
        }
    }
    // The names that several commands have are what this is about:
    // --min-count and --min-ratio in five commands each,
    // --sequence-column in three, --pattern in two, and so on.
    assert!(shared >= 40, "{shared} options share their name");
}

#[test]
fn inside_a_group_a_short_letter_stands_for_one_option() {
    // The column and the columns a table command works on are one thing.
    let meant = |long: &str| match long {
        "columns" => "column".to_string(),
        other => other.to_string(),
    };
    let mut known: BTreeMap<(String, char), (String, String)> = BTreeMap::new();
    for leaf in leaves() {
        let group = leaf.words.first().cloned().unwrap_or_default();
        for arg in leaf.arguments() {
            let (Some(short), Some(long)) = (arg.get_short(), arg.get_long()) else {
                continue;
            };
            let (first, there) = known
                .entry((group.clone(), short))
                .or_insert_with(|| (meant(long), leaf.name()));
            assert_eq!(
                &meant(long),
                first,
                "-{short} is --{long} in '{}' and --{first} in '{there}'",
                leaf.name()
            );
        }
    }
    // The letters that the commands of a group share.
    for shared in [("search", 'c'), ("table", 'c'), ("table", 'p')] {
        assert!(
            known.contains_key(&(shared.0.to_string(), shared.1)),
            "{shared:?}"
        );
    }
}

/// Whether the argument is read as a number.
fn is_a_number(arg: &Arg) -> bool {
    let read_as = arg.get_value_parser().type_id();
    [
        TypeId::of::<f64>(),
        TypeId::of::<f32>(),
        TypeId::of::<i64>(),
        TypeId::of::<i32>(),
        TypeId::of::<i16>(),
        TypeId::of::<i8>(),
        TypeId::of::<isize>(),
        TypeId::of::<u64>(),
        TypeId::of::<u32>(),
        TypeId::of::<u16>(),
        TypeId::of::<u8>(),
        TypeId::of::<usize>(),
    ]
    .iter()
    .any(|number| read_as == *number)
}

#[test]
fn every_number_is_read_by_the_validators_of_this_program() {
    // What the validators say of a value that is no number at all.
    let in_our_words = [
        "this is not a number",
        "this is not a whole number",
        "a quality is a whole number between 0 and 93",
        "a port is a whole number between 0 and 65535",
    ];
    let mut numbers = 0;
    for leaf in leaves() {
        for arg in leaf.arguments().filter(|arg| is_a_number(arg)) {
            let named = format!("'{}': {}", leaf.name(), arg.get_id());
            for no_number in ["NaN", "inf", "-inf", "1e400", "x", ""] {
                assert!(
                    verdict(arg, no_number).is_err(),
                    "{named} takes '{no_number}' for a number"
                );
            }
            let said = verdict(arg, "x").unwrap_err();
            assert!(
                in_our_words.iter().any(|words| said.contains(words)),
                "{named} is not checked by a validator of this program:\n{said}"
            );
            // A number below zero reaches the validator, which says what
            // is allowed, instead of being taken for an option.
            assert!(
                arg.is_allow_negative_numbers_set(),
                "{named}: -1 would be taken for an option"
            );
            numbers += 1;
        }
    }
    // Thresholds, lengths, shares, qualities, scores and a port.
    assert!(numbers >= 70, "{numbers} options are numbers");
}

#[test]
fn every_pattern_is_checked_before_a_file_is_opened() {
    let mut patterns = 0;
    for leaf in leaves() {
        for arg in leaf
            .arguments()
            .filter(|arg| value_names(arg) == ["PATTERN"])
        {
            let named = format!("'{}': {}", leaf.name(), arg.get_id());
            assert_eq!(verdict(arg, r"^IGHV1-69\*"), Ok(()), "{named}");
            let said = verdict(arg, "([").expect_err(&named);
            assert!(
                said.contains("'([' is not a valid pattern (regular expression)"),
                "{named}:\n{said}"
            );
            // A pattern may start with a hyphen.
            assert!(arg.is_allow_hyphen_values_set(), "{named}");
            patterns += 1;
        }
    }
    // --donor-pattern, --header-pattern, --pattern twice, --name-pattern,
    // --strip-pattern twice, --description-pattern.
    assert_eq!(patterns, 8);
}

#[test]
fn an_option_that_is_given_has_a_value() {
    for leaf in leaves() {
        for arg in leaf
            .arguments()
            .filter(|arg| !arg.is_positional() && arg.get_action().takes_values())
        {
            let Some(values) = arg.get_num_args() else {
                continue;
            };
            // Alone an option says something only where it takes at most
            // one value and has a meaning without it
            // (`--forward-array-index` alone is `auto`).
            assert!(
                values.min_values() >= 1 || values.max_values() == 1,
                "'{}': --{} can be given without a value, and takes several",
                leaf.name(),
                arg.get_long().unwrap_or_default()
            );
        }
    }
}

#[test]
fn a_value_name_stands_for_one_kind_of_file() {
    // The help of a file that is written starts in one of two ways.
    let is_written = |arg: &Arg| {
        let help = help(arg);
        help.starts_with("Where to write") || help.starts_with("Also write")
    };
    let (mut written, mut reads) = (0, 0);
    for leaf in leaves() {
        for arg in leaf
            .arguments()
            .filter(|arg| arg.get_action().takes_values())
        {
            let named = format!("'{}': {}", leaf.name(), arg.get_id());
            let names = value_names(arg);
            let name = names.first().map(String::as_str).unwrap_or_default();
            // What a command writes is its <OUTPUT> (and the <SUMMARY> of
            // `search heptamer`), or a further <FILE> that an option
            // names. Every other name stands for something that is read.
            if is_written(arg) {
                assert!(
                    ["OUTPUT", "SUMMARY", "FILE"].contains(&name),
                    "{named} is written, but is called <{name}>"
                );
                written += 1;
            }
            if ["OUTPUT", "SUMMARY"].contains(&name) {
                assert!(is_written(arg), "{named} is called <{name}>: {}", help(arg));
            }
            // <READS> is the table of reads that `preprocess demultiplex`
            // writes, wherever it stands.
            if name == "READS" {
                assert!(
                    help(arg).contains("the table written by `preprocess demultiplex`"),
                    "{named} is called <READS>: {}",
                    help(arg)
                );
                reads += 1;
            }
        }
    }
    assert!(written >= 30, "{written} files are written");
    assert_eq!(reads, 5, "commands that read the table of reads");
}
