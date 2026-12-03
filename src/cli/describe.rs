//! The commands and their options as data.
//!
//! `immunediscover describe` prints the command tree as JSON: every
//! command with its explanation, and every argument with its names, its
//! help, its default, the values it accepts and the heading it stands
//! under in the help. Programs that offer the commands in another form,
//! like the web app with its forms, read it instead of repeating the
//! options, so they never lag behind the command line.

use serde_json::{json, Value};

/// The command tree of `command` as JSON.
pub fn describe(command: &clap::Command, version: &str) -> Value {
    // Built, every command knows the options all commands share.
    let mut command = command.clone();
    command.build();
    let command = &command;
    let mut commands = Vec::new();
    collect(command, &mut Vec::new(), &mut commands);
    json!({
        "program": command.get_name(),
        "version": version,
        "about": text(command.get_about()),
        "commands": commands,
    })
}

fn text(styled: Option<&clap::builder::StyledStr>) -> Value {
    styled.map_or(Value::Null, |styled| Value::String(styled.to_string()))
}

/// Add `command` and the commands below it; `path` are the words that
/// lead to it.
fn collect(command: &clap::Command, path: &mut Vec<String>, out: &mut Vec<Value>) {
    let subcommands: Vec<&clap::Command> = command
        .get_subcommands()
        .filter(|sub| !sub.is_hide_set() && sub.get_name() != "help")
        .collect();
    if !path.is_empty() {
        let arguments: Vec<Value> = command
            .get_arguments()
            .filter(|arg| !arg.is_hide_set())
            .filter(|arg| !matches!(arg.get_id().as_str(), "help" | "version"))
            .map(argument)
            .collect();
        out.push(json!({
            "path": path,
            "about": text(command.get_about()),
            "long_about": text(command.get_long_about()),
            "after_help": text(command.get_after_help()),
            // A group only leads to its commands.
            "group": !subcommands.is_empty(),
            "arguments": arguments,
        }));
    }
    for sub in subcommands {
        path.push(sub.get_name().to_string());
        collect(sub, path, out);
        path.pop();
    }
}

fn argument(arg: &clap::Arg) -> Value {
    let takes_value = arg.get_action().takes_values();
    let kind = if arg.is_positional() {
        "positional"
    } else if takes_value {
        "option"
    } else {
        "flag"
    };
    let values: Vec<Value> = arg
        .get_possible_values()
        .iter()
        .filter(|value| !value.is_hide_set())
        .map(|value| {
            json!({
                "name": value.get_name(),
                "help": text(value.get_help()),
            })
        })
        .collect();
    let many = arg
        .get_num_args()
        .is_some_and(|range| range.max_values() > 1)
        || matches!(arg.get_action(), clap::ArgAction::Append);
    json!({
        "id": arg.get_id().as_str(),
        "kind": kind,
        "long": arg.get_long(),
        "short": arg.get_short().map(|short| short.to_string()),
        "value_name": arg
            .get_value_names()
            .and_then(|names| names.first())
            .map(|name| name.to_string()),
        "help": text(arg.get_help()),
        "long_help": text(arg.get_long_help()),
        "default": arg
            .get_default_values()
            .iter()
            .map(|value| value.to_string_lossy().into_owned())
            .collect::<Vec<String>>(),
        "values": values,
        "required": arg.is_required_set(),
        "many": many,
        // An option that may stand alone, without a value: alone it means
        // `auto`.
        "optional_value": takes_value
            && !arg.is_positional()
            && arg
                .get_num_args()
                .is_some_and(|range| range.min_values() == 0 && range.max_values() == 1),
        "heading": arg.get_help_heading(),
        "global": arg.is_global_set(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    fn described() -> Value {
        describe(&crate::cli::Cli::command(), "1.2.3")
    }

    fn command<'a>(tree: &'a Value, path: &[&str]) -> &'a Value {
        tree["commands"]
            .as_array()
            .unwrap()
            .iter()
            .find(|command| {
                command["path"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|word| word.as_str().unwrap())
                    .eq(path.iter().copied())
            })
            .unwrap_or_else(|| panic!("no command {path:?}"))
    }

    fn argument_of<'a>(command: &'a Value, id_or_long: &str) -> &'a Value {
        command["arguments"]
            .as_array()
            .unwrap()
            .iter()
            .find(|arg| arg["long"] == id_or_long || arg["id"] == id_or_long)
            .unwrap_or_else(|| panic!("no argument {id_or_long}"))
    }

    #[test]
    fn every_command_is_described_with_its_arguments() {
        let tree = described();
        assert_eq!(tree["program"], "immunediscover");
        assert_eq!(tree["version"], "1.2.3");
        assert_eq!(command(&tree, &["discover"])["group"], true);
        let alleles = command(&tree, &["discover", "alleles"]);
        assert_eq!(alleles["group"], false);
        assert!(alleles["about"]
            .as_str()
            .unwrap()
            .contains("new V, D and J"));

        let positional: Vec<&str> = alleles["arguments"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|arg| arg["kind"] == "positional")
            .map(|arg| arg["value_name"].as_str().unwrap())
            .collect();
        assert_eq!(positional, ["READS", "ALLELES", "OUTPUT"]);

        let aligner = argument_of(alleles, "assign-with");
        assert_eq!(aligner["kind"], "option");
        assert_eq!(aligner["default"], json!(["builtin"]));
        let names: Vec<&str> = aligner["values"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value["name"].as_str().unwrap())
            .collect();
        assert_eq!(names, ["builtin", "blast"]);

        let count = argument_of(alleles, "min-count");
        assert_eq!(count["short"], "c");
        assert_eq!(count["value_name"], "N");
        assert!(count["heading"].is_string());
        assert_eq!(argument_of(alleles, "write-unfiltered")["kind"], "flag");
        // The options every command has are marked.
        assert_eq!(argument_of(alleles, "no-log")["global"], true);
    }

    #[test]
    fn what_the_help_hides_stays_out() {
        let tree = described();
        for entry in tree["commands"].as_array().unwrap() {
            let path = entry["path"].as_array().unwrap();
            assert_ne!(path[0], "describe");
            assert_ne!(path[0], "help");
            for arg in entry["arguments"].as_array().unwrap() {
                assert_ne!(arg["id"], "help");
            }
        }
    }
}
