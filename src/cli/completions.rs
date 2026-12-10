//! Completion of commands and options with the Tab key.
//!
//! `immunediscover completions bash` prints a script for the shell. Once
//! the shell has read it, Tab completes the commands (`immunediscover
//! se<Tab>` gives `search`), lists the commands of a group and the
//! options of a command, and offers the values of options that have a
//! fixed set (`--assign-with`, `--color`). Everywhere else the shell
//! completes file names as usual.
//!
//! The script is written from the command tree, so it never lags behind
//! the commands.

use clap::ValueEnum;

/// The shells a completion script can be written for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Shell {
    Bash,
    Zsh,
}

/// A command of the tree: the words that lead to it, its sub-commands,
/// its options, and the values of the options that have a fixed set.
struct Node {
    path: Vec<String>,
    commands: Vec<String>,
    options: Vec<String>,
    values: Vec<(Vec<String>, Vec<String>)>,
}

/// The names an option is written with (`-c`, `--min-count`).
fn names(arg: &clap::Arg) -> Vec<String> {
    let mut names = Vec::new();
    if let Some(short) = arg.get_short() {
        names.push(format!("-{short}"));
    }
    if let Some(long) = arg.get_long() {
        names.push(format!("--{long}"));
    }
    names
}

/// The values an argument can take, where they are a fixed set: those
/// the option parser knows, or those its value name lists (`V|D|J`).
fn possible_values(arg: &clap::Arg) -> Vec<String> {
    let known: Vec<String> = arg
        .get_possible_values()
        .iter()
        .filter(|value| !value.is_hide_set())
        .map(|value| value.get_name().to_string())
        .collect();
    if !known.is_empty() {
        return known;
    }
    arg.get_value_names()
        .and_then(|names| names.first())
        .map(|name| name.to_string())
        .filter(|name| name.contains('|'))
        .map(|name| name.split('|').map(str::to_string).collect())
        .unwrap_or_default()
}

fn nodes(command: &clap::Command, path: &[String], general: &[&clap::Arg], out: &mut Vec<Node>) {
    let mut options = Vec::new();
    let mut values = Vec::new();
    let own: Vec<&clap::Arg> = command.get_arguments().collect();
    // The options of every command belong to each of them; at the top
    // they are the command's own.
    let inherited = general
        .iter()
        .copied()
        .filter(|arg| !own.iter().any(|mine| mine.get_id() == arg.get_id()));
    for arg in own.iter().copied().chain(inherited) {
        if arg.is_positional() {
            continue;
        }
        let written = names(arg);
        options.extend(written.iter().cloned());
        let possible = possible_values(arg);
        if arg.get_action().takes_values() && !possible.is_empty() {
            values.push((written, possible));
        }
    }
    // A command whose argument is one of a few words (`completions
    // bash`) offers them like sub-commands.
    let words: Vec<String> = own
        .iter()
        .filter(|arg| arg.is_positional())
        .flat_map(|arg| possible_values(arg))
        .collect();
    options.push("--help".to_string());
    if path.is_empty() {
        options.push("--version".to_string());
    }
    let subcommands: Vec<&clap::Command> = command
        .get_subcommands()
        .filter(|sub| sub.get_name() != "help" && !sub.is_hide_set())
        .collect();
    out.push(Node {
        path: path.to_vec(),
        commands: subcommands
            .iter()
            .map(|sub| sub.get_name().to_string())
            .chain(words)
            .collect(),
        options,
        values,
    });
    for sub in subcommands {
        let mut deeper = path.to_vec();
        deeper.push(sub.get_name().to_string());
        nodes(sub, &deeper, general, out);
    }
}

/// How a command is named inside the script: its words, each after a
/// space, so that the top is the empty text.
fn key(path: &[String]) -> String {
    path.iter().map(|word| format!(" {word}")).collect()
}

/// The completion function for bash, for the command tree of `command`.
/// It keeps to what bash 3.2 (macOS) understands.
fn bash(command: &clap::Command, programs: &[&str]) -> String {
    let general: Vec<&clap::Arg> = command
        .get_arguments()
        .filter(|arg| arg.is_global_set())
        .collect();
    let mut tree = Vec::new();
    nodes(command, &[], &general, &mut tree);

    let known: Vec<String> = tree
        .iter()
        .filter(|node| !node.path.is_empty())
        .map(|node| format!("\"{}\"", key(&node.path)))
        .collect();
    let mut cases = String::new();
    for node in &tree {
        cases.push_str(&format!("        \"{}\")\n", key(&node.path)));
        if !node.commands.is_empty() {
            cases.push_str(&format!(
                "            commands=\"{}\"\n",
                node.commands.join(" ")
            ));
        }
        cases.push_str(&format!(
            "            options=\"{}\"\n",
            node.options.join(" ")
        ));
        if !node.values.is_empty() {
            cases.push_str("            case \"$prev\" in\n");
            for (written, possible) in &node.values {
                cases.push_str(&format!(
                    "                {}) values=\"{}\" ;;\n",
                    written.join("|"),
                    possible.join(" ")
                ));
            }
            cases.push_str("            esac\n");
        }
        cases.push_str("            ;;\n");
    }
    format!(
        r#"# Completion of immunediscover commands and options with the Tab key.
# Written by `immunediscover completions`; do not edit.
_immunediscover() {{
    local cur prev path word i commands options values
    cur="${{COMP_WORDS[COMP_CWORD]}}"
    prev=""
    if [ "$COMP_CWORD" -gt 0 ]; then
        prev="${{COMP_WORDS[COMP_CWORD-1]}}"
    fi
    # The command typed so far: " search exact".
    path=""
    i=1
    while [ "$i" -lt "$COMP_CWORD" ]; do
        word="${{COMP_WORDS[$i]}}"
        case "$path $word" in
            {known}) path="$path $word" ;;
        esac
        i=$((i + 1))
    done
    commands=""
    options=""
    values=""
    case "$path" in
{cases}    esac
    if [ -n "$values" ]; then
        COMPREPLY=($(compgen -W "$values" -- "$cur"))
    elif [ "${{cur#-}}" != "$cur" ]; then
        COMPREPLY=($(compgen -W "$options" -- "$cur"))
    elif [ -n "$commands" ]; then
        COMPREPLY=($(compgen -W "$commands" -- "$cur"))
    else
        # A file: left to the shell.
        COMPREPLY=()
    fi
}}
complete -o default -F _immunediscover {programs}
"#,
        known = known.join("|"),
        cases = cases,
        programs = programs.join(" ")
    )
}

/// The script that makes `shell` complete the commands and options of
/// `command`, for the program names `programs`.
pub fn script(shell: Shell, command: &clap::Command, programs: &[&str]) -> String {
    let bash = bash(command, programs);
    match shell {
        Shell::Bash => bash,
        // zsh runs the bash function through its own compatibility layer.
        Shell::Zsh => format!(
            "# Completion of immunediscover commands and options for zsh.\n\
             (( $+functions[compdef] )) || {{ autoload -U +X compinit && compinit; }}\n\
             autoload -U +X bashcompinit && bashcompinit\n{bash}"
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::Cli;
    use clap::CommandFactory;

    fn bash_script() -> String {
        script(Shell::Bash, &Cli::command(), &["immunediscover"])
    }

    #[test]
    fn the_script_knows_every_command_and_its_options() {
        let script = bash_script();
        // The top, a group and a command.
        assert!(script.contains(
            "        \"\")\n            commands=\"preprocess search discover analyze table fasta serve completions\"\n"
        ));
        assert!(script.contains(
            "        \" search\")\n            commands=\"exact nearest heptamer genome\"\n"
        ));
        let exact = script
            .split("        \" search exact\")\n")
            .nth(1)
            .and_then(|rest| rest.split(";;\n").next())
            .expect("the options of search exact");
        for option in [
            "-c",
            "--min-count",
            "--min-full-count",
            "--gene",
            "--log",
            "--no-plot",
            "--help",
        ] {
            assert!(
                exact.split(['"', ' ']).any(|word| word == option),
                "{option} in: {exact}"
            );
        }
        // No command is left out of the walk along the typed words.
        for path in [
            "\" discover alleles\"",
            "\" table to-fasta\"",
            "\" fasta add-hash\"",
        ] {
            assert!(script.contains(path), "{path}");
        }
    }

    #[test]
    fn options_with_a_fixed_set_of_values_offer_them() {
        let script = bash_script();
        assert!(script.contains("--assign-with) values=\"builtin blast\" ;;"));
        assert!(script.contains("-f|--format) values=\"table blast\" ;;"));
        assert!(script.contains("--color) values=\"auto always never\" ;;"));
        assert!(script.contains("--chain) values=\"IGKV IGLV IGHV\" ;;"));
        // Named in the value name of the option.
        assert!(script.contains("-g|--gene) values=\"V D J\" ;;"));
        // The one argument that is a word of a few.
        assert!(script.contains("        \" completions\")\n            commands=\"bash zsh\"\n"));
    }

    #[test]
    fn zsh_gets_the_same_function_through_its_bash_layer() {
        let zsh = script(Shell::Zsh, &Cli::command(), &["immunediscover"]);
        assert!(zsh.contains("bashcompinit"));
        assert!(zsh.ends_with(&bash_script()));
    }
}
