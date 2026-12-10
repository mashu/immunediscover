//! Completion with the Tab key, tried in a real bash.

use std::process::Command;

/// What bash offers for the words typed so far; the last word is the
/// one being completed and may be empty.
fn offered(words: &[&str]) -> Option<Vec<String>> {
    let program = env!("CARGO_BIN_EXE_immunediscover");
    let typed: Vec<String> = words.iter().map(|word| format!("'{word}'")).collect();
    let script = format!(
        "eval \"$('{program}' completions bash)\"\n\
         COMP_WORDS=(immunediscover {})\n\
         COMP_CWORD=$((${{#COMP_WORDS[@]}} - 1))\n\
         _immunediscover\n\
         printf '%s\\n' \"${{COMPREPLY[@]}}\"\n",
        typed.join(" ")
    );
    let output = Command::new("bash").arg("-c").arg(&script).output().ok()?;
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    Some(
        String::from_utf8_lossy(&output.stdout)
            .lines()
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect(),
    )
}

#[test]
fn tab_completes_commands_options_and_values() {
    let Some(top) = offered(&[""]) else {
        eprintln!("skipped: no bash on this machine");
        return;
    };
    assert_eq!(
        top,
        [
            "preprocess",
            "search",
            "discover",
            "analyze",
            "table",
            "fasta",
            "serve",
            "completions"
        ]
    );
    let offered = |words: &[&str]| offered(words).expect("bash runs");

    // A command from its first letters, and the commands of a group.
    assert_eq!(offered(&["se"]), ["search", "serve"]);
    assert_eq!(offered(&["sea"]), ["search"]);
    assert_eq!(offered(&["serve", "--p"]), ["--port"]);
    assert_eq!(
        offered(&["search", ""]),
        ["exact", "nearest", "heptamer", "genome"]
    );
    assert_eq!(offered(&["discover", "a"]), ["alleles"]);
    assert_eq!(offered(&["table", "to"]), ["to-fasta"]);

    // The options of a command, also after an option of every command.
    let thresholds = offered(&["search", "exact", "--min-"]);
    for option in [
        "--min-count",
        "--min-ratio",
        "--min-full-count",
        "--min-full-ratio",
    ] {
        assert!(thresholds.contains(&option.to_string()), "{thresholds:?}");
    }
    assert_eq!(
        offered(&["--no-log", "search", "nearest", "--f"]),
        ["--format"]
    );
    assert!(offered(&["table", "sort", "--"]).contains(&"--descending".to_string()));
    assert!(offered(&["table", "sort", "--"]).contains(&"--no-plot".to_string()));

    // The values of options that have a fixed set.
    assert_eq!(
        offered(&["discover", "alleles", "--assign-with", ""]),
        ["builtin", "blast"]
    );
    assert_eq!(offered(&["discover", "alleles", "-g", ""]), ["V", "D", "J"]);
    assert_eq!(offered(&["search", "exact", "--color", "al"]), ["always"]);
    assert_eq!(offered(&["completions", ""]), ["bash", "zsh"]);

    // Where a file belongs nothing is offered: the shell completes file
    // names itself.
    assert!(offered(&["search", "exact", ""]).is_empty());
    assert!(offered(&["search", "exact", "reads.tsv", "all"]).is_empty());
}

#[test]
fn the_script_is_printed_for_both_shells_and_leaves_no_log() {
    let dir = tempfile::tempdir().expect("a temporary folder");
    let print = |shell: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(["completions", shell])
            .current_dir(dir.path())
            .output()
            .expect("the program starts");
        assert!(output.status.success());
        assert!(output.stderr.is_empty(), "nothing but the script");
        String::from_utf8_lossy(&output.stdout).into_owned()
    };
    let bash = print("bash");
    assert!(bash.contains("_immunediscover()"));
    assert!(bash
        .trim_end()
        .ends_with("complete -o default -F _immunediscover immunediscover immunediscover-rs"));
    let zsh = print("zsh");
    assert!(zsh.contains("bashcompinit") && zsh.ends_with(&bash));
    // It is read at every start of a shell: no run to keep a record of.
    assert!(std::fs::read_dir(dir.path())
        .expect("the folder")
        .next()
        .is_none());

    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["completions", "fish"])
        .output()
        .expect("the program starts");
    assert_eq!(refused.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&refused.stderr).contains("possible values: bash, zsh"));
}
