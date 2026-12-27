//! The guide and the program must name the same commands and options.

use std::collections::BTreeSet;

use clap::CommandFactory;
use immunediscover::cli::Cli;

/// A command that does work, with the long names of its options.
struct Leaf {
    path: String,
    options: Vec<String>,
}

fn leaves() -> Vec<Leaf> {
    fn walk(command: &clap::Command, path: &str, leaves: &mut Vec<Leaf>) {
        // What the help does not list (`describe`, for other programs) is
        // described for developers, not in the guide of the commands.
        let subcommands: Vec<_> = command
            .get_subcommands()
            .filter(|sub| sub.get_name() != "help" && !sub.is_hide_set())
            .collect();
        if subcommands.is_empty() {
            leaves.push(Leaf {
                path: path.to_string(),
                options: command
                    .get_arguments()
                    .filter_map(|arg| arg.get_long())
                    .filter(|long| *long != "help")
                    .map(|long| format!("--{long}"))
                    .collect(),
            });
        }
        for sub in subcommands {
            let path = if path.is_empty() {
                sub.get_name().to_string()
            } else {
                format!("{path} {}", sub.get_name())
            };
            walk(sub, &path, leaves);
        }
    }
    let mut leaves = Vec::new();
    walk(&Cli::command(), "", &mut leaves);
    leaves
}

/// The options every command has (`--log`, `--color`, ...).
fn general_options() -> Vec<String> {
    Cli::command()
        .get_arguments()
        .filter_map(|arg| arg.get_long())
        .filter(|long| *long != "help" && *long != "version")
        .map(|long| format!("--{long}"))
        .collect()
}

fn read(path: &str) -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(path);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The pages written for users.
const PAGES: &[&str] = &[
    "README.md",
    "docs/index.md",
    "docs/install.md",
    "docs/getting-started.md",
    "docs/inputs.md",
    "docs/discover-alleles.md",
    "docs/evidence.md",
    "docs/nearest.md",
    "docs/commands.md",
    "docs/errors.md",
];

/// Words starting with two hyphens in `text`.
fn long_options(text: &str) -> BTreeSet<String> {
    let mut found = BTreeSet::new();
    let bytes = text.as_bytes();
    let mut i = 0;
    while i + 2 < bytes.len() {
        let starts = bytes[i] == b'-'
            && bytes[i + 1] == b'-'
            && bytes[i + 2].is_ascii_lowercase()
            && (i == 0 || !(bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'-'));
        if starts {
            let end = (i + 2..bytes.len())
                .find(|&j| !(bytes[j].is_ascii_alphanumeric() || bytes[j] == b'-'))
                .unwrap_or(bytes.len());
            found.insert(text[i..end].trim_end_matches('-').to_string());
            i = end;
        } else {
            i += 1;
        }
    }
    found
}

#[test]
fn every_command_and_option_is_in_the_guide() {
    let commands = read("docs/commands.md");
    let everything: String = PAGES.iter().map(|page| read(page)).collect();
    let mut missing = Vec::new();
    for option in general_options() {
        if !long_options(&commands).contains(&option) {
            missing.push(format!(
                "{option}, an option of every command, is not in docs/commands.md"
            ));
        }
    }
    for leaf in leaves() {
        if !commands.contains(&format!("`{}`", leaf.path))
            && !commands.contains(&format!("## {}", leaf.path))
        {
            missing.push(format!(
                "the command '{}' is not in docs/commands.md",
                leaf.path
            ));
        }
        for option in &leaf.options {
            if !long_options(&everything).contains(option) {
                missing.push(format!(
                    "{option} of '{}' is nowhere in the guide",
                    leaf.path
                ));
            }
        }
    }
    assert!(missing.is_empty(), "{}", missing.join("\n"));
}

/// The options of the installer are those its own help lists, and the
/// page on installing names each of them, and no other.
#[test]
fn every_option_of_the_installer_is_on_the_page_on_installing() {
    let installer = read("install.sh");
    let usage = installer
        .split("<<USAGE")
        .nth(1)
        .and_then(|rest| rest.split("\nUSAGE").next())
        .expect("the installer has a help");
    let offered: BTreeSet<String> = long_options(usage);
    // Every option of the help is read by the installer.
    for option in &offered {
        assert!(
            installer.contains(&format!("        {option})")) || option == "--help",
            "{option} is in the help of install.sh, but the installer does not read it"
        );
    }
    let page = read("docs/install.md");
    let on_page = |option: &String| page.contains(&format!("`{option}"));
    // --help is the help itself.
    let missing: Vec<&String> = offered
        .iter()
        .filter(|option| *option != "--help" && !on_page(option))
        .collect();
    assert!(missing.is_empty(), "not in docs/install.md: {missing:?}");
    assert!(offered.len() >= 8, "{offered:?}");
}

#[test]
fn the_guide_names_no_option_the_program_does_not_have() {
    let known: BTreeSet<String> = leaves()
        .into_iter()
        .flat_map(|leaf| leaf.options)
        .chain(general_options())
        .chain(["--help".to_string(), "--version".to_string()])
        .collect();
    // Options of other programs that the guide mentions.
    let of_other_programs = [
        // install.sh
        ("docs/install.md", "--bin-dir"),
        ("docs/install.md", "--force"),
        ("docs/install.md", "--name"),
        ("docs/install.md", "--no-modify-path"),
        ("docs/install.md", "--uninstall"),
        ("docs/install.md", "--from"),
        // cargo
        ("docs/install.md", "--release"),
        ("docs/install.md", "--features"),
        // ki-check, the self-check of the developers
        ("docs/evidence.md", "--evidence"),
        // a mistyped name, shown with the answer it gets
        ("docs/errors.md", "--min-cuont"),
    ];
    let mut unknown = Vec::new();
    for page in PAGES {
        for option in long_options(&read(page)) {
            if of_other_programs.contains(&(*page, option.as_str())) {
                continue;
            }
            if !known.contains(&option) {
                unknown.push(format!("{page}: {option}"));
            }
        }
    }
    assert!(
        unknown.is_empty(),
        "options in the guide that no command has:\n{}",
        unknown.join("\n")
    );
}

#[test]
fn the_guide_runs_no_command_the_program_does_not_have() {
    let leaves = leaves();
    let groups: BTreeSet<&str> = leaves
        .iter()
        .filter_map(|leaf| leaf.path.split(' ').next())
        .collect();
    let mut unknown = Vec::new();
    for page in PAGES {
        let text = read(page);
        for (at, _) in text.match_indices("immunediscover ") {
            let mut words = text[at..]
                .split(|c: char| c.is_whitespace() || c == '`' || c == '\'')
                .skip(1);
            let (Some(group), Some(command)) = (words.next(), words.next()) else {
                continue;
            };
            if !groups.contains(group) {
                continue;
            }
            let path = format!("{group} {command}");
            // A command of two words, or one that stands alone
            // (`completions bash`).
            let named = leaves
                .iter()
                .any(|leaf| leaf.path == path || leaf.path == group);
            // "immunediscover search --help" and the like name a group.
            let a_command = !command.is_empty() && !command.starts_with(['-', '<']);
            if !named && a_command {
                unknown.push(format!("{page}: immunediscover {path}"));
            }
        }
    }
    assert!(
        unknown.is_empty(),
        "commands in the guide that do not exist:\n{}",
        unknown.join("\n")
    );
}

/// The page offers the genomes the program knows, as the same files:
/// the program tells a genome by the name of its 2bit file and reads the
/// regions it has for it.
#[test]
fn the_page_offers_the_genomes_the_program_knows() {
    use immunediscover::commands::search::genome::source::KNOWN_GENOMES;
    let page = read("web/js/database.js");
    for assembly in &KNOWN_GENOMES {
        assert!(
            page.contains(&format!("url: '{}'", assembly.twobit)),
            "web/js/database.js does not offer {}",
            assembly.twobit
        );
        assert!(
            page.contains(&format!("path: '{}'", assembly.file())),
            "web/js/database.js does not name {}",
            assembly.file()
        );
        assert!(
            page.contains(&format!("label: '{}'", assembly.label)),
            "web/js/database.js does not call it {}",
            assembly.label
        );
    }
}

/// A section that stands twice in a page is a mistake of editing: the
/// second copy goes out of date, and links reach only the first.
#[test]
fn no_section_of_the_guide_stands_twice() {
    for entry in std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/docs")).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_none_or(|extension| extension != "md") {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        let mut seen = BTreeSet::new();
        let mut in_code = false;
        for line in text.lines() {
            if line.starts_with("```") {
                in_code = !in_code;
            }
            if !in_code && line.starts_with("## ") {
                assert!(
                    seen.insert(line.to_string()),
                    "{} has the section \"{line}\" twice",
                    path.display()
                );
            }
        }
    }
}

/// The pairs `["old", "new"]` of the list `name` in web/js/columns.js.
fn renamed_on_the_page(page: &str, name: &str) -> Vec<(String, String)> {
    let start = page
        .find(&format!("export const {name} = ["))
        .unwrap_or_else(|| panic!("web/js/columns.js has no {name}"));
    let list = &page[start..start + page[start..].find("];").unwrap()];
    list.lines()
        .filter_map(|line| {
            let line = line.trim().strip_prefix("[\"")?.strip_suffix("\"],")?;
            let (old, new) = line.split_once("\", \"")?;
            Some((old.to_string(), new.to_string()))
        })
        .collect()
}

/// The page refuses a table of an earlier version for the same columns
/// as the program, and says the same of it: both have the list from
/// one place each (`src/renamed.rs`, and docs/columns.md through
/// scripts/web-columns.py), and the two must agree.
#[test]
fn the_page_and_the_program_know_the_same_renamed_names() {
    use immunediscover::renamed;
    let page = read("web/js/columns.js");
    let pairs = |list: &[(&str, &str)]| -> Vec<(String, String)> {
        list.iter()
            .map(|(old, new)| (old.to_string(), new.to_string()))
            .collect()
    };
    assert_eq!(
        renamed_on_the_page(&page, "RENAMED_COLUMNS"),
        pairs(&renamed::COLUMNS)
    );
    assert_eq!(
        renamed_on_the_page(&page, "RENAMED_OPTIONS"),
        pairs(&renamed::OPTIONS)
    );
    assert!(
        page.contains(&format!(
            "export const RENAMED_IN = \"{}\";",
            renamed::SINCE
        )),
        "web/js/columns.js names another version than {}",
        renamed::SINCE
    );
    // The page says what the program says.
    let tables = read("web/js/tables.js");
    let said = renamed::column_note("donor", &["case"]).unwrap();
    let on_the_page = said
        .replace("'case'", "'${old}'")
        .replace("'donor'", "'${now}'")
        .replace(renamed::SINCE, "${RENAMED_IN}");
    assert!(
        tables.contains(&on_the_page),
        "web/js/tables.js does not say: {on_the_page}"
    );
}

/// An option that was renamed is no option of any command any more, and
/// its new name is one.
#[test]
fn a_renamed_option_is_known_by_its_new_name_alone() {
    let mut all: BTreeSet<String> = general_options().into_iter().collect();
    for leaf in leaves() {
        all.extend(leaf.options);
    }
    for (old, new) in immunediscover::renamed::OPTIONS {
        assert!(!all.contains(old), "{old} is still an option");
        assert!(all.contains(new), "{new} is no option");
    }
}
