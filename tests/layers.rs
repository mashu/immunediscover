//! The modules of the crate lie in layers: none uses a module that uses it,
//! directly or through others. The uses are read from the sources.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// The top-level module a source file belongs to; `None` for the entry
/// points, which may use everything.
fn module_of(file: &Path, src: &Path) -> Option<String> {
    let mut parts = file.strip_prefix(src).ok()?.components();
    let first = parts.next()?.as_os_str().to_str()?.to_string();
    let top = first.strip_suffix(".rs").unwrap_or(&first).to_string();
    (!matches!(top.as_str(), "lib" | "main" | "bin")).then_some(top)
}

fn sources(folder: &Path, found: &mut Vec<std::path::PathBuf>) {
    for entry in std::fs::read_dir(folder).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            sources(&path, found);
        } else if path.extension().is_some_and(|e| e == "rs") {
            found.push(path);
        }
    }
}

/// The modules named after `crate::` in `text`, tests left out: a test may
/// use whatever it needs.
fn used(text: &str) -> BTreeSet<String> {
    let code = text.split("#[cfg(test)]").next().unwrap_or("");
    let mut found = BTreeSet::new();
    for (at, _) in code.match_indices("crate::") {
        let rest = &code[at + "crate::".len()..];
        let name: String = rest
            .chars()
            .take_while(|c| c.is_ascii_lowercase() || *c == '_')
            .collect();
        if !name.is_empty() {
            found.insert(name);
        }
    }
    found
}

/// Whether `to` is reached from `from` along the uses.
fn reaches(uses: &BTreeMap<String, BTreeSet<String>>, from: &str, to: &str) -> bool {
    let mut seen = BTreeSet::new();
    let mut open = vec![from.to_string()];
    while let Some(module) = open.pop() {
        for next in uses.get(&module).into_iter().flatten() {
            if next == to {
                return true;
            }
            if seen.insert(next.clone()) {
                open.push(next.clone());
            }
        }
    }
    false
}

fn uses_of_the_crate() -> BTreeMap<String, BTreeSet<String>> {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    sources(&src, &mut files);
    let mut uses: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for file in files {
        let Some(module) = module_of(&file, &src) else {
            continue;
        };
        let text = std::fs::read_to_string(&file).unwrap();
        let mut others = used(&text);
        others.remove(&module);
        uses.entry(module).or_default().extend(others);
    }
    let modules: BTreeSet<String> = uses.keys().cloned().collect();
    for others in uses.values_mut() {
        others.retain(|other| modules.contains(other));
    }
    uses
}

#[test]
fn no_module_uses_one_that_uses_it() {
    let uses = uses_of_the_crate();
    assert!(uses.len() > 10, "the modules were not found: {uses:?}");
    let circles: Vec<String> = uses
        .keys()
        .filter(|module| reaches(&uses, module, module))
        .cloned()
        .collect();
    assert!(
        circles.is_empty(),
        "these modules use each other in a circle: {circles:?}\n{uses:#?}"
    );
}

#[test]
fn the_commands_do_not_know_how_they_are_called() {
    let uses = uses_of_the_crate();
    // What parses the command line and the programs that check a release
    // stand above the commands; nothing below may reach up to them.
    for (module, others) in &uses {
        if module == "cli" || module == "check" {
            continue;
        }
        for above in ["cli", "check"] {
            assert!(!others.contains(above), "{module} uses {above}");
        }
    }
}
