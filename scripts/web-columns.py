#!/usr/bin/env python3
"""Write what the columns of the result tables mean for the web app.

The page explains a column of a table when the pointer is on its
heading. The words are those of the documentation: this script takes
them from the tables of docs/columns.md (a row with the name of a column,
or of several, and what it holds) and writes web/js/columns.js, with the
names that columns and options had in earlier versions (the section
"Names of earlier versions"). Run it after changing docs/columns.md; CI
checks that the file is up to date.

    python3 scripts/web-columns.py
"""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "docs" / "columns.md"
OUT = ROOT / "web" / "js" / "columns.js"


def plain(text):
    """Markdown as the page shows it: links as their words, no bold; words
    between backticks stay, the page sets them as code."""
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    return text.replace("**", "").strip()


# The section that lists the names of earlier versions: its rows are
# renames, not meanings.
EARLIER = "## Names of earlier versions"


def renamed(lines):
    """The rows `| `old` | `new` |` of the section of earlier names, as
    two lists: columns, and options (`--...`). With the version that
    renamed them, from the first sentence of the second table's text."""
    columns, options = [], []
    for line in lines:
        found = re.fullmatch(r"\| `([a-z-][a-z0-9_-]*)` \| `([a-z-][a-z0-9_-]*)` \|", line.strip())
        if found:
            (options if found.group(1).startswith("--") else columns).append(found.groups())
    since = re.search(r"Since (\d+\.\d+\.\d+) it is", "\n".join(lines).replace("\n", " "))
    return columns, options, since.group(1)


def main():
    meaning = {}
    text = SOURCE.read_text().splitlines()
    cut = text.index(EARLIER)
    columns, options, since = renamed(text[cut:])
    for line in text[:cut]:
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        # A row of two cells whose first holds only names of columns.
        if not line.startswith("|") or len(cells) != 2:
            continue
        names = re.findall(r"`([a-z][a-z0-9_]*)`", cells[0])
        if not names or re.sub(r"`[a-z][a-z0-9_]*`|[,\s]", "", cells[0]):
            continue
        for name in names:
            meaning.setdefault(name, plain(cells[1]))
    lines = [
        "// What the columns of the tables of sequences hold, in the words of the",
        "// documentation. Written by scripts/web-columns.py from docs/columns.md:",
        "// change the words there and run the script.",
        "",
        "export const COLUMN_MEANING = {",
        *[f"  {name}: {json.dumps(text, ensure_ascii=False)}," for name, text in meaning.items()],
        "};",
        "",
        "// The columns and options that were renamed in RENAMED_IN, by their name",
        "// before and after (the section \"Names of earlier versions\"). The program",
        "// has the same lists (src/renamed.rs); a test holds them together.",
        f"export const RENAMED_IN = {json.dumps(since)};",
        "",
        "export const RENAMED_COLUMNS = [",
        *[f"  [{json.dumps(old)}, {json.dumps(new)}]," for old, new in columns],
        "];",
        "",
        "export const RENAMED_OPTIONS = [",
        *[f"  [{json.dumps(old)}, {json.dumps(new)}]," for old, new in options],
        "];",
        "",
    ]
    OUT.write_text("\n".join(lines))
    print(f"{len(meaning)} columns written to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
