#!/usr/bin/env python3
"""Write what the columns of the result tables mean for the web app.

The page explains a column of a table when the pointer is on its
heading. The words are those of the documentation: this script takes
them from the tables of docs/columns.md (a row with the name of a column,
or of several, and what it holds) and writes web/js/columns.js. Run it
after changing docs/columns.md; CI checks that the file is up to date.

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


def main():
    meaning = {}
    for line in SOURCE.read_text().splitlines():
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
    ]
    OUT.write_text("\n".join(lines))
    print(f"{len(meaning)} columns written to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
