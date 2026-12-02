#!/usr/bin/env python3
"""Build the alleles that come with the web app from KIARVA.

KIARVA (https://kiarva.scilifelab.se/) keeps its data in the repository of
its backend, https://github.com/ScilifelabDataCentre/kiarva-backend, as a
table with one row per individual and allele. Its download page makes the
FASTA files of "Genomic coding sequence" from that table: every allele
name with its sequence, without the names for sequences with flanks
(`_F`) and without deleted genes (`*DEL`), sorted by name. This script
does the same and writes, into web/db/kiarva:

    IGHV.fasta, IGHD.fasta, IGHJ.fasta   the alleles
    manifest.json                        which version they are

The manifest names the version of KIARVA, the commit of the backend the
table was taken from, and the SHA-256 sums of the table and of every
file. The page shows the version, and the tests hold the files against
the sums.

Usage, with a checkout of the backend:

    git clone https://github.com/ScilifelabDataCentre/kiarva-backend
    scripts/update-kiarva.py kiarva-backend --data-version 1.0.0 --site-version 1.0.2

`--data-version` is the release of KIARVA in which its data last changed
and `--site-version` the release the site is at; both stand in the change
log of the site (https://kiarva.scilifelab.se/changelog). With `--check`
nothing is written: the script says whether the table of the checkout is
the one the files were made from.

The alleles are under the licence of KIARVA's data, CC BY-NC 4.0, not
under the licence of this program.
"""

import argparse
import csv
import datetime
import hashlib
import io
import json
import subprocess
import sys
import zipfile
from pathlib import Path

ARCHIVE = "data/compressed/tsv_files-prod.zip"
TABLE = "1KGP_long_genotypes.tsv"
SEGMENTS = ["IGHV", "IGHD", "IGHJ"]
REPOSITORY = "https://github.com/ScilifelabDataCentre/kiarva-backend"
OUT = Path(__file__).resolve().parent.parent / "web" / "db" / "kiarva"


def git(checkout, *arguments):
    done = subprocess.run(["git", "-C", str(checkout), *arguments], capture_output=True, text=True)
    return done.stdout.strip() if done.returncode == 0 else None


def read_table(checkout):
    """The alleles of the table by name, and the SHA-256 sum and date of the table."""
    with zipfile.ZipFile(Path(checkout) / ARCHIVE) as archive:
        entry = archive.getinfo(TABLE)
        date = "%04d-%02d-%02d" % entry.date_time[:3]
        digest = hashlib.sha256()
        with archive.open(entry) as table:
            for block in iter(lambda: table.read(1 << 20), b""):
                digest.update(block)
        alleles = {}
        with archive.open(entry) as table:
            rows = csv.DictReader(io.TextIOWrapper(table, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE)
            for row in rows:
                name, sequence = row["db_name"], row["sequence"].upper()
                if "_F" in name or row["allele"] == "DEL" or name.endswith("*DEL"):
                    continue
                if alleles.setdefault(name, sequence) != sequence:
                    sys.exit(f"{name} has two sequences in {TABLE}")
    return alleles, digest.hexdigest(), date


def fasta_of(alleles, segment):
    names = sorted(name for name in alleles if name.startswith(segment))
    for name in names:
        if not alleles[name] or set(alleles[name]) - set("ACGT"):
            sys.exit(f"{name}: not a sequence of A, C, G and T")
    return "".join(f">{name}\n{alleles[name]}\n" for name in names), len(names)


def main():
    parser = argparse.ArgumentParser(description="Build web/db/kiarva from a checkout of KIARVA's backend.")
    parser.add_argument("checkout", help="folder of a clone of " + REPOSITORY)
    parser.add_argument("--data-version", help="release of KIARVA in which its data last changed (change log of the site)")
    parser.add_argument("--site-version", help="release the site of KIARVA is at")
    parser.add_argument("--check", action="store_true", help="write nothing; say whether the checkout holds the table the files were made from")
    arguments = parser.parse_args()

    alleles, table_sum, table_date = read_table(arguments.checkout)
    manifest_path = OUT / "manifest.json"
    if arguments.check:
        ours = json.loads(manifest_path.read_text())
        same = ours["source"]["table_sha256"] == table_sum
        print(f"web/db/kiarva holds KIARVA {ours['data_version']}; the checkout holds "
              + ("the same table." if same else f"another table (of {table_date}): KIARVA has changed."))
        sys.exit(0 if same else 1)
    if not arguments.data_version or not arguments.site_version:
        parser.error("--data-version and --site-version are needed to write the files")

    OUT.mkdir(parents=True, exist_ok=True)
    files = []
    for segment in SEGMENTS:
        text, count = fasta_of(alleles, segment)
        (OUT / f"{segment}.fasta").write_text(text)
        files.append({
            "file": f"{segment}.fasta",
            "genes": segment,
            "alleles": count,
            "sha256": hashlib.sha256(text.encode()).hexdigest(),
        })
    manifest = {
        "name": "KIARVA",
        "what": "human IGH alleles",
        "address": "https://kiarva.scilifelab.se/",
        "data_version": arguments.data_version,
        "site_version": arguments.site_version,
        "retrieved": datetime.date.today().isoformat(),
        "licence": "CC BY-NC 4.0",
        "cite": "Corcoran et al., Immunity 2026",
        "doi": "10.1016/j.immuni.2026.01.026",
        "rrid": "SCR_026682",
        "source": {
            "repository": REPOSITORY,
            "tag": git(arguments.checkout, "describe", "--tags", "--exact-match"),
            "commit": git(arguments.checkout, "rev-parse", "HEAD"),
            "table": f"{ARCHIVE}: {TABLE}",
            "table_date": table_date,
            "table_sha256": table_sum,
        },
        "files": files,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    for entry in files:
        print(f"{entry['file']}: {entry['alleles']} alleles")
    print(f"KIARVA {arguments.data_version} written to {OUT}")


if __name__ == "__main__":
    main()
