#!/usr/bin/env python3
"""Try the marks for reads of another well on made-up plates where it is
known which wells received such reads.

A plate of donors is made up over the V genes of KIARVA that have two
alleles or more: every donor has two chromosomes, wells differ in their
number of reads, genes in how well they are read. Then a share of the
reads of some wells is added to other wells, as spill-over does. `search
exact` is run on the reads, and its columns (`donor_possible_spill`,
`donor_spill_from`) are held against what was done.

    python3 scripts/check-spillover.py
    python3 scripts/check-spillover.py --seeds 1 2 3 --shares 0.05 0.1 0.2 0.4

A plate without any spill-over is tried for every seed as well: nothing
on it should be marked.
"""
import argparse
import collections
import csv
import gzip
import math
import pathlib
import random
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
KNOWN = ROOT / "web" / "db" / "kiarva" / "IGHV.fasta"
HEPTAMER = "CACAGTG"


def known_alleles():
    """The alleles of every gene with two or more."""
    genes = collections.OrderedDict()
    name = None
    for line in KNOWN.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif line and name:
            genes.setdefault(name.split("*")[0], []).append((name, line))
            name = None
    return {gene: alleles for gene, alleles in genes.items() if len(alleles) >= 2}


def poisson(rng, mean):
    if mean > 50:
        return max(0, round(rng.gauss(mean, math.sqrt(mean))))
    limit, count, product = math.exp(-mean), 0, rng.random()
    while product > limit:
        count += 1
        product *= rng.random()
    return count


def plate(seed, donors_n, genes_n, typical_reads):
    """For every donor, the reads of every allele it carries."""
    rng = random.Random(seed)
    alleles = known_alleles()
    genes = rng.sample(sorted(alleles), min(genes_n, len(alleles)))
    panel = {}
    for gene in genes:
        chosen = rng.sample(alleles[gene], min(len(alleles[gene]), rng.choice([2, 2, 3, 4])))
        # In most genes one allele is common; in some, two are.
        first = rng.choice([0.97, 0.95, 0.92, 0.9, 0.85, 0.7, 0.55])
        rest = [rng.random() for _ in chosen[1:]]
        weights = [first] + [(1 - first) * share / sum(rest) for share in rest]
        panel[gene] = {
            "alleles": chosen,
            "weights": weights,
            "read": math.exp(rng.gauss(0, 0.5)),
            # One allele in six is read far worse than the others of its gene.
            "weak": [rng.choice([1, 1, 1, 1, 1, 0.3]) for _ in chosen],
            "before": "".join(rng.choice("ACGT") for _ in range(30)),
            "after": "".join(rng.choice("ACGT") for _ in range(30)),
        }
    share_of_gene = sum(gene["read"] for gene in panel.values())
    reads = {}
    for number in range(1, donors_n + 1):
        donor = f"D{number:03d}"
        depth = typical_reads * math.exp(rng.gauss(0, 0.6))
        reads[donor] = collections.Counter()
        for gene, of in panel.items():
            pair = rng.choices(range(len(of["alleles"])), weights=of["weights"], k=2)
            per_chromosome = depth * of["read"] / share_of_gene / 2
            # A gene is read better in one well than in another,
            in_well = math.exp(rng.gauss(0, 0.3))
            for at in pair:
                # and an allele a little better or worse than another.
                reads[donor][(gene, at)] += poisson(rng, per_chromosome * in_well * of["weak"][at] * math.exp(rng.gauss(0, 0.2)))
    return panel, reads, rng


def spilled(reads, rng, wells_n, share, poor):
    """Add a share of the reads of some wells to other wells: {recipient: source}.

    With `poor`, the wells that receive reads have a fifth of their own:
    a well that was amplified poorly shows what it received all the more.
    """
    donors = sorted(reads)
    recipients = rng.sample(donors, wells_n)
    if poor:
        for recipient in recipients:
            reads[recipient] = collections.Counter({allele: sum(1 for _ in range(count) if rng.random() < 0.2) for allele, count in reads[recipient].items()})
    done = {}
    added = {donor: collections.Counter() for donor in recipients}
    for recipient in recipients:
        source = rng.choice([donor for donor in donors if donor != recipient and donor not in recipients])
        done[recipient] = source
        for allele, count in reads[source].items():
            added[recipient][allele] = sum(1 for _ in range(count) if rng.random() < share)
    for recipient, counts in added.items():
        reads[recipient].update(counts)
    return done


def written(panel, reads, path):
    """The reads as `preprocess demultiplex` writes them."""
    with gzip.open(path, "wt") as out:
        out.write("well\tcase\tname\tgenomic_sequence\texpected_errors\n")
        number = 0
        for well, donor in enumerate(sorted(reads), 1):
            for (gene, at), count in sorted(reads[donor].items()):
                of = panel[gene]
                read = f"{of['before']}{of['alleles'][at][1]}{HEPTAMER}{of['after']}"
                for _ in range(count):
                    number += 1
                    out.write(f"{well}\t{donor}\tread{number}\t{read}\t0.5\n")


def marks(table):
    """What the command said: {donor: [sources, the one that accounts for most first]}."""
    said = {}
    with gzip.open(table, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["donor_possible_spill"] == "true":
                said[row["case"]] = row["donor_spill_from"].split(";")
    return said


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--program", default=str(ROOT / "target" / "release" / "immunediscover"))
    parser.add_argument("--donors", type=int, default=94)
    parser.add_argument("--genes", type=int, default=40)
    parser.add_argument("--reads", type=float, default=4000, help="the usual number of reads of a well")
    parser.add_argument("--wells", type=int, default=3, help="wells that receive reads of another")
    parser.add_argument("--shares", type=float, nargs="+", default=[0.02, 0.05, 0.1, 0.2, 0.4], help="the share of the reads of a well that ends up in another")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    args = parser.parse_args()
    total = collections.defaultdict(collections.Counter)
    with tempfile.TemporaryDirectory() as folder:
        folder = pathlib.Path(folder)
        for seed in args.seeds:
            for share, poor in [(0.0, False)] + [(share, poor) for share in args.shares for poor in (False, True)]:
                panel, reads, rng = plate(seed, args.donors, args.genes, args.reads)
                done = spilled(reads, rng, args.wells, share, poor) if share > 0 else {}
                table, out = folder / "reads.tsv.gz", folder / "exact.tsv"
                written(panel, reads, table)
                ran = subprocess.run([args.program, "search", "exact", str(table), str(KNOWN), str(out), "--no-log", "--again"], capture_output=True, text=True)
                if ran.returncode != 0:
                    sys.exit(ran.stdout + ran.stderr)
                said = marks(folder / "exact.tsv.gz")
                counts = total[(share, poor)]
                counts["plates"] += 1
                counts["received"] += len(done)
                counts["marked right"] += sum(1 for donor in done if donor in said)
                counts["source right"] += sum(1 for donor, source in done.items() if said.get(donor, [None])[:1] == [source])
                counts["marked wrongly"] += sum(1 for donor in said if donor not in done)
    print("share of a well's reads   the well that     wells that      marked   with the right   wells marked")
    print("that ends up in another   receives them     received them            well first       that received none")
    for share, poor in sorted(total):
        counts = total[(share, poor)]
        kind = "" if share == 0 else "has few reads" if poor else "is as the others"
        print(f"{share:>10.2f}                {kind:<17} {counts['received']:>6}        {counts['marked right']:>6}      {counts['source right']:>6}           {counts['marked wrongly']:>6}   ({counts['plates']} plates)")


if __name__ == "__main__":
    main()
