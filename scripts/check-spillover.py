#!/usr/bin/env python3
"""Try the marks for reads of another well on made-up plates where it is
known which wells received such reads.

A plate of donors is made up over the V genes of KIARVA that have two
alleles or more: every donor has two chromosomes, wells differ in their
number of reads, genes in how well they are read. Then one thing or
several are done to it:

- a share of the reads of some wells is added to other wells, as
  spill-over does: to a few wells, also to wells with few reads of their
  own, and to many wells of the plate;
- a share of the reads of all wells ends up in any well of the plate, as
  when indices hop. No single well gave them, and nothing is to be marked
  for them.

`search exact` is run on the reads, and its columns
(`donor_possible_spill`, `donor_spill_from`) are held against what was
done. A plate to which nothing was done is tried for every seed as well:
nothing on it should be marked.

    python3 scripts/check-spillover.py
    python3 scripts/check-spillover.py --seeds 1 2 3 --shares 0.05 0.1 0.2 0.4 --many 45 --hopping 0.02
"""
import argparse
import collections
import csv
import dataclasses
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


@dataclasses.dataclass(frozen=True)
class Done:
    """What is done to a plate."""

    # So many wells receive this share of the reads of another well each.
    wells: int = 0
    share: float = 0.0
    # They have a fifth of their own reads left before.
    poor: bool = False
    # This share of all reads ends up in any well of the plate.
    hopping: float = 0.0

    def in_words(self):
        words = []
        if self.wells:
            words.append(f"{self.wells} wells{' with few reads' if self.poor else ''}: {self.share:.0%} of another")
        if self.hopping:
            words.append(f"{self.hopping:.1%} hopped")
        return ", ".join(words) or "nothing"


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


def some_of(rng, count, share):
    """So many of the reads when each is taken with this chance."""
    return sum(1 for _ in range(count) if rng.random() < share)


def spilled(reads, rng, done):
    """Add a share of the reads of some wells to other wells: {recipient: source}.

    Wells that are poor have a fifth of their own reads: a well that was
    amplified poorly shows what it received all the more. The wells the
    reads come from received none themselves.
    """
    donors = sorted(reads)
    recipients = rng.sample(donors, done.wells)
    if done.poor:
        for recipient in recipients:
            reads[recipient] = collections.Counter({allele: some_of(rng, count, 0.2) for allele, count in reads[recipient].items()})
    source_of = {}
    for recipient in recipients:
        source_of[recipient] = rng.choice([donor for donor in donors if donor not in recipients])
    for recipient, source in source_of.items():
        for allele, count in reads[source].items():
            reads[recipient][allele] += some_of(rng, count, done.share)
    return source_of


def hopped(reads, rng, share):
    """Take a share of the reads of every well and put each into any well."""
    donors = sorted(reads)
    moved = collections.Counter()
    for donor in donors:
        for allele, count in reads[donor].items():
            gone = some_of(rng, count, share)
            reads[donor][allele] -= gone
            moved[allele] += gone
    for allele, count in sorted(moved.items()):
        for _ in range(count):
            reads[rng.choice(donors)][allele] += 1


def written(panel, reads, path):
    """The reads as `preprocess demultiplex` writes them."""
    # The file is read once and thrown away: packed fast, not small.
    with gzip.open(path, "wt", compresslevel=1) as out:
        out.write("well\tdonor\tname\tgenomic_sequence\texpected_errors\n")
        number = 0
        for well, donor in enumerate(sorted(reads), 1):
            for (gene, at), count in sorted(reads[donor].items()):
                of = panel[gene]
                read = f"{of['before']}{of['alleles'][at][1]}{HEPTAMER}{of['after']}"
                for _ in range(count):
                    number += 1
                    out.write(f"{well}\t{donor}\tread{number}\t{read}\t0.5\n")


def marks(table):
    """What the command said: {donor: [sources, the likeliest first]}."""
    said = {}
    with gzip.open(table, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["donor_possible_spill"] == "true":
                said[row["donor"]] = row["donor_spill_from"].split(";")
    return said


def tried(args):
    """What is done to the plates of every seed, in the order of the table."""
    yield Done()
    for poor in (False, True):
        for share in args.shares:
            yield Done(wells=args.wells, share=share, poor=poor)
    for wells in args.many:
        yield Done(wells=wells, share=args.share_of_many)
    for hopping in args.hopping:
        yield Done(hopping=hopping)
        yield Done(wells=args.wells, share=args.share_of_many, hopping=hopping)


def compared(source_of, said):
    """What the command said, held against what was done, in numbers."""
    return collections.Counter({
        "plates": 1,
        "received": len(source_of),
        "marked right": sum(1 for donor in source_of if donor in said),
        "source right": sum(1 for donor, source in source_of.items() if said.get(donor, [None])[0] == source),
        "marked wrongly": sum(1 for donor in said if donor not in source_of),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--program", default=str(ROOT / "target" / "release" / "immunediscover"))
    parser.add_argument("--donors", type=int, default=94)
    parser.add_argument("--genes", type=int, default=40)
    parser.add_argument("--reads", type=float, default=4000, help="the usual number of reads of a well")
    parser.add_argument("--wells", type=int, default=3, help="wells that receive reads of another")
    parser.add_argument("--shares", type=float, nargs="*", default=[0.02, 0.05, 0.1, 0.2, 0.4], help="the share of the reads of a well that ends up in another")
    parser.add_argument("--many", type=int, nargs="*", default=[15, 30, 45], help="tried as well: so many wells that receive reads")
    parser.add_argument("--share-of-many", type=float, default=0.1, help="the share of the reads for --many and with --hopping")
    parser.add_argument("--hopping", type=float, nargs="*", default=[0.005, 0.02], help="the share of all reads that ends up in any well of the plate")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    args = parser.parse_args()
    print(f"{'what was done to the plate':<48}{'plates':>7}{'wells that':>12}{'marked':>8}{'with the right':>16}{'wells marked that':>19}")
    print(f"{'':<48}{'':>7}{'received':>12}{'':>8}{'well first':>16}{'received none':>19}")
    with tempfile.TemporaryDirectory() as folder:
        folder = pathlib.Path(folder)
        table, out = folder / "reads.tsv.gz", folder / "exact.tsv"
        for done in tried(args):
            total = collections.Counter()
            for seed in args.seeds:
                panel, reads, rng = plate(seed, args.donors, args.genes, args.reads)
                source_of = spilled(reads, rng, done)
                if done.hopping:
                    hopped(reads, rng, done.hopping)
                written(panel, reads, table)
                ran = subprocess.run([args.program, "search", "exact", str(table), str(KNOWN), str(out), "--no-log", "--again"], capture_output=True, text=True)
                if ran.returncode != 0:
                    sys.exit(ran.stdout + ran.stderr)
                total += compared(source_of, marks(folder / "exact.tsv.gz"))
            print(f"{done.in_words():<48}{total['plates']:>7}{total['received']:>12}{total['marked right']:>8}{total['source right']:>16}{total['marked wrongly']:>19}", flush=True)


if __name__ == "__main__":
    main()
