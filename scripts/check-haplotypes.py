#!/usr/bin/env python3
"""Try `analyze haplotypes` on a made-up cohort whose chromosomes are known.

The chromosomes are mosaics of a few ancestral ones over a row of genes.
They break more often at a few places (hot spots); some lack a gene; a new
allele arises now and then; an allele of a donor is missed now and then.
The cohort is written as a table of alleles per donor, the command is run
on it, and its haplotypes and blocks are held against the true
chromosomes. What it says of a donor comes with a probability: the donors
are counted by it, and of those said to be right with nine in ten, nine in
ten have to be. The command is then run once more with the genes listed from
the other end of the locus (`--gene-order`), and what it says is held
against what it said before: the end the list begins with has to decide
nothing.

    python3 scripts/check-haplotypes.py --donors 96 --genes 14 --seeds 1 2 3 4 5 6
    python3 scripts/check-haplotypes.py --donors 300 --missed 0.05 --false 0.05

Options of the command can follow `--`:

    python3 scripts/check-haplotypes.py --seeds 1 -- --min-chromosomes 6
"""
import argparse
import collections
import csv
import pathlib
import random
import subprocess
import sys
import tempfile


def simulate(seed, donors_n, genes_n, missed, false_rate):
    """The rows of the table, the true chromosomes of every donor, and the hot spots."""
    rng = random.Random(seed)
    genes = [f"IGHV{1 + i % 7}-{2 * (genes_n - i)}" for i in range(genes_n)]
    hot = sorted(rng.sample(range(3, genes_n - 3), 5))
    ancestors = []
    for _ in range(8):
        chromosome = [rng.choices([1, 2, 3, 4], weights=[5, 3, 2, 1])[0] for _ in genes]
        for at in range(genes_n):
            if rng.random() < 0.04:
                chromosome[at] = 0  # the gene is not on this chromosome
        ancestors.append(chromosome)
    population = [list(a) for a in ancestors for _ in range(3)]
    while len(population) < 600:
        child = list(rng.choice(population))
        if rng.random() < 0.5:
            other = rng.choice(population)
            at = rng.choice(hot) if rng.random() < 0.85 else rng.randrange(1, genes_n)
            child[at:] = other[at:]
        if rng.random() < 0.05:
            child[rng.randrange(genes_n)] = rng.randrange(5, 60)  # a new allele
        population.append(child)
    donors = [(rng.choice(population), rng.choice(population)) for _ in range(donors_n)]
    # A false sequence rides with a real allele of its gene.
    rides = {(at, allele): rng.random() < false_rate for at in range(genes_n) for allele in range(1, 5)}
    name = lambda at, allele: f"{genes[at]}*{allele:02d}"
    rows, truth = [], {}
    for number, pair in enumerate(donors, 1):
        donor = f"D{number:03d}"
        truth[donor] = [[name(at, allele) if allele else "" for at, allele in enumerate(chromosome)] for chromosome in pair]
        for at in range(genes_n):
            for allele in sorted({pair[0][at], pair[1][at]} - {0}):
                if rng.random() < missed:
                    continue
                rows.append((donor, name(at, allele)))
                if rides.get((at, allele)) and rng.random() < 0.85:
                    rows.append((donor, f"{name(at, allele)}_S{1000 + at * 10 + allele}"))
    return rows, truth, genes, [genes[at] for at in hot]


def blocks_held_against(blocks, truth, genes):
    """For every support, how many blocks of the command there are and how many are real.

    A block is real when at least half as many true chromosomes carry all
    its alleles as the command says.
    """
    place = {gene: at for at, gene in enumerate(genes)}
    chromosomes = [chromosome for pair in truth.values() for chromosome in pair]
    found = collections.OrderedDict()
    for row in csv.DictReader(open(blocks), delimiter="\t"):
        block = found.setdefault((row["stretch_id"], row["block_id"]), {"chromosomes": float(row["chromosomes"]), "support": row["support"], "alleles": []})
        block["alleles"].append((place[row["gene"]], row["allele"]))
    counts = collections.Counter()
    for block in found.values():
        true = sum(1 for chromosome in chromosomes if all(chromosome[at] == allele for at, allele in block["alleles"]))
        counts[f"blocks {block['support']}"] += 1
        counts[f"blocks {block['support']} real"] += true >= 0.5 * block["chromosomes"]
    return counts


# The donors by how probable what is said of them is: the least of each group.
SURE = 0.9
CLAIMED = [(0.9995, "1.000"), (0.99, "0.99 to 1"), (SURE, "0.9 to 0.99"), (0.7, "0.7 to 0.9"), (0.5, "0.5 to 0.7"), (0.0, "under 0.5")]


def held_against(haplotypes, donors, truth, genes):
    """Counts that say how the haplotypes of the command stand to the true chromosomes."""
    place = {gene: at for at, gene in enumerate(genes)}
    stretches = collections.OrderedDict()
    for row in csv.DictReader(open(haplotypes), delimiter="\t"):
        stretch = stretches.setdefault(row["stretch_id"], {"genes": [], "found": collections.OrderedDict()})
        if row["gene"] not in stretch["genes"]:
            stretch["genes"].append(row["gene"])
        found = stretch["found"].setdefault(row["haplotype_id"], {"alleles": {}, "chromosomes": float(row["chromosomes"]), "common": row["common"] == "true", "sure": int(row["donors_sure"]), "support": row["support"]})
        found["alleles"][row["gene"]] = row["allele"]
    pairs = collections.defaultdict(dict)
    for row in csv.DictReader(open(donors), delimiter="\t"):
        pairs[row["stretch_id"]][row["donor"]] = (row["haplotype_a"], row["haplotype_b"], float(row["probability"]))
    counts = collections.Counter()
    starts = []
    for stretch_id, stretch in stretches.items():
        if stretch_id != "1":
            starts.append(stretch["genes"][0])
        if len(stretch["genes"]) < 2:
            continue
        of = lambda chromosome: tuple(chromosome[place[gene]] for gene in stretch["genes"])
        true = collections.Counter(of(chromosome) for pair in truth.values() for chromosome in pair)
        said = {tuple(found["alleles"][gene] for gene in stretch["genes"]): found for found in stretch["found"].values()}
        for alleles, found in said.items():
            if not found["common"]:
                continue
            real = true.get(alleles, 0) >= 1
            counts["common"] += 1
            counts["common real"] += real
            many = "8+" if found["chromosomes"] >= 8 else "under 8"
            counts[f"on {many}"] += 1
            counts[f"on {many} real"] += real
            counts[f"haplotypes {found['support']}"] += 1
            counts[f"haplotypes {found['support']} real"] += real
        worth = [alleles for alleles, chromosomes in true.items() if chromosomes >= 3]
        counts["true"] += len(worth)
        counts["true found"] += sum(1 for alleles in worth if alleles in said and said[alleles]["common"])
        by_id = {found_id: tuple(found["alleles"][gene] for gene in stretch["genes"]) for found_id, found in stretch["found"].items()}
        for donor, pair in truth.items():
            *carried, probability = pairs[stretch_id][donor]
            right = sorted(by_id[x] for x in carried) == sorted(of(chromosome) for chromosome in pair)
            claimed = next(name for least, name in CLAIMED if probability >= least)
            for group in ["donors", f"donors at {claimed}"] + ["donors sure"] * (probability >= SURE):
                counts[group] += 1
                counts[f"{group} right"] += right
                counts[f"{group} said to be right"] += probability
    return counts, starts


def said(haplotypes, donors, blocks):
    """What a run says, without what follows the order in which the genes are listed.

    Stretches are known by their genes and haplotypes and blocks by their
    alleles, not by their numbers.
    """
    genes_of, alleles_of, about = {}, {}, {}
    for row in csv.DictReader(open(haplotypes), delimiter="\t"):
        key = (row["stretch_id"], row["haplotype_id"])
        genes_of.setdefault(row["stretch_id"], set()).add(row["gene"])
        alleles_of.setdefault(key, set()).add((row["gene"], row["allele"]))
        about[key] = tuple(row[column] for column in ("chromosomes", "frequency", "donors", "donors_sure", "support", "common"))
    stretch = lambda number: frozenset(genes_of[number])
    found = {(stretch(key[0]), frozenset(alleles_of[key]), numbers) for key, numbers in about.items()}
    pairs = {
        (row["donor"], stretch(row["stretch_id"]), frozenset(frozenset(alleles_of[(row["stretch_id"], row[column])]) for column in ("haplotype_a", "haplotype_b")), row["probability"])
        for row in csv.DictReader(open(donors), delimiter="\t")
    }
    alleles_in, numbers_of = collections.defaultdict(set), {}
    for row in csv.DictReader(open(blocks), delimiter="\t"):
        key = (row["stretch_id"], row["block_id"])
        alleles_in[key].add((row["gene"], row["allele"]))
        numbers_of[key] = (row["chromosomes"], row["donors_sure"], row["support"])
    return found, pairs, {(stretch(key[0]), frozenset(alleles), numbers_of[key]) for key, alleles in alleles_in.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--program", default="target/release/immunediscover")
    parser.add_argument("--donors", type=int, default=96)
    parser.add_argument("--genes", type=int, default=40)
    parser.add_argument("--missed", type=float, default=0.03, help="the chance that an allele of a donor is not seen")
    parser.add_argument("--false", type=float, default=0.0, dest="false_rate", help="the share of alleles that a false sequence rides with")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("options", nargs="*", help="options for the command, after --")
    args = parser.parse_args()
    total = collections.Counter()
    with tempfile.TemporaryDirectory() as folder:
        folder = pathlib.Path(folder)
        for seed in args.seeds:
            rows, truth, genes, hot = simulate(seed, args.donors, args.genes, args.missed, args.false_rate)
            table = folder / f"cohort{seed}.tsv"
            table.write_text("donor\tallele_name\n" + "".join(f"{donor}\t{allele}\n" for donor, allele in rows))
            out, donors, blocks = folder / f"haplotypes{seed}.tsv", folder / f"donors{seed}.tsv", folder / f"blocks{seed}.tsv"
            ran = subprocess.run([args.program, "analyze", "haplotypes", str(table), str(out), "--donors-output", str(donors), "--blocks-output", str(blocks), "--no-log", *args.options], capture_output=True, text=True)
            if ran.returncode != 0:
                sys.exit(ran.stdout + ran.stderr)
            # Once more, with the genes listed from the other end of the locus.
            order = folder / f"order{seed}.txt"
            order.write_text("".join(f"{gene}\n" for gene in reversed(genes)))
            turned = [folder / f"{name}{seed}.turned.tsv" for name in ("haplotypes", "donors", "blocks")]
            ran = subprocess.run([args.program, "analyze", "haplotypes", str(table), str(turned[0]), "--donors-output", str(turned[1]), "--blocks-output", str(turned[2]), "--gene-order", str(order), "--no-log", *args.options], capture_output=True, text=True)
            if ran.returncode != 0:
                sys.exit(ran.stdout + ran.stderr)
            total["cohorts"] += 1
            total["cohorts the same from the other end"] += said(out, donors, blocks) == said(*turned)
            counts, starts = held_against(out, donors, truth, genes)
            total.update(counts)
            total.update(blocks_held_against(blocks, truth, genes))
            total["cuts"] += len(starts)
            total["cuts at hot spots"] += sum(1 for gene in starts if gene in hot)
            total["hot spots"] += len(hot)
            print(f"seed {seed}: the chromosomes break most often before {', '.join(hot)}; stretches begin at {', '.join(starts) or 'no gene but the first'}")
    share = lambda part, whole: f"{total[part]} of {total[whole]}" + (f" ({total[part] / total[whole]:.0%})" if total[whole] else "")
    print(f"""
Blocks that are real, by their support
  strong:    {share('blocks strong real', 'blocks strong')}
  moderate:  {share('blocks moderate real', 'blocks moderate')}
  weak:      {share('blocks weak real', 'blocks weak')}
Haplotypes written as common that are real:  {share('common real', 'common')}
  with strong support:                       {share('haplotypes strong real', 'haplotypes strong')}
  with moderate support:                     {share('haplotypes moderate real', 'haplotypes moderate')}
  with weak support:                         {share('haplotypes weak real', 'haplotypes weak')}
  on 8 chromosomes or more:                  {share('on 8+ real', 'on 8+')}
  on fewer:                                  {share('on under 8 real', 'on under 8')}
True haplotypes on 3 chromosomes or more that were found: {share('true found', 'true')}
Donors with both haplotypes of a stretch right:           {share('donors right', 'donors')}
  of those said to be, with a probability of 0.9 or more: {share('donors sure right', 'donors sure')}
Stretches that begin where the chromosomes break most:    {share('cuts at hot spots', 'cuts')} (there are {total['hot spots']} such places)
Cohorts that give the same with the genes listed from the other end of the locus: {share('cohorts the same from the other end', 'cohorts')}

Donors by how probable what is said of them is, how many of them are right,
and how many should be by these probabilities""")
    for _, name in CLAIMED:
        group = f"donors at {name}"
        print(f"  {name + ':':<13}{share(group + ' right', group)}, {total[group + ' said to be right']:.0f} by what is said")


if __name__ == "__main__":
    main()
