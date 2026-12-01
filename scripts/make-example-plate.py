#!/usr/bin/env python3
"""Write the example plate of the web app (web/example/).

Everything is made up: genes, alleles, donors and reads come from a fixed
seed, so the files are the same on every run. The plate has 96 wells:

- 92 donors with ten V genes, two or three known alleles per gene; one
  of the known alleles has a name that ends in _S and digits, as alleles
  found earlier and added to a database do;
- two alleles that are not in the database, carried by nine and by four
  donors;
- genes that are inherited together: four neighbouring genes come in two
  versions of the chromosome, and the first new allele sits beside one
  allele of the gene next to it;
- eight D genes with the recombination signals on both sides, one or
  two known alleles per gene, and one D gene that is not in the database
  of D alleles, carried by eleven donors;
- two wells that failed (a handful of reads) and two wells left empty;
- one column of wells that was read less well than the rest.

Beside the database (IGHV.fasta) the same alleles are written with IMGT
gaps (IGHV-gapped.fasta), by which the page marks framework and
complementarity-determining regions. The known D alleles are in
IGHD.fasta.

    python3 scripts/make-example-plate.py
"""

import gzip
import io
import random
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "web" / "example"
SEED = 20261201
GENES = [
    "IGHV1-1", "IGHV1-2", "IGHV2-1", "IGHV3-1", "IGHV3-2",
    "IGHV3-3", "IGHV4-1", "IGHV4-2", "IGHV5-1", "IGHV6-1",
]
HEPTAMER = "CACAGTG"
FAILED_WELLS = {30, 67}       # well numbers (1-96) with almost no reads
EMPTY_WELLS = {48, 96}        # wells without a sample
POORLY_READ_COLUMN = 12       # wells of this column have lower base qualities
# An allele of the database (gene, number) named like one found earlier.
NAMED_LIKE_A_FOUND_ONE = ("IGHV3-2", 2, "IGHV3-2*01_S4821")
# Neighbouring genes that are inherited together. A chromosome carries
# either the first allele of each of these genes or, less often, the
# allele numbered here.
LINKED = {"IGHV3-2": 2, "IGHV4-2": 2, "IGHV1-1": 2, "IGHV2-1": 2}
LESS_COMMON_VERSION = 0.3     # share of chromosomes with the numbered alleles
EXCHANGED = 0.03              # how often a gene does not follow its neighbours
# The allele (gene, number) on the chromosome with the new allele of
# IGHV1-2; without that new allele it is rare.
BESIDE_THE_NEW_ALLELE = ("IGHV3-3", 2)
D_GENES = [
    "IGHD1-1", "IGHD2-2", "IGHD3-3", "IGHD4-4",
    "IGHD5-5", "IGHD6-6", "IGHD1-7", "IGHD2-8",
]
# The recombination signals of a D gene as they stand in a read: before
# the gene a nonamer, a spacer of twelve bases and a heptamer; after it
# the same in reverse order.
SIGNALS = {"before": ("GGTTTTTGT", "CACTGTG"), "after": ("CACAGTG", "ACAAAAACC")}
SPACER = 12
D_CARRIERS_OF_THE_NEW_GENE = 11


def sequence(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def substitute(bases, position, rng=None):
    other = {"A": "C", "C": "G", "G": "T", "T": "A"}
    new = other[bases[position]] if rng is None else rng.choice(
        [b for b in "ACGT" if b != bases[position]])
    return bases[:position] + new + bases[position + 1:]


def signal(rng, side, usual_heptamer=False):
    """The signal on one side of a D gene: near the usual one. The three
    bases of the heptamer next to the gene are always the same; elsewhere
    a base differs now and then, and the spacer is different in every
    gene. With `usual_heptamer` the heptamer is the usual one."""
    def near(usual, keep, rate=0.12):
        return "".join(
            base if i in keep or rng.random() >= rate else rng.choice([b for b in "ACGT" if b != base])
            for i, base in enumerate(usual))
    spacer = sequence(rng, SPACER)
    rate = 0 if usual_heptamer else 0.12
    if side == "before":
        nonamer, heptamer = SIGNALS["before"]
        return near(nonamer, {4, 5}) + spacer + near(heptamer, {4, 5, 6}, rate)
    heptamer, nonamer = SIGNALS["after"]
    return near(heptamer, {0, 1, 2}, rate) + spacer + near(nonamer, {3, 4})


def main():
    rng = random.Random(SEED)
    # What is inherited together is drawn apart from everything else.
    inheritance = random.Random(SEED + 1)
    genes = []
    for name in GENES:
        first = sequence(rng, 296)
        alleles = [first]
        for _ in range(rng.choice([1, 1, 2])):
            other = first
            for position in rng.sample(range(20, 280), rng.choice([1, 2, 3])):
                other = substitute(other, position)
            alleles.append(other)
        genes.append({
            "name": name,
            "alleles": alleles,
            # How often each allele is carried.
            "weights": [0.55, 0.3, 0.15][:len(alleles)],
            "before": sequence(rng, 24),
            "after": sequence(rng, 30),
        })

    # Two alleles outside the database, one difference from a known one.
    novel = {
        1: (substitute(genes[1]["alleles"][0], 151), 9),   # IGHV1-2, nine donors
        6: (substitute(genes[6]["alleles"][1], 77), 4),    # IGHV4-1, four donors
    }

    wells = list(range(1, 97))
    donors = [w for w in wells if w not in EMPTY_WELLS]
    # How well each well amplified.
    depth = {w: (0.04 if w in FAILED_WELLS else rng.lognormvariate(0, 0.35)) for w in donors}
    # The new alleles are carried by donors with a usual number of reads.
    carriers = {}
    pool = [w for w in donors if depth[w] >= 0.9]
    for gene, (_, n) in novel.items():
        carriers[gene] = set(rng.sample(pool, n))

    indices = {}
    used = set()
    for well in wells:
        while True:
            pair = (sequence(rng, 10), sequence(rng, 10))
            if pair[0] not in used and pair[1] not in used:
                used.update(pair)
                indices[well] = pair
                break

    reads = []
    for well in donors:
        forward, reverse = indices[well]
        column = (well - 1) % 12 + 1
        # Which version of the linked genes each of the two chromosomes has.
        less_common = [inheritance.random() < LESS_COMMON_VERSION for _ in range(2)]
        for g, gene in enumerate(genes):
            copies = rng.choices(gene["alleles"], gene["weights"], k=2)
            if g in novel and well in carriers[g]:
                copies[1] = novel[g][0]
            elif rng.random() < 0.04:
                # Now and then a gene is missing on one chromosome.
                copies = copies[:1]
            if gene["name"] in LINKED:
                for c in range(len(copies)):
                    if inheritance.random() >= EXCHANGED:
                        number = LINKED[gene["name"]] if less_common[c] else 1
                        copies[c] = gene["alleles"][number - 1]
            elif gene["name"] == BESIDE_THE_NEW_ALLELE[0]:
                beside = gene["alleles"][BESIDE_THE_NEW_ALLELE[1] - 1]
                copies = [beside if inheritance.random() < EXCHANGED else gene["alleles"][0]
                          for _ in copies]
                if well in carriers[1]:
                    copies[-1] = beside
            for copy in copies:
                for _ in range(max(0, round(rng.gauss(13 * depth[well], 2.5 * depth[well] ** 0.5)))):
                    bases = copy
                    quality = 38
                    if column == POORLY_READ_COLUMN:
                        quality = 24
                    if rng.random() < (0.22 if column == POORLY_READ_COLUMN else 0.07):
                        bases = substitute(bases, rng.randrange(5, 290), rng)
                    read = f"{forward}{gene['before']}{bases}{HEPTAMER}{gene['after']}{reverse}"
                    qualities = [quality] * len(read)
                    # Qualities fall towards the end of a read.
                    for i in range(len(read) - 40, len(read)):
                        qualities[i] = max(12, quality - (i - (len(read) - 40)) // 3)
                    reads.append((read, "".join(chr(q + 33) for q in qualities)))
    # D genes: short genes between two recombination signals. Drawn
    # apart from the V genes, which stay as they are.
    of_d = random.Random(SEED + 2)
    d_genes = []
    for name in D_GENES + ["new"]:
        first = sequence(of_d, of_d.randrange(17, 32))
        alleles = [first]
        if name != "new" and of_d.random() < 0.5:
            alleles.append(substitute(first, of_d.randrange(3, len(first) - 3)))
        d_genes.append({
            "name": name,
            "alleles": alleles,
            "weights": [0.65, 0.35][:len(alleles)],
            "before": sequence(of_d, 70) + signal(of_d, "before", name == "new"),
            "after": signal(of_d, "after", name == "new") + sequence(of_d, 70),
        })
    with_new_d = set(of_d.sample([w for w in donors if depth[w] >= 0.9], D_CARRIERS_OF_THE_NEW_GENE))
    for well in donors:
        forward, reverse = indices[well]
        column = (well - 1) % 12 + 1
        for gene in d_genes:
            if gene["name"] == "new":
                copies = gene["alleles"][:1] if well in with_new_d else []
            else:
                copies = of_d.choices(gene["alleles"], gene["weights"], k=2)
            for copy in copies:
                for _ in range(max(0, round(of_d.gauss(13 * depth[well], 2.5 * depth[well] ** 0.5)))):
                    quality = 24 if column == POORLY_READ_COLUMN else 38
                    read = f"{forward}{gene['before']}{copy}{gene['after']}{reverse}"
                    if of_d.random() < (0.22 if column == POORLY_READ_COLUMN else 0.07):
                        read = substitute(read, of_d.randrange(15, len(read) - 15), of_d)
                    qualities = [quality] * len(read)
                    for i in range(len(read) - 40, len(read)):
                        qualities[i] = max(12, quality - (i - (len(read) - 40)) // 3)
                    reads.append((read, "".join(chr(q + 33) for q in qualities)))

    # A few reads that belong to no well.
    for _ in range(260):
        gene = rng.choice(genes)
        read = f"{sequence(rng, 10)}{gene['before']}{gene['alleles'][0]}{HEPTAMER}{gene['after']}{sequence(rng, 10)}"
        reads.append((read, "I" * len(read)))
    rng.shuffle(reads)

    OUT.mkdir(parents=True, exist_ok=True)
    fastq = io.BytesIO()
    with gzip.GzipFile(fileobj=fastq, mode="wb", mtime=0, compresslevel=9) as out:
        for i, (read, quality) in enumerate(reads, 1):
            out.write(f"@read{i}\n{read}\n+\n{quality}\n".encode())
    (OUT / "plate.fastq.gz").write_bytes(fastq.getvalue())

    with open(OUT / "indices.tsv", "w") as out:
        out.write("forward_index\treverse_index\tcase\n")
        for well in wells:
            forward, reverse = indices[well]
            name = f"blank-{well:02d}" if well in EMPTY_WELLS else f"donor-{well:02d}"
            out.write(f"{forward}\t{reverse}\t{name}\n")

    with open(OUT / "IGHV.fasta", "w") as out:
        for gene in genes:
            for i, allele in enumerate(gene["alleles"], 1):
                name = f"{gene['name']}*{i:02d}"
                if (gene["name"], i) == NAMED_LIKE_A_FOUND_ONE[:2]:
                    name = NAMED_LIKE_A_FOUND_ONE[2]
                out.write(f">{name}\n{allele}\n")

    with open(OUT / "IGHD.fasta", "w") as out:
        for gene in d_genes:
            if gene["name"] == "new":
                continue
            for i, allele in enumerate(gene["alleles"], 1):
                out.write(f">{gene['name']}*{i:02d}\n{allele}\n")

    # The same alleles with IMGT gaps, by which the page marks the
    # regions: every base at its IMGT position, dots where an allele has
    # no base. The layout is that of a V gene with a CDR1 of eight and a
    # CDR2 of eight amino acids.
    def with_imgt_gaps(bases):
        parts = [
            bases[0:27], "...", bases[27:75],                 # FR1, positions 1-78
            bases[75:87], "." * 12, bases[87:99],             # CDR1, 79-114
            bases[99:150],                                    # FR2, 115-165
            bases[150:162], "." * 6, bases[162:174],          # CDR2, 166-195
            bases[174:195], "...", bases[195:288],            # FR3, 196-312
            bases[288:],                                      # CDR3, from 313
        ]
        return "".join(parts)

    with open(OUT / "IGHV-gapped.fasta", "w") as out:
        for gene in genes:
            for i, allele in enumerate(gene["alleles"], 1):
                name = f"{gene['name']}*{i:02d}"
                if (gene["name"], i) == NAMED_LIKE_A_FOUND_ONE[:2]:
                    name = NAMED_LIKE_A_FOUND_ONE[2]
                out.write(f">{name}\n{with_imgt_gaps(allele)}\n")

    print(f"{len(reads)} reads, {len(donors)} donors, "
          f"{sum(len(g['alleles']) for g in genes)} database alleles")
    for path in sorted(OUT.iterdir()):
        print(f"  {path.name}: {path.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
