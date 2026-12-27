#!/usr/bin/env python3
"""Write the example plate of the web app (web/example/).

The donors and their reads are made up; the alleles they carry are those
of KIARVA, the alleles that come with the page (web/db/kiarva). All comes
from a fixed seed, so the files are the same on every run. The plate has
96 wells:

- 92 donors with ten V genes, two or three alleles of KIARVA per gene;
  some of those have a name that ends in _S and digits, as alleles found
  earlier and added to a database do;
- two alleles that are not in KIARVA, each one base from an allele that
  is, carried by nine and by four donors;
- genes that are inherited together: four neighbouring genes come in two
  versions of the chromosome, and the first new allele sits beside one
  allele of the gene next to it;
- eight D genes of KIARVA, each between recombination signals of its own
  that differ from the usual ones here and there, as the signals of real
  genes do;
- one D allele that is not in KIARVA, one base from an allele that is,
  carried by eleven donors. It stands between the signals of its gene:
  what makes it new is the gene, not what stands around it;
- two wells that failed (a handful of reads) and two wells left empty;
- one column of wells that was read less well than the rest.

What stands around a gene in a read (flanks, recombination signals) is
made up. The example brings no alleles of its own: its steps run on the
alleles of the page.

    python3 scripts/make-example-plate.py
"""

import gzip
import io
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "web" / "example"
KNOWN = ROOT / "web" / "db" / "kiarva"
SEED = 20261201
# The V genes of the plate with the alleles a donor may carry, the most
# common first.
V_GENES = {
    "IGHV6-1": ["IGHV6-1*01", "IGHV6-1*03"],
    "IGHV1-2": ["IGHV1-2*02", "IGHV1-2*04", "IGHV1-2*06"],
    "IGHV1-3": ["IGHV1-3*01", "IGHV1-3*02"],
    "IGHV3-11": ["IGHV3-11*01", "IGHV3-11*06"],
    "IGHV3-15": ["IGHV3-15*01", "IGHV3-15*07"],
    "IGHV1-18": ["IGHV1-18*01", "IGHV1-18*04"],
    "IGHV3-21": ["IGHV3-21*01", "IGHV3-21*01_S0945"],
    "IGHV4-34": ["IGHV4-34*01", "IGHV4-34*01_S1241"],
    "IGHV3-48": ["IGHV3-48*01", "IGHV3-48*02", "IGHV3-48*03"],
    "IGHV5-51": ["IGHV5-51*01", "IGHV5-51*03"],
}
# The alleles that are not in KIARVA: a known allele with one base
# changed (counted from 0), and the number of donors that carry it.
NEW_ALLELES = {
    "IGHV1-2": ("IGHV1-2*02", 151, 9),
    "IGHV4-34": ("IGHV4-34*01_S1241", 77, 4),
}
HEPTAMER = "CACAGTG"
FAILED_WELLS = {30, 67}       # well numbers (1-96) with almost no reads
EMPTY_WELLS = {48, 96}        # wells without a sample
POORLY_READ_COLUMN = 12       # wells of this column have lower base qualities
# Neighbouring genes that are inherited together. A chromosome carries
# either the first allele of each of these genes or, less often, the
# allele numbered here.
LINKED = {"IGHV3-11": 2, "IGHV3-15": 2, "IGHV1-18": 2, "IGHV3-21": 2}
LESS_COMMON_VERSION = 0.3     # share of chromosomes with the numbered alleles
EXCHANGED = 0.03              # how often a gene does not follow its neighbours
# The allele (gene, number) on the chromosome with the new allele of
# IGHV1-2; without that new allele it is rare.
BESIDE_THE_NEW_ALLELE = ("IGHV1-3", 2)
D_GENES = {
    "IGHD1-1": ["IGHD1-1*01"],
    "IGHD2-2": ["IGHD2-2*01", "IGHD2-2*02"],
    "IGHD2-21": ["IGHD2-21*01", "IGHD2-21*02"],
    "IGHD3-3": ["IGHD3-3*01"],
    "IGHD3-10": ["IGHD3-10*01", "IGHD3-10*03"],
    "IGHD4-23": ["IGHD4-23*01"],
    "IGHD5-12": ["IGHD5-12*01"],
    "IGHD6-13": ["IGHD6-13*01"],
}
# The recombination signals of a D gene as they stand in a read: before
# the gene a nonamer, a spacer of twelve bases and a heptamer; after it
# the same in reverse order.
SIGNALS = {"before": ("GGTTTTTGT", "CACTGTG"), "after": ("CACAGTG", "ACAAAAACC")}
SPACER = 12
# The D allele that is not in KIARVA: the allele it is one base from, the
# place of that base (counted from 0) and the number of donors with it.
NEW_D_ALLELE = ("IGHD6-13*01", 10, 11)


def known_alleles(segment):
    """The alleles of KIARVA for a kind of gene, by name."""
    alleles = {}
    name = None
    for line in (KNOWN / f"{segment}.fasta").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        elif line:
            alleles[name] = line
    return alleles


def sequence(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def substitute(bases, position, rng=None):
    other = {"A": "C", "C": "G", "G": "T", "T": "A"}
    new = other[bases[position]] if rng is None else rng.choice(
        [b for b in "ACGT" if b != bases[position]])
    return bases[:position] + new + bases[position + 1:]


def signal(rng, side):
    """The signal on one side of a D gene: near the usual one. The three
    bases of the heptamer next to the gene are always the same; elsewhere
    a base differs now and then, and the spacer is different in every
    gene."""
    def near(usual, keep, rate=0.12):
        return "".join(
            base if i in keep or rng.random() >= rate else rng.choice([b for b in "ACGT" if b != base])
            for i, base in enumerate(usual))
    spacer = sequence(rng, SPACER)
    if side == "before":
        nonamer, heptamer = SIGNALS["before"]
        return near(nonamer, {4, 5}) + spacer + near(heptamer, {4, 5, 6})
    heptamer, nonamer = SIGNALS["after"]
    return near(heptamer, {0, 1, 2}) + spacer + near(nonamer, {3, 4})


def main():
    rng = random.Random(SEED)
    # What is inherited together is drawn apart from everything else.
    inheritance = random.Random(SEED + 1)
    known_v = known_alleles("IGHV")
    known_d = known_alleles("IGHD")
    wanted = [name for names in V_GENES.values() for name in names] + [entry[0] for entry in NEW_ALLELES.values()]
    gone = [name for name in wanted if name not in known_v]
    gone += [name for names in D_GENES.values() for name in names if name not in known_d]
    if gone:
        raise SystemExit(f"not among the alleles in {KNOWN}: {', '.join(gone)}. Choose other alleles for the example.")
    genes = []
    for name, names in V_GENES.items():
        genes.append({
            "name": name,
            "alleles": [known_v[allele] for allele in names],
            # How often each allele is carried.
            "weights": [0.55, 0.3, 0.15][:len(names)],
            "before": sequence(rng, 24),
            "after": sequence(rng, 30),
        })

    # Two alleles outside KIARVA, one difference from an allele in it.
    novel = {}
    for g, gene in enumerate(genes):
        if gene["name"] in NEW_ALLELES:
            from_allele, position, carried_by = NEW_ALLELES[gene["name"]]
            changed = substitute(known_v[from_allele], position)
            assert changed not in known_v.values(), f"the new allele of {gene['name']} is an allele of KIARVA"
            novel[g] = (changed, carried_by)
    first_new = next(g for g, gene in enumerate(genes) if gene["name"] == "IGHV1-2")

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
                if well in carriers[first_new]:
                    copies[-1] = beside
            for copy in copies:
                for _ in range(max(0, round(rng.gauss(13 * depth[well], 2.5 * depth[well] ** 0.5)))):
                    bases = copy
                    quality = 38
                    if column == POORLY_READ_COLUMN:
                        quality = 24
                    if rng.random() < (0.22 if column == POORLY_READ_COLUMN else 0.07):
                        bases = substitute(bases, rng.randrange(5, len(bases) - 5), rng)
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
    for name, names in D_GENES.items():
        alleles = [known_d[allele] for allele in names]
        d_genes.append({
            "name": name,
            "alleles": alleles,
            "weights": [0.65, 0.35][:len(alleles)],
            "before": sequence(of_d, 70) + signal(of_d, "before"),
            "after": signal(of_d, "after") + sequence(of_d, 70),
        })
    # The new D allele: one base from a known one, in the place of one of
    # the two copies of its gene, between the signals of that gene.
    from_d, position, carried_by = NEW_D_ALLELE
    new_d = substitute(known_d[from_d], position)
    assert new_d not in known_d.values(), "the new D allele is an allele of KIARVA"
    gene_of_new_d = from_d.split("*")[0]
    # Carried by donors with reads enough to show an allele of so short a
    # gene on one chromosome.
    with_new_d = set(of_d.sample([w for w in donors if depth[w] >= 1.3], carried_by))
    for well in donors:
        forward, reverse = indices[well]
        column = (well - 1) % 12 + 1
        for gene in d_genes:
            copies = of_d.choices(gene["alleles"], gene["weights"], k=2)
            if gene["name"] == gene_of_new_d and well in with_new_d:
                copies[1] = new_d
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
        out.write("forward_index\treverse_index\tdonor\n")
        for well in wells:
            forward, reverse = indices[well]
            name = f"blank-{well:02d}" if well in EMPTY_WELLS else f"donor-{well:02d}"
            out.write(f"{forward}\t{reverse}\t{name}\n")

    print(f"{len(reads)} reads, {len(donors)} donors, "
          f"{sum(len(g['alleles']) for g in genes)} V and {sum(len(g['alleles']) for g in d_genes) - 1} D alleles of KIARVA")
    for path in sorted(OUT.iterdir()):
        print(f"  {path.name}: {path.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
