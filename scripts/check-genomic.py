#!/usr/bin/env python3
"""Hold the whole program against plates of genomic DNA of which it is known
what every read is.

A plate is made up over the genes of a locus as they stand in the human
genome (`genomic_plate.py` says how a read comes about): donors with two
chromosomes, alleles the database has and alleles it lacks, genes that some
chromosomes lack and one that some have twice, wells that failed. The reads
go through `preprocess demultiplex`, `discover alleles`, `analyze chimera`,
`table to-fasta`, `search exact` and `analyze genotype`, as a user would run
them, with the usual settings. What comes out is held against what was put
in: which alleles were found in which donor, which were not, what was
reported that is not there, and which genotypes are right.

    python3 scripts/check-genomic.py
    python3 scripts/check-genomic.py --kinds IGHD TRAJ --seeds 1 2 3
    python3 scripts/check-genomic.py --kinds IGHV IGHJ --cells line
    python3 scripts/check-genomic.py --kinds IGHV --chimeras 0.06 --copying-errors 1e-5
    python3 scripts/check-genomic.py --kinds IGHV TRAV --discover='--min-ratio 0.1'

A line per plate:

    found        alleles of a donor that were found, of those with reads
                 enough (20 or more without an error)
    new          the same for alleles that the database lacks
    false        sequences reported for a donor who does not have them, in the
                 table of `discover alleles` or that of `search exact`. Those
                 in the first that no second donor has do not get into the
                 database (--min-donors 2)
    genotypes    right, undecided (too few reads to say) and wrong

The database of the heavy chain is KIARVA (web/db/kiarva); that of the other
loci holds the allele of the genome and made-up ones. The exit status is 1
when a false sequence was reported, or more than one in a hundred alleles
with reads enough was missed, or as many genotypes are wrong.
"""
import argparse
import collections
import concurrent.futures
import csv
import dataclasses
import gzip
import math
import pathlib
import random
import subprocess
import sys
import tempfile

import genomic_plate as made

ROOT = pathlib.Path(__file__).resolve().parent.parent
KIARVA = ROOT / "web" / "db" / "kiarva"
# Not TRGJ: its genes 1 and 2 share an allele (TRGJ1*02 and TRGJ2*01 are one
# sequence), so no read tells whose it is.
KINDS = [
    "IGHV", "IGHD", "IGHJ", "IGKV", "IGKJ", "IGLV", "IGLJ", "TRAV", "TRAJ",
    "TRBV", "TRBD", "TRBJ", "TRDV", "TRDD", "TRDJ", "TRGV"]
# Reads without an error from which on an allele should be found.
ENOUGH = 20


@dataclasses.dataclass(frozen=True)
class Allele:
    bases: str
    # How common it is among the chromosomes, against the others.
    weight: float
    before: str
    after: str


class Population:
    """The alleles of the genes of a kind, and how chromosomes are made."""

    def __init__(self, rng, locus, segment, args):
        self.rng, self.beside = rng, args.beside
        self.genes = made.genes_of(locus)
        self.target = [gene for gene in self.genes if gene.segment == segment]
        self.known = self.database(locus, segment)
        # Genes the primers read and the database does not have.
        self.unlisted = {gene.name for gene in rng.sample(self.target, args.unlisted)} if args.unlisted else set()
        self.known = {name: bases for name, bases in self.known.items() if name.split("*")[0] not in self.unlisted}
        self.alleles = {gene.name: self.alleles_of(gene) for gene in self.genes}
        self.new = self.add_new_alleles()
        # Neighbours that some chromosomes lack, and a gene some have twice.
        at = rng.randrange(len(self.target))
        several = len(self.target) > 6
        self.lacking = {gene.name for gene in self.target[at:at + rng.choice([1, 1, 2, 4])]} if several else set()
        self.share_lacking = rng.choice([0.1, 0.3])
        self.twice = rng.choice([gene.name for gene in self.target if gene.name not in self.lacking])

    def database(self, locus, segment):
        """Known alleles, name to bases, no bases under two names."""
        if locus == "IGH":
            names, name = {}, None
            for line in (KIARVA / f"{locus}{segment}.fasta").read_text().splitlines():
                if line.startswith(">"):
                    name = line[1:].strip()
                else:
                    names[name] = names.get(name, "") + line.strip()
        else:
            names = {}
            for gene in self.target:
                names[f"{gene.name}*01"] = gene.bases
                for number in range(2, 2 + self.rng.choice([0, 1, 2, 4])):
                    changed = made.sprinkled(self.rng, gene.bases, 0.01)
                    names[f"{gene.name}*{number:02d}"] = changed
        once = {}
        for name, bases in names.items():
            once.setdefault(bases, name)
        return {name: bases for bases, name in once.items()}

    def alleles_of(self, gene):
        listed = [bases for name, bases in self.known.items() if name.split("*")[0] == gene.name]
        some = self.rng.sample(listed, min(len(listed), self.rng.choice([1, 2, 3, 4])))
        # A chromosome has bases of its own around a gene now and then;
        # the heptamer behind it stays.
        return [
            Allele(bases, self.rng.random() ** 2 + 0.03,
                   made.sprinkled(self.rng, gene.before[-self.beside:], 0.004),
                   gene.after[:7] + made.sprinkled(self.rng, gene.after[7:self.beside], 0.004))
            for bases in sorted({gene.bases, *some})]

    def add_new_alleles(self):
        """Alleles the database lacks: a base or a few from one it has."""
        new, known = set(), set(self.known.values())
        for gene in self.rng.sample(self.target, max(1, min(14, len(self.target) * 2 // 3))):
            alleles = self.alleles[gene.name]
            parent = self.rng.choice(alleles)
            bases = self.changed(parent.bases)
            if bases in known:
                continue
            share = self.rng.choice([0.05, 0.1, 0.25]) * sum(allele.weight for allele in alleles)
            alleles.append(dataclasses.replace(parent, bases=bases, weight=share))
            new.add(bases)
        return new

    def changed(self, bases):
        kind = self.rng.choice(["other"] * 6 + ["two", "four", "less 1", "less 3", "more 1", "more 3"])
        at = self.rng.randrange(len(bases) - 3)
        if kind.startswith("less"):
            return bases[:at] + bases[at + int(kind[-1]):]
        if kind.startswith("more"):
            return bases[:at] + "".join(self.rng.choice("ACGT") for _ in range(int(kind[-1]))) + bases[at:]
        changed = list(bases)
        for place in self.rng.sample(range(len(bases)), {"other": 1, "two": 2, "four": 4}[kind]):
            changed[place] = made.other_base(self.rng, changed[place])
        return "".join(changed)

    def chromosome(self):
        """One allele at each place, and nothing of another chromosome."""
        lacks = self.rng.random() < self.share_lacking
        copies = []
        for gene in self.genes:
            if lacks and gene.name in self.lacking:
                continue
            times = 2 if gene.name == self.twice and self.rng.random() < 0.15 else 1
            for _ in range(times):
                alleles = self.alleles[gene.name]
                allele = self.rng.choices(alleles, [a.weight for a in alleles])[0]
                copies.append(made.Copy(gene, allele.bases, allele.before, allele.after))
        return copies


class Plate:
    """The donors, their reads and what is true about them."""

    def __init__(self, rng, population, locus, segment, args, laboratory):
        self.rng, self.lab, self.segment = rng, laboratory, segment
        self.donors = [f"S{number:02d}" for number in range(args.donors)]
        # Per donor and gene: the alleles in the tube, and as inherited.
        self.carried = {donor: collections.defaultdict(set) for donor in self.donors}
        self.inherited = {donor: collections.defaultdict(set) for donor in self.donors}
        self.somatic = set()
        # Reads of a donor that hold an allele without an error.
        self.clean = collections.Counter()
        self.reads, self.few_reads, self.chimeras = [], set(), 0
        self.indices = self.made_up_indices(2 * args.donors)
        genes_copied = {gene.name: self.spread(laboratory.genes_differ) for gene in population.target}
        alleles_copied = collections.defaultdict(lambda: self.spread(laboratory.alleles_differ))

        def how_well(copy):
            return genes_copied[copy.gene.name] * alleles_copied[copy.gene.name, copy.bases]

        sequencer = made.Sequencer(rng, laboratory)
        for number, donor in enumerate(self.donors):
            whole = [population.chromosome(), population.chromosome()]
            cells = self.cells(whole, locus, args)
            self.note(self.inherited[donor], [whole])
            self.note(self.carried[donor], [chromosomes for _, chromosomes in cells])
            # One well stayed empty and one failed.
            reads = {5: 0, 9: laboratory.reads * 0.03}.get(number, laboratory.reads * self.spread(laboratory.wells_differ))
            if reads < 0.1 * laboratory.reads:
                self.few_reads.add(donor)
            self.sequence(number, donor, int(reads), cells, how_well, sequencer)
        # What a line changed to an allele that people have is one.
        self.somatic -= {*population.known.values(), *population.new}
        rng.shuffle(self.reads)

    def spread(self, by):
        return math.exp(self.rng.gauss(0, by))

    def made_up_indices(self, number):
        """Indices that differ in three bases or more, in either
        direction."""
        indices = []
        while len(indices) < number:
            index = "".join(self.rng.choice("ACGT") for _ in range(10))
            turned = made.reverse(index)
            if all(min(sum(a != b for a, b in zip(one, other)) for one in (index, turned)) > 2 for other in indices):
                indices.append(index)
        return indices

    def cells(self, whole, locus, args):
        """What the DNA is of: shares of cells with their chromosomes."""
        if args.cells == "blood":
            return [(1.0, whole)]
        rule = made.JOINED.get(locus)
        if rule is None:
            # A B cell leaves the loci of the T cell receptor as they are.
            return [(1.0, whole)]
        # Half of the lines come from cells that had mutated their genes.
        mutated = self.rng.uniform(0.02, 0.08) if self.rng.random() < 0.5 else 0
        one = made.joined(self.rng, whole[0], rule, mutated)
        other = whole[1]
        if self.rng.random() < 0.75:
            # The other chromosome often stops after its D and J genes.
            steps = rule[1:] if len(rule) == 3 and self.rng.random() < 0.6 else rule
            other = made.joined(self.rng, other, steps, mutated / 10)
        return [(args.clone, [one, other]), (1 - args.clone, whole)] if args.clone < 1 else [(1.0, [one, other])]

    def note(self, of_donor, cells):
        for chromosomes in cells:
            for copy in (copy for chromosome in chromosomes for copy in chromosome):
                if copy.gene.segment == self.segment:
                    of_donor[copy.gene.name].add(copy.bases)
                    if copy.somatic:
                        self.somatic.add(copy.bases)

    def sequence(self, number, donor, reads, cells, how_well, sequencer):
        tubes = []
        for share, chromosomes in cells:
            amplified = [[copy for copy in one if copy.gene.segment == self.segment] for one in chromosomes]
            tube = made.Tube(self.rng, self.lab, amplified, how_well)
            tubes.append((share * sum(tube.weights), tube))
        if not sum(mass for mass, _ in tubes):
            return
        for _ in range(reads):
            tube = self.rng.choices([tube for _, tube in tubes], [mass for mass, _ in tubes])[0]
            copy, partner, bases = tube.read()
            self.chimeras += partner is not None
            if self.rng.random() < self.lab.foreign:
                bases = "".join(self.rng.choice("ACGT") for _ in bases)
            elif partner is None and copy.bases in bases:
                self.clean[donor, copy.bases] += 1
                self.holds_one_allele(donor, copy, bases)
            well = self.rng.randrange(len(self.donors)) if self.rng.random() < self.lab.hopping else number
            bases = self.indices[well] + bases + self.indices[len(self.donors) + well]
            if self.rng.random() < self.lab.other_strand:
                bases = made.reverse(bases)
            self.reads.append(sequencer.read(bases))

    def holds_one_allele(self, donor, copy, bases):
        """A read that was not joined from two holds one allele of its
        donor, and at most others that are a part of that one. A gene of
        eight bases (TRDD1) can lie elsewhere in the read by chance."""
        start = bases.find(copy.bases)
        gene = range(start, start + len(copy.bases))
        for alleles in self.carried[donor].values():
            for other in alleles:
                at = bases.find(other, max(0, gene.start - len(other) + 1), gene.stop + len(other) - 1)
                if at >= 0 and other not in copy.bases:
                    # A base more at an edge can make a longer allele of
                    # the gene and what stands beside it.
                    assert copy.bases in other, f"two alleles in one read of {donor}: {copy.gene.name}"

    def write(self, folder, known):
        with gzip.open(folder / "plate.fastq.gz", "wt", compresslevel=1) as out:
            for number, (bases, qualities) in enumerate(self.reads):
                out.write(f"@read{number}\n{bases}\n+\n{qualities}\n")
        with open(folder / "indices.tsv", "w") as out:
            out.write("forward_index\treverse_index\tdonor\n")
            for number, donor in enumerate(self.donors):
                out.write(f"{self.indices[number]}\t{self.indices[len(self.donors) + number]}\t{donor}\n")
        with open(folder / "known.fasta", "w") as out:
            out.writelines(f">{name}\n{bases}\n" for name, bases in known.items())


def run(args, folder, segment):
    """The steps a user takes, and what the program said."""
    said = []
    for step in f"""\
preprocess demultiplex plate.fastq.gz indices.tsv reads.tsv --min-length 40
discover alleles reads.tsv.gz known.fasta new.tsv -g {segment} {args.discover}
analyze chimera new.tsv.gz chimeras.tsv
table to-fasta new.tsv.gz new.fasta --not-in known.fasta --min-donors 2
fasta merge known.fasta new.fasta all.fasta
search exact reads.tsv.gz all.fasta found.tsv -g {segment} {args.exact}
analyze genotype found.tsv.gz genotypes.tsv {args.genotype}""".splitlines():
        done = subprocess.run([args.program, "--no-log", "--no-plot", *step.split()], cwd=folder, capture_output=True, text=True)
        said.append(f"$ {step}\n{done.stdout}{done.stderr}")
        if done.returncode:
            raise SystemExit(f"{step}\nfailed:\n{done.stderr}")
    return "\n".join(said)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as table:
        return list(csv.DictReader(table, delimiter="\t"))


WORDS = {0: "without an allele", 1: "homozygous", 2: "heterozygous"}


class Judged:
    """What the program found, held against the plate."""

    def __init__(self, folder, plate, population):
        known = set(population.known.values())
        self.true = {(donor, bases): gene for donor in plate.donors if donor not in plate.few_reads
                     for gene, alleles in plate.carried[donor].items() for bases in alleles}
        everywhere = {(donor, bases) for donor in plate.donors for alleles in plate.carried[donor].values() for bases in alleles}
        # An allele found in one donor alone is left out by --min-donors 2.
        found = {(row["donor"], row["sequence"]) for row in rows(folder / "found.tsv.gz")}
        new = {(row["donor"], row["sequence"]) for row in rows(folder / "new.tsv.gz") if row["sequence"] not in known}
        listed = {bases for _, bases in new} & self.of_two_donors(new) | known
        enough = {key for key in self.true if plate.clean[key] >= ENOUGH}
        self.enough = {key for key in enough if key[1] in listed}
        self.missed = self.enough - found
        self.new_enough = {key for key in enough if key[1] in population.new}
        self.new_missed = self.new_enough - new
        said = (folder / "said.txt").read_text()
        # Where a donor has a longer or a shorter allele that the database
        # lacks, one of the database can lie in the reads in its place. The
        # program says so by the name of the allele.
        named = "".join(line for line in said.splitlines() if "in donors who may not have" in line)
        names = {(row["donor"], row["sequence"]): row["allele_name"] for row in rows(folder / "found.tsv.gz")}
        self.false = {(donor, bases) for donor, bases in (found | new) - everywhere
                      if not (names.get((donor, bases), "?") in named and self.ends_elsewhere(plate.carried[donor], bases))}
        self.genotypes, self.wrong = collections.Counter(), []
        self.hidden = 0
        for row in rows(folder / "genotypes.tsv"):
            donor, gene, called = row["donor"], row["gene"], row["genotype"]
            # A somatic variant is no allele: one line has it, and what is
            # found in one donor alone is not looked for.
            alleles = plate.carried[donor].get(gene, set()) - plate.somatic
            true = WORDS.get(len(alleles), "more than two alleles")
            verdict = "undecided" if called == "undecided" else "right" if called == true else "wrong"
            self.genotypes[verdict] += 1
            if verdict == "wrong":
                self.wrong.append(f"{donor} {gene}: {called}, truly {true}")
            self.hidden += called == "homozygous" and len(plate.inherited[donor].get(gene, ())) > 1
        self.lost_genes = "genes in a row that other donors have" in said

    @staticmethod
    def ends_elsewhere(carried, bases):
        return any(bases in allele or allele in bases for alleles in carried.values() for allele in alleles)

    @staticmethod
    def of_two_donors(new):
        donors = collections.Counter(bases for _, bases in new)
        return {bases for bases, number in donors.items() if number > 1}

    def fails(self):
        called = sum(self.genotypes.values())
        return bool(self.false) or 100 * len(self.missed) > len(self.enough) or 100 * len(self.wrong) > called


def one_plate(kind, seed, args, laboratory):
    """Make a plate, run the program on it and judge."""
    locus, segment = kind[:3], kind[3]
    rng = random.Random(f"{seed} {kind}")
    population = Population(rng, locus, segment, args)
    plate = Plate(rng, population, locus, segment, args, laboratory)
    with tempfile.TemporaryDirectory() as folder:
        folder = pathlib.Path(folder)
        if args.keep:
            folder = args.keep / f"{kind}-{seed}"
            folder.mkdir(parents=True, exist_ok=True)
        plate.write(folder, population.known)
        (folder / "said.txt").write_text(run(args, folder, segment))
        judged = Judged(folder, plate, population)
    line = (
        f"{kind}  {seed:4}  {len(plate.reads):7,}  {len(judged.enough) - len(judged.missed):5}/{len(judged.enough):<5}"
        f"  {len(judged.new_enough) - len(judged.new_missed):4}/{len(judged.new_enough):<4}  {len(judged.false):5}"
        f"  {judged.genotypes['right']:5} {judged.genotypes['undecided']:9} {judged.genotypes['wrong']:5}")
    if args.cells == "line":
        line += f"  {judged.hidden:6}  {'yes' if judged.lost_genes else 'no'}"
    details = [f"      wrong: {text}" for text in judged.wrong[:3]]
    details += [f"      false in {donor}: {bases}" for donor, bases in sorted(judged.false)[:3]]
    return "\n".join([line, *details]), judged.fails()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--program", default=ROOT / "target" / "release" / "immunediscover", type=pathlib.Path)
    parser.add_argument("--kinds", nargs="+", default=["IGHD", "IGHJ", "IGKV", "TRBV"], choices=KINDS, metavar="KIND",
                        help=f"locus and segment: {', '.join(KINDS)}")
    parser.add_argument("--seeds", nargs="+", type=int, default=[1])
    parser.add_argument("--donors", type=int, default=48)
    parser.add_argument("--cells", choices=["blood", "line"], default="blood",
                        help="blood or saliva, or lymphoblastoid cell lines")
    parser.add_argument("--clone", type=float, default=1.0, help="share of the cells of a line that are one clone")
    parser.add_argument("--unlisted", type=int, default=0,
                        help="genes on the plate that the database does not have, as pseudogenes and copies elsewhere can be")
    parser.add_argument("--beside", type=int, default=60, help="bases that the primers leave on either side of a gene (8 to 100)")
    for command in ("discover", "exact", "genotype"):
        parser.add_argument(f"--{command}", default="", metavar="OPTIONS",
                            help=f"further options for this step, in one word: --{command}='--min-ratio 0.05'")
    parser.add_argument("--jobs", type=int, default=2, help="plates at a time")
    parser.add_argument("--keep", type=pathlib.Path, help="keep the files of every plate in this folder")
    for field in dataclasses.fields(made.Laboratory):
        parser.add_argument("--" + field.name.replace("_", "-"), type=type(field.default), default=field.default)
    args = parser.parse_args()
    args.program = args.program.resolve()
    if not args.program.exists():
        raise SystemExit(f"{args.program} is not there: build it with `cargo build --release`, or name it with --program")
    laboratory = made.Laboratory(**{field.name: getattr(args, field.name) for field in dataclasses.fields(made.Laboratory)})
    head = "kind  seed    reads        found       new  false  right undecided wrong"
    print(head + ("  hidden  lost genes named" if args.cells == "line" else ""), flush=True)
    plates = [(kind, seed) for seed in args.seeds for kind in args.kinds]
    with concurrent.futures.ProcessPoolExecutor(args.jobs) as pool:
        results = [pool.submit(one_plate, kind, seed, args, laboratory) for kind, seed in plates]
        failed = 0
        for result in results:
            text, fails = result.result()
            print(text, flush=True)
            failed += fails
    if args.cells == "line":
        print("hidden: donors called homozygous for what is in the DNA who inherited two alleles")
    if failed:
        print(f"{failed} of {len(plates)} plates are not as they should be")
        sys.exit(1)


if __name__ == "__main__":
    main()
