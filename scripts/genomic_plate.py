"""A plate of targeted genomic sequencing, made up molecule by molecule.

What makes up a read, in the order in which it happens in the laboratory:

1.  A donor has two chromosomes. Each holds the genes of a locus at their
    places in the genome (`data/genes-GRCh38.tsv.gz`), with one allele at
    each place; a gene can be missing or be there twice. In the DNA of a
    person there are no somatic mutations.
2.  The DNA in the tube is that of blood or saliva (both chromosomes as
    they were inherited), or that of a lymphoblastoid cell line: B cells,
    most or all of one clone, whose loci have been joined (`joined`). What
    lay between the joined genes is gone, and what lies within a kilobase
    behind the join may carry somatic mutations.
3.  A number of molecules is taken from the tube. Each is one stretch of
    one chromosome and holds ONE allele of the gene.
4.  They are copied (`Tube`). A copy may take up an error, which all
    copies of it carry on. Genes and alleles are not copied equally well.
    A copy left unfinished can go on at another molecule that holds the
    same bases where it ended: a chimera, the only read with parts of two
    alleles.
5.  The indices of the well are read with it; a few reads end up with
    those of another well.
6.  The read is read from either end, with errors as often as the
    qualities say (`Sequencer`).

Every read is made together with the copy of the gene it comes from, so
what the program says can be held against it: `check-genomic.py`.
"""
import bisect
import collections
import csv
import dataclasses
import gzip
import math
import pathlib

GENES = pathlib.Path(__file__).resolve().parent / "data" / "genes-GRCh38.tsv.gz"
SWAP = str.maketrans("ACGTN", "TGCAN")
BASES = "ACGT"
# How the genes of a locus are joined, and which of the steps comes first.
JOINED = {"IGH": "VDJ", "IGK": "VJ", "IGL": "VJ"}
# Where somatic mutation reaches, in bases behind the gene that was joined
# last: most of it lies within a kilobase (Heltzel and others, Journal of
# Immunology 208, 2022, doi:10.4049/jimmunol.2101002).
REACH = 1000


def reverse(bases):
    """The other strand, from its other end."""
    return bases.translate(SWAP)[::-1]


def other_base(rng, base):
    return rng.choice([b for b in BASES if b != base])


def poisson(rng, mean):
    if mean > 50:
        return max(0, round(rng.gauss(mean, mean ** 0.5)))
    limit, number, product = math.exp(-mean), 0, rng.random()
    while product > limit:
        number += 1
        product *= rng.random()
    return number


def sprinkled(rng, bases, rate):
    """`bases` with every base changed with probability `rate`."""
    number = min(poisson(rng, rate * len(bases)), len(bases))
    if not number:
        return bases
    changed = list(bases)
    for at in rng.sample(range(len(changed)), number):
        changed[at] = other_base(rng, changed[at])
    return "".join(changed)


@dataclasses.dataclass(frozen=True)
class Gene:
    """A gene at its place in the genome, as the genome has it."""
    name: str
    segment: str
    position: int
    before: str
    bases: str
    after: str


def genes_of(locus):
    """The genes of a locus, in their order on the chromosome."""
    with gzip.open(GENES, "rt") as table:
        genes = [
            Gene(row["gene"], row["segment"], int(row["position"]), row["before"], row["sequence"], row["after"])
            for row in csv.DictReader(table, delimiter="\t") if row["locus"] == locus]
    return sorted(genes, key=lambda gene: gene.position)


@dataclasses.dataclass(frozen=True)
class Copy:
    """A gene as one chromosome has it."""
    gene: Gene
    bases: str
    before: str
    after: str
    # Changed in the cells, and not inherited.
    somatic: bool = False

    @property
    def whole(self):
        return self.before + self.bases + self.after


@dataclasses.dataclass(frozen=True)
class Laboratory:
    """How the reads are made. Chosen to look like a usual run, and not
    measured on one; every figure can be made worse."""
    reads: int = 2500             # usual number of reads of a well
    wells_differ: float = 0.5     # spread of it (natural logarithm)
    genes_differ: float = 0.5     # how unequally genes are copied (likewise)
    alleles_differ: float = 0.15  # and the alleles of a gene
    molecules: int = 3000         # of each chromosome in the tube
    cycles: int = 30
    copying_errors: float = 3e-6  # per base and cycle
    chimeras: float = 0.02        # share of reads
    joined_at: int = 10           # bases two molecules share where they join
    slips: float = 2e-4           # a run read one base too long or short, for each base over 5
    hopping: float = 0.002        # share of reads with the indices of another well
    other_strand: float = 0.5     # share of reads that lie the other way
    quality: int = 37
    poor_end: int = 60            # bases before the end over which qualities fall
    foreign: float = 0.02         # share of reads that hold no gene


class Tube:
    """The molecules of one well and their copies."""

    def __init__(self, rng, laboratory, chromosomes, how_well):
        self.rng, self.lab = rng, laboratory
        self.copies = [copy for chromosome in chromosomes for copy in chromosome]
        self.weights = [how_well(copy) for copy in self.copies]
        # Where each stretch of bases stands, for what can join there.
        self.places = collections.defaultdict(list)
        for number, copy in enumerate(self.copies):
            start = len(copy.before)
            for at in range(start, start + len(copy.bases)):
                self.places[copy.whole[at - laboratory.joined_at:at]].append((number, at))
        # The errors of the first cycles are shared by many reads and are
        # kept; those of the later cycles are a read's own.
        per_molecule = laboratory.reads / max(1, laboratory.molecules * len(self.copies) / 2)
        deep = math.ceil(math.log2(max(1e-9, per_molecule)) + 3)
        self.shared_cycles = min(laboratory.cycles, 3 + max(0, deep))
        self.errors = {}

    def read(self):
        """One read: the copy it comes from, the one it was joined to (if
        it is a chimera), and its bases."""
        number = self.rng.choices(range(len(self.copies)), self.weights)[0]
        bases, partner = self.copies[number].whole, None
        if self.rng.random() < self.lab.chimeras:
            bases, partner = self.joined_to_another(number)
        for at, base in self.errors_of_a_copy(number, len(bases)):
            bases = bases[:at] + base + bases[at + 1:]
        own = self.lab.copying_errors * (self.lab.cycles - self.shared_cycles)
        return self.copies[number], partner, self.slipped(sprinkled(self.rng, bases, own))

    def joined_to_another(self, number):
        copy = self.copies[number]
        start = len(copy.before)
        at = self.rng.randrange(start + 5, start + max(6, len(copy.bases) - 5))
        same = self.places.get(copy.whole[at - self.lab.joined_at:at], [])
        others = [place for place in same if place[0] != number]
        if not others:
            return copy.whole, None
        other, there = self.rng.choice(others)
        return copy.whole[:at] + self.copies[other].whole[there:], self.copies[other]

    def errors_of_a_copy(self, number, length):
        """The errors on the way from a molecule to one of its copies: at
        every cycle one of two branches."""
        molecule, branch, found = self.rng.randrange(max(1, self.lab.molecules)), 1, []
        for _ in range(self.shared_cycles):
            branch = 2 * branch + self.rng.randrange(2)
            key = (number, molecule, branch)
            if key not in self.errors:
                self.errors[key] = [
                    (self.rng.randrange(length), self.rng.choice(BASES))
                    for _ in range(poisson(self.rng, self.lab.copying_errors * length))]
            found += [error for error in self.errors[key] if error[0] < length]
        return found

    def slipped(self, bases):
        """A long run of one base is read a base too long or too short now
        and then."""
        start = 0
        for at in range(1, len(bases) + 1):
            if at < len(bases) and bases[at] == bases[start]:
                continue
            run = at - start
            if run > 5 and self.rng.random() < self.lab.slips * (run - 5):
                longer = self.rng.random() < 0.4
                return bases[:at] + bases[start] + bases[at:] if longer else bases[:at - 1] + bases[at:]
            start = at
        return bases


class Sequencer:
    """Reads molecules off, with errors as often as the qualities say.

    The qualities come from a number of patterns that are made once for a
    length, so that a read costs a few draws and not one for every base.
    """
    PATTERNS = 64

    def __init__(self, rng, laboratory):
        self.rng, self.lab, self.made = rng, laboratory, {}

    def pattern(self, length):
        """Qualities as text, and the running sum of their chances of an
        error."""
        key = (length, self.rng.randrange(self.PATTERNS))
        if key not in self.made:
            level = self.lab.quality - (self.rng.random() < 0.1) * self.rng.randrange(12)
            text, chances, total = [], [], 0.0
            for at in range(length):
                fall = max(0, self.lab.poor_end - (length - at)) // 5
                dip = (self.rng.random() < 0.02) * self.rng.randrange(20)
                quality = max(12, level - fall - dip)
                text.append(chr(33 + quality))
                total += 10 ** (-quality / 10)
                chances.append(total)
            self.made[key] = "".join(text), chances
        return self.made[key]

    def read(self, bases):
        """The bases and qualities that are given for `bases`."""
        text, chances = self.pattern(len(bases))
        for _ in range(poisson(self.rng, chances[-1])):
            at = bisect.bisect_left(chances, self.rng.random() * chances[-1])
            bases = bases[:at] + other_base(self.rng, bases[at]) + bases[at + 1:]
        return bases, text


def joined(rng, chromosome, segments, mutated):
    """A chromosome after the genes of `segments` were joined on it.

    What lies between the genes that are joined is gone, and so are the
    two themselves for primers that lie behind a V gene or before a J
    gene. With `mutated`, what lies within reach behind the join carries
    somatic mutations at that rate, fewer with the distance.
    """
    used = [rng.choice([copy for copy in chromosome if copy.gene.segment == segment]) for segment in segments]
    first, last = used[0].gene.position, used[-1].gene.position
    left = []
    for copy in chromosome:
        behind = copy.gene.position - last
        if first <= copy.gene.position <= last:
            continue
        if mutated and 0 < behind <= REACH:
            rate = mutated * math.exp(-behind / 500)
            bases = sprinkled(rng, copy.bases, rate)
            copy = dataclasses.replace(
                copy, bases=bases, somatic=bases != copy.bases,
                before=sprinkled(rng, copy.before, rate), after=sprinkled(rng, copy.after, rate))
        left.append(copy)
    return left
