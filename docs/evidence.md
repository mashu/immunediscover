# Evidence columns

`discover alleles` and `discover dgenes` report every sequence that passes the read-count
thresholds. A count alone is hard to judge: 40 reads are a lot for a gene
that amplifies poorly in a donor with little DNA, and very little for a
gene that amplifies well in a deep donor. The evidence columns put every
reported sequence on a common scale and say what the rest of the plate
knows about it.

`search exact` and `search heptamer` give four of them (`copies`,
`donors_seen`, `carriers`, `segregates`): they follow the alleles of the
database and do not see the artifacts around them, which the other
columns are learned from. The columns mean the same in every table
([Columns of the result tables](columns.md#evidence)).

## What they measure

The `evidence` column measures one thing: whether a sequence is present in
a donor's DNA in a real amount, or is an artifact (a PCR or sequencing
error, a chimera) of something else in the well.

It does not establish which gene a real sequence belongs to. A sequence
from another locus or a pseudogene is real DNA and gets strong evidence.
The other columns are there for that decision: the distance to the
database, the number of donors, the number of copies and whether the
sequence segregates.

## The columns

| Column | What it tells you |
|---|---|
| `db_distance` | Differences (substitutions, insertions, deletions) from the nearest database allele. 0 is a known allele (or a sequence that has bases where the allele has `N`: it then has a name of its own). Most new alleles are 1 to 3 differences away; a sequence 5 or 10 away is more often another gene. |
| `copies` | How many copies of the sequence the donor holds, estimated from the reads. About 1 for an allele on one chromosome, about 2 for an allele on both. Far below 1 for artifacts. Above 2 when the sequence sits in more than two places in the genome. Empty where the plate cannot say what one copy of the gene gives in this well: fewer than three genes with reads in the well, fewer than three donors with reads of the gene, or fewer than 5 reads expected for one copy ([details](#1-from-reads-to-copies)). |
| `evidence` | How unlikely it is that the sequence is an artifact. Read it as "1 in 10 to the power of evidence": **1** means about one in ten sequences like this one is an artifact, **2** one in a hundred, **3** one in a thousand. **0** means artifacts are as common as real sequences at this amount. Empty when one copy of the gene would give fewer than 20 reads in the well. |
| `relation` | What the sequence could be an artifact of, in this donor: `1 difference`, `2 differences`, `3 differences` or `4+ differences` from a more abundant sequence of the same gene, a `join of two` of them, or `top of gene` when nothing in the gene is more abundant. [How it is judged](#the-relation-and-what-counts-as-a-join-of-two). |
| `donors_seen` | Donors on the plate in which the sequence was seen at all, even as a single read. |
| `carriers` | Donors on the plate holding at least a quarter of a copy of it. A donor whose wells have too few reads for `copies` is not counted. |
| `segregates` | `true` when some donors carry the sequence and others do not, as alleles do. `false` when it does not: nearly every donor (90 % or more of those with a well deep enough to tell a copy of its gene) carries it, or it follows a more abundant sequence wherever that is. [The rule](#when-a-sequence-does-not-segregate). Empty when the run has fewer than 10 such donors: of fewer, nine in ten are all of them. A sequence with `false` is not a chance artifact, and is not shown to be an allele of this gene either: think of another locus, a duplicated gene or a systematic artifact. |
| `usual_parent_ratio` | For a sequence that most donors show: its usual amount relative to the more abundant sequence it resembles (0.01 = 1 %), the highest share of that sequence that more than half of the other donors with 20 reads of it reach. Empty when no more than half of those donors show the sequence, or when fewer than three other donors have 20 reads of the sequence it resembles. |

### Wells and donors

Most plates have every donor in one well, and then a well and a donor
are the same thing. Where the index sheet names a donor for two wells,
the columns divide as follows.

- **Amounts are those of the well.** `copies`, `evidence`, `relation`
  and `usual_parent_ratio` are worked out for the well of the row: its
  reads, its amount of DNA, the sequences beside it there. Two wells of
  a donor are two measurements of the same donor.
- **Donors are counted once.** `donors_seen` and `carriers` count
  donors, by their name in `donor`, and `segregates` is decided on them.
  A donor is seen with a sequence, or carries it, when one of its wells
  does. A sequence that only the two wells of one donor hold is seen in
  one donor and carried by one: nothing another donor confirms.
- **A donor is not compared with itself.** Where a sequence is held
  against what the other donors show (its usual share of the sequence
  it resembles, and whether another donor carries it), the other well
  of the same donor is not another donor.

### Reading a row

| allele_name | count | db_distance | copies | evidence | relation | donors_seen | carriers | segregates |
|---|---|---|---|---|---|---|---|---|
| IGHV1-69*01_S1234 | 163 | 1 | 1.05 | 2.4 | 1 difference | 6 | 5 | true |
| IGHV3-15*01_S5678 | 648 | 11 | 9.8 | 6.4 | top of gene | 95 | 95 | false |
| IGHV2-26*02_S9012 | 19 | 1 | 0.33 | 0 | 1 difference | 2 | 1 | true |

Made-up values for three typical cases.

- **First row.** One copy, one difference from the database, evidence 2.4
  (fewer than one in a hundred such sequences is an artifact), carried by
  5 donors and absent from the others. This is what a new allele looks
  like.
- **Second row.** Very strong evidence that the molecule is real, but it
  is 11 differences from the database, every donor has it, and it comes
  in about ten copies. It is real DNA and almost certainly not an allele
  of IGHV3-15.
- **Third row.** A third of a copy and evidence 0: at this amount the
  plate has as many artifacts as real sequences. The call may still be
  right (a gene present in several copies gives less than a full "copy"
  per allele), but the reads cannot support it. Look for it in other
  plates.

### The relation, and what counts as a join of two

The relation is worked out in every donor on its own. A sequence is held
against the sequences of the same gene with more reads in that donor, up
to the eight most abundant:

- The nearest of them decides between `1 difference`, `2 differences`,
  `3 differences` and `4+ differences`. With none more abundant the
  sequence is `top of gene`.
- It is a `join of two` when it is the beginning of one of them joined to
  the end of another: read from the first base it is, base for base, the
  one sequence, and read from the last base backwards it is the other,
  and the two stretches meet or overlap. `join of two` takes the place of
  the number of differences. The two may be of different lengths, and
  the sequence of a third: alleles of a gene with a base more or less
  are joined like any others. A sequence that is its own beginning and
  end in a single one of them, with a stretch left out or repeated
  between, is a copy of that one with an error and no join.

A join of two is what a chimera looks like: a copy of one allele that
was finished on another while the DNA was amplified. A real allele that
combines the bases of two others looks the same. The relation only says
how the sequence is built. Whether it is a chimera is answered by a
command of its own, [`analyze chimera`](commands.md#analyze-chimera),
from the donors that have the sequence, from its reads and from its
bases.

### When a sequence does not segregate

An allele is carried by some donors and not by others, and whether a
donor carries it has nothing to do with the other sequences of the gene.
`segregates` is `false` when the donors show one of two other pictures:

- **Nearly every donor carries it.** At least 90 % of the donors hold a
  quarter of a copy or more. A sequence of another locus that the
  search gave to the gene does this, and so does a gene that is there
  twice. An allele does it only when it is very common: one with a
  share of 0.7 of the chromosomes is carried by 91 % of the donors. Its
  `copies` tell: about 1 in some donors and 2 in others, where a
  sequence of another locus has the same number in all. The donors are
  those that can be told to carry the sequence or not: those with a well
  deep enough to say what one copy of its gene gives there. A donor
  whose wells are too shallow for that is not counted in `carriers`, and
  is not one of the donors the 90 % are taken of. Of a gene that
  amplifies poorly these are fewer donors than of the others.
- **It follows a more abundant sequence.** The sequence it resembles
  most in the well (its `relation`) is taken, and two things are asked
  of the other donors. Of those with at least 20 reads of that sequence,
  do 90 % or more show the sequence at the same share of it as here
  (within a factor of three)? And of those that carry the sequence
  itself, do 90 % or more hold the other one as well? With both, the
  sequence is there wherever the other is, in a fixed proportion, and
  nowhere else: what a copy with a recurring error looks like, or a
  second copy of the gene beside the first.

Both pictures are asked only where at least ten donors can be told to
carry a sequence of the gene or not; with fewer, `segregates` is empty.
Ten is the smallest number of donors of which nine in ten are not all
of them, so that a single donor without the sequence makes a
difference. The second picture needs, besides, three other donors with
at least 20 reads of the other sequence; with fewer it says nothing,
and the sequence is `true`. On a plate of ten donors or more, a
sequence that is always found at half the reads of one rare allele, in
the four donors that carry that allele, is `false`: it is real, but it
is not shown to be an allele of its own, because nothing separates it
from the allele it goes with. A sequence that some donors carry
without the other one is `true`, however steady its share is where
both are found.

### Strength of evidence

| evidence | meaning |
|---|---|
| 2 or more | strong: artifact unlikely |
| 1 to 2 | moderate |
| above 0, below 1 | weak |
| 0 | none: indistinguishable from the artifacts of the plate |
| empty | not judged: fewer than 20 reads expected per copy of this gene in this well |

!!! warning "Evidence is about artifacts, not about genes"
    Evidence says nothing about which gene a sequence belongs to. Always
    read it together with `db_distance`, `copies` and `segregates`.

## How it is computed

The evidence comes from three models, each fitted to the plate being
analysed. Nothing is trained in advance and no reference data are used.
All sequences of the run enter the fit, including those the count
thresholds remove: they show what the artifacts of the plate look like.

### 1. From reads to copies

The library is made from genomic DNA, so every gene is present in the
same number of copies in every cell, whatever the cell does. The number
of reads of a gene in a donor then depends on only three things:

```
reads = amount of DNA of the donor  x  efficiency of the primers for the gene  x  copies
```

The first factor is one number per well, the second one number per gene.
Both are estimated from the whole plate, on the logarithm of the reads,
as medians: the depth of a well is the level that at least half of its
genes reach, and the efficiency of a gene the level that at least half
of the donors holding it reach (a donor counts once, however many wells
it has). A gene that is deleted or duplicated in a few donors does not
move them. Where half of the values stand at one level and half at
another, the higher is taken: a donor lacks a gene on one
chromosome far more often than it holds it twice on both. That usual
level is two copies of most genes; [when it is another
number](#a-gene-that-many-chromosomes-lack), the donors show it. Dividing a
sequence's reads by "DNA amount x primer efficiency" leaves its number
of copies.

Details that matter:

- The reads of a gene are those of its **alleles**: the database
  alleles, and the sequences outside the database that take their place
  ([below](#alleles-that-are-not-in-the-database)), each with at least a
  fifth of the reads of the gene's best sequence in the well. An abundant
  sequence of another locus that the search assigned to the gene is no
  allele of it and cannot distort the gene's unit.
- A gene has **two copies** at its usual level unless the donors show
  otherwise: one, where [many chromosomes lack
  it](#a-gene-that-many-chromosomes-lack), or more. A donor
  shows more when it holds two or more database alleles of the gene and
  the smallest has clearly less than half of their reads: 40 % or less,
  and so far below half that a fair split of the reads gives so few less
  than once in a hundred times. Its reads are then taken for one copy,
  and all over the smallest say how many copies the donor shows. The
  gene has more than two copies only if more than half of the donors
  holding it show more, and at least five donors do: fewer can be a
  family, or the wells of one control. A donor counts once, however
  many wells it has. The copies of the gene are then the middle of what
  its donors show, rounded and at most 8 (IGHV1-69, IGHV3-30 and the
  like have three or four), and one copy is a third or a quarter of its
  reads. This estimate cannot tell an extra copy from an allele that
  amplifies poorly; it errs towards giving sequences more copies, never
  fewer. It is therefore asked of the database alleles only. A sequence
  outside the database adds to the reads of its gene, but does not make
  the gene one of three or four copies: a new allele with 0.4 of the
  reads of the allele beside it has `copies` of 0.4, and the allele
  beside it keeps 1. This holds while half of the donors or fewer
  carry that allele; what happens beyond is said
  [below](#alleles-that-are-not-in-the-database).
- **Every well and gene with reads enters the fit**, however few reads
  it has. A fit that kept only the cells above a number of reads would
  keep, of a shallow well or a weakly amplified gene, the cells that
  chance lifted over the line, and would take their level for the usual
  one. Single rows of a shallow well scatter as their reads do: two
  copies at 7.5 reads per copy are 15 reads, give or take 4, and
  `copies` is 2, give or take 0.5.
- **A median needs a majority.** The depth of a well is told by three
  genes with reads or more, the efficiency of a gene by three donors
  with reads of it or more; with fewer, one odd value would be the
  median. Where the plate does not tell, or where one copy is expected
  to give fewer than 5 reads, `copies` is empty. From five reads on, a
  copy gives no read at all in fewer than one well in a hundred, and one
  stray read is a fifth of a copy. Nothing is assumed about the donor
  instead: a few stray reads in a nearly empty well are no measure of a
  copy, and no donor is counted as a carrier on them. The run says how
  many wells have no `copies` in any row. `carriers` can then be
  smaller than `donors_seen` for a sequence that every one of those
  donors holds: they were not measured.
- **A run with reads of one or two genes has no `copies`.** One gene
  does not say how deep a well is: whatever a donor holds of it would
  be two copies. With two, one copy of the one and two of the other
  would be 1.41 and 2.83. The run says so once, and `copies`,
  `evidence` and `segregates` are empty in every row. Search for three
  genes or more together.
- Where one copy would give fewer than 20 reads, `evidence` is left empty:
  a few stray reads would already look like a copy.

#### A gene that many chromosomes lack

Several genes of the immunoglobulin loci are missing on many
chromosomes. When more than a third lack a gene, most of the donors who
hold it hold it once, and the usual level of its reads is one copy.
Taken for two, it would double every number of the gene: 2 for an allele
on one chromosome, 4 for a donor with the gene on both.

The donors tell the two cases apart. With a share q of the chromosomes
without the gene, q² of the donors have no reads of it, 2q(1 − q) hold
one copy and (1 − q)² hold two, with twice the reads. If the usual level
is one copy, some donors stand at twice that level and some have no
reads at all; if it is two, some may stand at half of it, and few lack
the gene. A donor with two alleles of the gene holds two copies in
either case. Both accounts are fitted to the donors, each with the share
q and the exact level that suit it best, and the usual level is taken
for one copy only where that explains the donors twenty times better.
Otherwise it is two.

How often the usual level was taken for one copy, on simulated cohorts
with 60 reads per copy:

| Chromosomes without the gene | 12 donors | 24 donors | 48 donors | 96 donors |
|---|---|---|---|---|
| 10 % or fewer | never | never | never | – |
| 20 % | 1.5 % | 0.2 % | never | – |
| 40 % | 17 % | 22 % | 33 % | 42 % |
| 50 % | 21 % | 42 % | 72 % | 84 % |
| 60 % | 24 % | 56 % | 89 % | 98 % |
| 70 % | 27 % | 65 % | 94 % | all |

The first two rows would be mistakes, and there are next to none. The
others show what a small run cannot tell: there the gene keeps the unit
of two copies, and its `copies` come out up to twice too high. The same reading helps where the common allele of a gene is
[not in the database](#alleles-that-are-not-in-the-database) and is not
recognised: a chromosome that carries it shows no counted allele, like
one without the gene. What cannot be told from a missing gene is an
allele that most donors carry and that amplifies at a third of the
others or less.

`ki-check --evidence` lists the genes whose usual level is one copy.

#### Alleles that are not in the database

If the reads of a gene were taken from its database alleles alone, a
gene whose common allele the database lacks would be measured wrongly.
The donors with two copies of the missing allele show no database allele
and say nothing; those with one copy of it show half the reads; and the
gene's unit, fitted to them, comes out at half its size. Every sequence
of the gene would then have twice its copies: 4 for a donor with the
allele on both chromosomes, 2 and 2 for a donor with two alleles.

So the alleles of a gene are found before its unit is. A chromosome
carries one allele of a gene. A donor who holds an allele that the
database lacks therefore holds fewer reads of the known alleles: none
where both chromosomes carry it, half where one does. Across the plate,
the reads of such a sequence go up where the reads of the known alleles
go down. This is asked of every sequence outside the database that is a
main sequence of its gene (at least a fifth of the gene's best) in three
donors or more:

1. A first fit, on the database alleles alone, says how many reads one
   copy of the gene gives in each well. It is used only to put wells
   with many and with few reads on one scale. Both the reads of the
   sequence and the reads of the alleles counted so far are divided by
   it. A well in which it tells nothing (as above) takes no part.
2. Over the donors, the two are compared by rank (Spearman's
   correlation; the wells of a donor are one point, their mean). The
   sequence counts as an allele when it is clearly the mirror image of
   the alleles counted so far: three standard errors below no relation.
   Donors with the same reads at the same depth are equal in rank.
   Ten donors are the fewest that can reach this at all, and only as a
   perfect mirror image. In practice it takes more. The numbers that
   follow are from simulated plates on which the test decides: more
   donors hold one copy of the gene's known alleles than two, so the
   unit fitted to the known alleles alone is half its size. With one
   such allele that some donors hold on both chromosomes, the `copies`
   of the gene came out right (the middle of them within about a fifth
   of the true number) on 1 of 10 plates with 10 donors, on 2 of 34
   with 12, on 6 of 10 with 14, on 28 of 37 with 16, on all 10 with 20,
   on 40 of 45 with 24 and on all 33 with 48. It takes more still
   where the donors are of two kinds only: when every carrier
   holds the sequence beside a known allele, the order of the donors
   within each kind is chance and the relation by rank is weaker. On
   such plates 24 donors or fewer were too few on all 25, 48 were
   enough on 9 of 10, and 96 on all 10. Where the test does not pass,
   only the database alleles count, and the gene is measured as
   described above: its sequences have too many copies, up to twice
   their number. A plate on
   which more donors hold two copies of the known alleles than one does
   not depend on the test: there the unit is right from the known
   alleles alone.
3. Sequences are tried with the most reads first, and one that counts
   joins the alleles the next is compared with. Two alleles outside the
   database hide each other (a donor without a known allele may hold
   either), so those that lean the right way without passing alone are
   tried once more together. On simulated plates this was enough where
   a quarter of the donors held two such alleles and no known one (all
   30 plates with 24, 48 and 96 donors), and not where 10 of 24 donors
   did (3 of 10 plates).
4. The gene's unit is fitted again, on the database alleles and the
   sequences that count with them.

The test does not use the copies of the sequence, which is what it helps
to work out, and it does not decide whether a sequence is real. It only
decides whose reads make up the two copies of the gene. Other sequences
give other answers: a sequence of another locus is there whatever
alleles the donor holds (no relation), and a copy with an error rises
and falls with the sequence it was copied from (a relation the other
way). Neither is counted.

The second fit takes the alleles of a gene to amplify alike. An allele
that amplifies worse than the alleles beside it (a variant under a
primer, say) gives its carriers fewer reads of the gene than two copies
should. While half of the donors or fewer carry it, the unit is that
of the other donors, and every number is right: 1 for the allele beside
it, and 0.4 for a sequence with 0.4 of that allele's reads. Where more
than half of the donors carry it, the unit is theirs, and all `copies`
of the gene come out too high, by up to 2 / (1 + share): 1.2 where 1 is
right for an allele at 0.7 of the reads of the allele beside it, 1.5 at
0.3. The unit is that of most donors; the program does not ask under
which unit the known alleles would come out at whole numbers of copies.

### 2. How often do artifacts reach this amount?

Artifacts arise by chance, in one donor at a time, as copies of
something more abundant in the same well, and nearly all of them stay
far below one copy. Two questions are asked of a sequence, and both are
answered by the plate itself.

**Do errors of single reads account for it?** Every read of a more
abundant sequence of the gene in the well can be miscopied into this
one, late in the amplification or in the sequencer. Such errors come
one read at a time: one read, sometimes two, and never a share of the
sequence they come from.

1. How often a read turns into one particular other sequence is
   measured for every `relation` (`1 difference` to `4+ differences`,
   `join of two`): on the sequences below a fifth of a copy that no
   other donor carries, held against the sequence their relation names.
   The rate is the one under which as many of them are expected to have
   two reads or more as do (half a sequence added, as below). A table
   without sequences of a single read below a fifth of a copy (cut at a
   number of reads) shows no such errors, and none is assumed.
2. The share of a sequence that these errors explain is the number of
   the plate's error sequences expected to reach its reads, at most 1.
   Every more abundant sequence of the gene in the well (up to eight) is
   asked, with the rate of its own number of differences, and for a
   `join of two` the two it is joined from; the one that explains most
   counts.

A sequence with as many reads as the one beside it, or half as many, is
not explained at all. The two alleles of a donor are judged alike,
whichever drew a few reads more, although the one is `top of gene` and
the other `1 difference` from it.

**How often do the other artifacts reach this amount?** What errors of
single reads do not explain is judged against the artifacts of the
plate that they do not explain either: chimeras, errors copied on from
an early cycle, reads of another well.

1. Below a fifth of a copy the sequences of a plate are artifacts, a few
   exceptions aside. Those that no other donor carries are counted in
   two ranges (0.02 to 0.063 and 0.063 to 0.2 copies), each with the
   share that errors of single reads leave unexplained. All relations
   are counted together: how far the relation matters is already in the
   share explained.
2. Artifacts thin out quickly with amount. The drop from the lower range
   to the upper one is continued upwards (a power-law tail, the usual way
   to extend the far end of a distribution). This gives the number of
   artifacts expected around any amount.
3. That expected number, divided by the number of sequences seen around
   the same amount (again each with the share left unexplained), is the
   expected share of artifacts among them: a local false discovery rate.
   Around an amount means half a decade to either side, and a sequence
   counts less the further it lies from the amount asked about, so that
   no sequence makes the rate jump by coming into range.

```
evidence = -log10( explained + (1 - explained) x artifacts expected around this amount / sequences seen around this amount )
```

Safeguards:

- A sequence that no other donor carries is compared with such
  sequences only. One that other donors also carry is compared with
  all, which is the generous side: chance artifacts do not repeat
  across donors, so carried-by-several is itself evidence.
- More copies never give weaker evidence than fewer. A sequence takes
  the lowest share of artifacts found at its amount or below it, and
  more reads beside the same sequences lower the share that errors of
  single reads explain.
- The drop per range is kept between 2-fold and 20-fold, and half an
  artifact is added to every count. Where errors of single reads leave
  fewer than 20 artifacts in the two ranges, the drop is measured on all
  artifacts there; where the plate has fewer than 20 altogether, it is
  the drop that copying by doubling gives: every cycle doubles the
  molecules, so an error made a cycle later ends up with half the share,
  and the artifacts thin out by the square root of ten (3.2-fold) per
  range. With no artifacts to learn from, the evidence stays modest
  instead of becoming certain.
- Database alleles, sequences that do not segregate and sequences that
  most donors show are left out of these counts.
- Evidence is never above 9.

### 3. Artifacts that recur

Some errors are not chance events: the same variant of the same parent
sequence appears in most donors, at a low and steady ratio to the parent
(typically a fraction of a percent). Its amount in one
donor is then judged against **its own** usual ratio in the other donors.
A donor that really carries the sequence holds a hundred times the usual
ratio; a fluctuation holds two or three times.

- The usual ratio is taken over the other donors with at least 20 reads
  of the parent, three or more of them: the highest ratio that more than
  half of them reach. A sequence that more than half of them show at all
  recurs; one that half of them or fewer show does not, and has no usual
  ratio.
- How much the ratio varies between donors is measured on the plate.
  The reads of a donor are a chance count around the ratio, which
  matters where few reads are expected: 17 reads where half a read is
  expected are no fluctuation; nine where three are expected can be
  one.
- Which sequences count as recurrent artifacts is also measured: up to
  three spreads above the middle of the usual ratios on the plate, and
  never above 10 % of the parent. A sequence that most donors show at a
  higher ratio keeps the evidence of step 2, and its ratio is reported in
  `usual_parent_ratio`.

This step can only lower the evidence.

## What it can and cannot do

- **It needs a plate.** The rates are learned from the donors analysed
  together. With a handful of donors there is little to learn from, and
  the evidence stays modest. A gene that fewer than three donors show,
  and a well with reads of fewer than three genes, have no `copies`. With
  fewer than ten, an allele that the database lacks cannot be recognised
  as one; with twelve it rarely is, and with sixteen on about three
  plates in four ([the numbers](#alleles-that-are-not-in-the-database)).
  A gene whose common allele is missing and not recognised has too
  many `copies`, up to twice the true number.
- **Copies are counted against most donors.** The unit of a gene is
  the level most donors show, taken for two copies, or for
  [one](#a-gene-that-many-chromosomes-lack) where the donors show that
  clearly. In a small run they rarely can, and a gene that most
  chromosomes lack then has up to twice its `copies`.
- **It needs genomic DNA.** The "same copies in every cell" premise does
  not hold for expressed repertoires. It holds for a
  [cell line](cell-lines.md), whose cells have all lost the same genes: a
  gene that is left on one chromosome has one copy.
- **It judges amounts.** A real allele that amplifies at a fifth of the
  usual efficiency looks like an artifact. A real molecule from another
  locus gets strong evidence. Neither is a mistake of the method; both
  are reasons to read the other columns.
- **Below a fifth of a copy it has nothing to say** (evidence 0).

## Switching it off

`--no-evidence` leaves the seven columns out (`copies`, `evidence`,
`relation`, `donors_seen`, `carriers`, `segregates`,
`usual_parent_ratio`). The other columns of the output are identical
with and without them.

## In the source code

`src/evidence/`: `observations.rs` (the rows of a table, one per
sequence and well), `amplification.rs` (copies), `chromosomes.rs`
(whether the usual level of a gene is one copy or two), `complement.rs`
(alleles that are not in the database), `wells.rs` (wells and their
donors),
`parents.rs` and `kinds.rs` (relation), `plate.rs` (donors, carriers,
segregation, usual ratio), `artifact_rate.rs` (step 2), `recurrence.rs`
(step 3). The evidence can
be checked against alleles held out of a database with
`ki-check --evidence`, described under [For developers](developers.md).
