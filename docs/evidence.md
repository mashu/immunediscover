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
| `db_distance` | Differences (substitutions, insertions, deletions) from the nearest database allele. 0 is a known allele. Most new alleles are 1 to 3 differences away; a sequence 5 or 10 away is more often another gene. |
| `copies` | How many copies of the sequence the donor holds, estimated from the reads. About 1 for an allele on one chromosome, about 2 for an allele on both. Far below 1 for artifacts. Above 2 when the sequence sits in more than two places in the genome. |
| `evidence` | How unlikely it is that the sequence is an artifact. Read it as "1 in 10 to the power of evidence": **1** means about one in ten sequences like this one is an artifact, **2** one in a hundred, **3** one in a thousand. **0** means artifacts are as common as real sequences at this amount. Empty when the donor has too few reads of the gene to judge. |
| `relation` | What the sequence could be an artifact of, in this donor: `1 difference`, `2 differences`, `3 differences` or `4+ differences` from a more abundant sequence of the same gene, a `join of two` of them, or `top of gene` when nothing in the gene is more abundant. [How it is judged](#the-relation-and-what-counts-as-a-join-of-two). |
| `join_start`, `join_end`, `join_between` | For a `join of two`: the two more abundant sequences it starts and ends like, and where they are joined. |
| `join_expected_count`, `join_log_odds`, `carriers_not_join` | For a `join of two`: the reads a join would give, how much likelier the reads are for a join than for an allele, and the donors that hold the sequence as an allele. [A join or an allele?](#a-join-or-an-allele) |
| `donors_seen` | Donors on the plate in which the sequence was seen at all, even as a single read. |
| `carriers` | Donors on the plate holding at least a quarter of a copy of it. |
| `segregates` | `true` when some donors carry the sequence and others do not, as alleles do. `false` when nearly every donor (90 % or more) holds it at the same level. Empty when the run has fewer than 10 donors, where every sequence would be in "nearly all" of them. Such a sequence is not a chance artifact, and is not shown to be an allele of this gene either: think of another locus, a duplicated gene or a systematic artifact. |
| `usual_parent_ratio` | For a sequence that most donors show: its usual amount relative to the more abundant sequence it resembles (0.01 = 1 %). Empty when most donors do not show it. |

### Reading a row

| allele_name | count | db_distance | copies | evidence | relation | donors_seen | carriers | segregates |
|---|---|---|---|---|---|---|---|---|
| IGHV1-69*01_S1234 | 163 | 1 | 1.05 | 2.4 | 1 difference | 6 | 5 | true |
| IGHV3-15*01_S5678 | 648 | 11 | 9.8 | 6.4 | top of gene | 95 | 95 | false |
| IGHV2-26*02_S9012 | 19 | 1 | 0.33 | 0 | 1 difference | 2 | 1 | true |

Example values for three typical cases.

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
  and the two stretches meet or overlap. This is what the polymerase
  makes when it finishes a fragment of one allele on the template of
  another: a chimera. The relation is named after what is seen, not
  after that origin, because an allele that combines the bases of two
  others is built the same way.
  `join of two` takes the place of the number of differences.

The two sequences and the place of the join are written beside the
relation:

| allele_name | relation | join_start | join_end | join_between |
|---|---|---|---|---|
| IGHV3-48*04_S8857 | join of two | IGHV3-48*01 | IGHV3-48*03 | 99-163 |

Example values. Bases 1 to 99 fit IGHV3-48*01 alone and bases 163 to the
end IGHV3-48*03 alone. Between base 100 and base 162 the two alleles are
alike, so the join lies somewhere there and cannot be placed more
closely. The sequence differs from IGHV3-48*01 only after the join and
from IGHV3-48*03 only before it. In the page, opening such a sequence
shows the three beside each other at every place where the two differ.

What the rule does and does not catch:

- **The fit is exact.** A sequence with a single base that neither of the
  two has at its place is not called a join of two, so a chimera with a read
  error on top is given a number of differences instead. There are no
  mismatches to count in a sequence that is called one.
- **Same gene, same donor, same length.** A join of two different genes
  is not looked for, nor one with an insertion or deletion.
- **It says what the sequence could be.** A real allele that happens to
  be the beginning of one allele and the end of another, in a donor who
  carries both, is called a join of two as well. The reads tell them apart, as
  the section after the next describes.

### Alleles of one gene are close

The two sequences of a join are alleles of one gene, and such alleles
differ in a handful of bases. A join of two of them is therefore close
to both, and how close says how much its bases can tell.

A sequence with a base that no other sequence of the gene in the donor
has at its place is never a join of two: a new allele with a new change
is given a number of differences, or stands at the top of its gene. What
is called a join of two is a new combination of bases that the two
already have. Real alleles are often just that. Of the 561 IGHV alleles
of KIARVA 1.0.0, 230 are the beginning of one other allele of their gene
joined to the end of another, and 123 of those lie one base from one of
the two. Looking like a join is therefore no ground against a sequence.
What the relation adds is that both of the two are in the same well with
more reads, so that the join can have been made there.

Take two alleles that differ at two places. Joined between those places
they give a sequence with one base of each: one base away from either
allele. The same sequence arises when a single base of one allele is
misread at the place where the other allele differs, and it is also what
a third allele of the gene often looks like, because alleles of a gene
share the places in which they vary. By its bases, such a sequence is
equally a chimera, an error and an allele of its own. With five bases of the one
followed by three of the other, each side without exception, single
changed bases are no longer a likely origin; what remains is a join made
in the tube or a recombinant of the two that the donor carries, and the
bases cannot tell these two apart either.

Programs that look for chimeras among amplicons treat this the same way.
UCHIME asks by default for at least three differences on each side of
the join before it calls a sequence chimeric, and for chimeras to be
rarer than their two parents (Edgar and colleagues, Bioinformatics
2011); its successor comes with the finding that chimeras cannot be
told from real sequences by sequence alone, least of all those close to
a parent (Edgar, UCHIME2, 2016). Leaving joins within a gene out is no
way around it: similar templates are the ones that join most readily, so
in a donor with two alleles of a gene their joins are the commonest
false new alleles.

Here the relation stays a statement of what the sequence could be,
whatever the distance, and nothing is decided by it alone. The page
writes the distance to each of the two beside every such sequence, and
says when one or two bases carry the whole case. What decides is in the
reads: how many there are beside what a join gives, and whether any
donor holds the sequence without the two.

### A join or an allele?

A sequence that could be two sequences joined holds either the reads a
join gives or those of an allele, and the two amounts lie far apart.

**What a join gives.** Joins are made while the fragments are amplified,
out of the two sequences that are there. The more reads both have, the
more joins; with little of either there is little to join. Two sequences
with `a` and `b` reads allow `a × b / (a + b)` joins: a quarter of their
reads together when they are equal, and never more than the rarer one
has. Of all places at which they can be joined, only those within the
stretch of `join_between` give this sequence, so that share of the
length is taken. How much of what is allowed the plate turns into joins
is learned from the plate: over the sequences that could be joins and
hold far less than a copy, the reads of each in all donors with its two
sequences, counting the donors in which it was not seen. The command
says the rate it found. With fewer than five such sequences it uses a
tenth.

```
join_expected_count = rate × (stretch / length) × a × b / (a + b)
```

**What an allele gives.** The reads of one copy of the gene in the
donor, or of two: the amount behind `copies`.

**The log-odds.** `join_log_odds` is the log10 of how many times
likelier the reads seen are for a join than for an allele. Both amounts
are known only to within a factor, the join's as the rate varies between
the sequences of the plate, the allele's as known alleles vary around a
copy, and reads are counted with chance on top.

| reads | if a join | if an allele | join_log_odds | |
|---|---|---|---|---|
| 11 | 9 | 400 | 7.9 | the reads of a join |
| 60 | 9 | 400 | 1.8 | more than a join usually gives: undecided |
| 100 | 9 | 400 | 0 | neither explains them |
| 380 | 9 | 400 | -6.6 | the reads of an allele |
| 11 | 0.2 | 400 | 0 | neither: one of the two sequences has next to no reads |

Example values, for a plate on which the rate varies between sequences
by a factor of two and alleles vary around a copy by a third. The last
row is what little of either sequence does: with next to nothing to
join, 11 reads are far more than a join gives. They are also far fewer
than an allele holds, and comparing two poor explanations would give a
large number that means nothing. A join is therefore called likelier
only as far as it explains the reads itself: the value is 0 where a join
gives this many reads or more less than one time in a thousand, and at
most 3 higher for every factor of ten above that.

**Other donors.** A join is made anew in every well that holds both
sequences: a fragment of the one that was left unfinished is finished on
the other in a later round of the amplification. Which base that happens
at does not matter. Two alleles that differ at eight places can be
joined, in one order, to no more than seven different sequences, and
every join that falls between the same two of those places gives the
same one. That chimeras form again in independent amplifications is
known from amplicon sequencing in general (Haas and colleagues, Genome
Research 2011). The same join in most donors with
both sequences, each time with a few reads, is therefore what is
expected of a join and not a coincidence; an allele does not follow two
other alleles around. A join needs both sequences in the same donor.
`carriers_not_join` counts the donors that hold at least a quarter of
a copy of the sequence while it is not a possible join there, because
one of the two is missing or has fewer reads. One such donor shows that
the sequence exists as an allele, whatever its few reads in other donors
are.

### Reads from another well

A few reads of a sequence in a well need not have arisen there. Two
things carry reads from one well into the count of another.

**An index of another well.** The reads of a plate are sequenced
together and told apart by the two indices at their ends. When a
fragment of one well is finished on a fragment of another, in an
amplification after the wells were pooled, the read has the forward
index of the one and the reverse index of the other. If the sheet has a
row with exactly that pair, the read is given to that well. This is
known from amplicons with such tags as tag jumping (Schnell, Bohmann and
Gilbert, Molecular Ecology Resources 2015), and the reads that move
follow the rows and columns of the table of indices
(Rodríguez-Martínez and colleagues, Molecular Ecology Resources 2022).
What it can do depends on how the wells are told apart. Where a few
forward and a few reverse indices are combined, every pair is a well,
and reads pass between wells that share an index. Where every well has
two indices of its own, a read with one index of another well fits no
row and is left out.

**The well beside it.** Liquid passes between neighbouring wells when a
plate is filled, sealed or opened.

Either way the source is a well with far more reads of the sequence,
and the reads that arrive are a small share of its reads. That is what
the page looks for when a sequence is opened ([where a sequence lies on
the plate](web-app.md#where-a-sequence-lies-on-the-plate)): for every
well with the sequence, the wells that hold at least ten times its reads
of it and share an index with it or lie beside it.

For a sequence that could be a join this sorts the wells into three
kinds. Where both of its two sequences are present and it has the reads
a join gives, it formed in the well, and the same join in wells far
apart needs no further explanation. Where it has more reads than a join
gives, or one of the two is missing, and the well is tied to a well with
many reads of it, the reads can have come from there. Where neither
holds, and where a well has as many reads of it as an allele, the donor
carries it.

None of this is in the result table: no column says that the reads of a
row may come from another well, and no well is marked as contaminated.
The table of wells that `preprocess demultiplex` writes
([`demux.tsv.log`](commands.md#preprocess-demultiplex)) has the two
indices of every well, for looking into it outside the page.

The relation and the evidence are worked out as before and do not use
these columns. What is not used: the copies of the two sequences as a
limit on what else the donor can hold, because several genes lie twice
on some chromosomes, and three real alleles in a donor do occur; and the
database, which names sequences but cannot tell an allele that arose by
recombination from a join.

### Strength of evidence

| evidence | meaning |
|---|---|
| 2 or more | strong: artifact unlikely |
| 1 to 2 | moderate |
| above 0, below 1 | weak |
| 0 | none: indistinguishable from the artifacts of the plate |
| empty | not judged: fewer than 20 reads expected per copy of this gene in this donor |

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

The first factor is one number per donor, the second one number per gene.
Both are estimated from the whole plate (by median polish of the log read
counts, a robust fit that a deleted or duplicated gene in a few donors
does not disturb). Dividing a sequence's reads by "DNA amount x primer
efficiency" leaves its number of copies.

Details that matter:

- The reads of a gene are taken from its **database alleles**. An
  abundant sequence of another locus that the search assigned to the gene
  therefore cannot distort the gene's unit.
- A gene has **two copies** unless the donors show otherwise. Where a
  donor holds two or more database alleles of a gene, the smallest is
  taken as one copy; if it is typically a third or a quarter of the gene,
  the gene has three or four copies in most donors (IGHV1-69, IGHV3-30
  and the like), and one copy is a third or a quarter of its reads. This
  estimate cannot tell an extra copy from an allele that amplifies
  poorly; it errs towards giving sequences more copies, never fewer.
- A gene seen in fewer than three donors takes its unit from the donor
  itself (half of what the donor shows for the gene).
- Where one copy would give fewer than 20 reads, `evidence` is left empty:
  a few stray reads would already look like a copy.

### 2. How often do artifacts reach this amount?

Artifacts arise by chance, in one donor at a time, and nearly all of them
stay far below one copy. The question for a sequence at, say, 0.8 copies
is how many artifacts of its kind the plate has at about 0.8 copies.

1. Sequences are grouped by `relation`, because each kind of artifact has
   its own rate: single-base errors are common, sequences four
   differences from everything else are rare.
2. Below a fifth of a copy the sequences of a plate are artifacts, a few
   exceptions aside. Those private to one donor are counted there in two
   ranges (0.02 to 0.063 and 0.063 to 0.2 copies).
3. Artifacts thin out quickly with amount. The drop from the lower range
   to the upper one is continued upwards (a power-law tail, the usual way
   to extend the far end of a distribution). This gives the number of
   artifacts expected around any amount.
4. That expected number, divided by the number of sequences actually seen
   around the same amount, is the expected share of artifacts among them:
   a local false discovery rate. `evidence` is minus its log10.

```
evidence = -log10( artifacts expected around this amount / sequences seen around this amount )
```

Safeguards:

- A sequence private to one donor is compared with other private
  sequences only. One that other donors also carry is compared with all,
  which is the generous side: chance artifacts do not repeat across
  donors, so carried-by-several is itself evidence.
- More copies never give weaker evidence than fewer.
- The drop per range is kept between 2-fold and 20-fold, half an artifact
  is added to every count, and a kind with fewer than 20 artifacts uses
  the drop of all kinds together. With no artifacts to learn from, the
  evidence stays modest instead of becoming certain.
- Sequences that do not segregate are left out of these counts.

### 3. Artifacts that recur

Some errors are not chance events: the same variant of the same parent
sequence appears in most donors, at a low and steady ratio to the parent
(typically a fraction of a percent). Its amount in one
donor is then judged against **its own** usual ratio in the other donors.
A donor that really carries the sequence holds a hundred times the usual
ratio; a fluctuation holds two or three times.

- The usual ratio is the median ratio to the parent in the other donors.
- How much the ratio varies between donors is measured on the plate, and
  sampling noise is added for small counts.
- Which sequences count as recurrent artifacts is also measured: up to
  three spreads above the middle of the usual ratios on the plate, and
  never above 10 % of the parent. A sequence that most donors show at a
  higher ratio keeps the evidence of step 2, and its ratio is reported in
  `usual_parent_ratio`.

This step can only lower the evidence.

## What it can and cannot do

- **It needs a plate.** The rates are learned from the donors analysed
  together. With a handful of donors there is little to learn from, units
  fall back to the donor itself, and the evidence stays modest.
- **It needs genomic DNA.** The "same copies in every cell" premise does
  not hold for expressed repertoires.
- **It judges amounts.** A real allele that amplifies at a fifth of the
  usual efficiency looks like an artifact. A real molecule from another
  locus gets strong evidence. Neither is a mistake of the method; both
  are reasons to read the other columns.
- **Below a fifth of a copy it has nothing to say** (evidence 0).

## Switching it off

`--no-evidence` leaves the eight columns out. The other columns of the
output are identical with and without them.

## In the source code

`src/evidence/`: `amplification.rs` (copies), `parents.rs` and `kinds.rs`
(relation), `plate.rs` (donors, carriers, segregation, usual ratio),
`artifact_rate.rs` (step 2), `recurrence.rs` (step 3). The evidence can
be checked against alleles held out of a database with
`ki-check --evidence`, described under [For developers](developers.md).
