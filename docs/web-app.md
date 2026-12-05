# In the browser

The program also runs in a web browser, with nothing to install:

**[Open immunediscover in the browser](https://mashu.github.io/immunediscover/app/)**

The page offers the steps of the usual work in their order, a form for
each, and a plate of 96 wells that fills in with the results. It is the
same program as on the command line, with the same options and the same
results.

## Your files stay on your computer

The program runs inside the browser tab, on your own computer. The page
opens the files you give it where they are; nothing is uploaded. What the
steps write is kept in the storage of the browser on this computer, so
that the analysis is there again on the next visit
([An analysis is kept](#an-analysis-is-kept)).

The page loads nothing from other sites, with one exception that you
start yourself: the step "Locate on the genome" asks the UCSC server for
stretches of the public human genome. The request names the stretches,
which are the same for everyone; nothing of your sequences is in it.

## Trying it

"Load the example plate" gives a made-up plate of 96 wells: reads and an
index sheet. Its donors carry alleles of [KIARVA](#known-alleles), the
alleles that come with the page, so no file of alleles is needed. Two
alleles in the donors are not in KIARVA, and some neighbouring genes are
inherited together. Run the steps from top to bottom:

| Step | Command behind it | What the plate shows afterwards |
|---|---|---|
| Merge read pairs | `preprocess merge-pairs` | nothing; only needed for paired-end runs. Its summary says what became of the pairs and shows the quality of the merged reads along the read as a curve: the median of every base, with the range of the reads around it, and where the two reads overlap |
| Split reads into donors | `preprocess demultiplex` | reads per well; wells with few reads are marked |
| Count known alleles | `search exact` | known alleles per donor |
| Find new alleles | `discover alleles` | donors that carry a sequence outside the database |
| Chimeras | `analyze chimera` | nothing; its summary says which sequences are chimeras |
| Find D genes | `discover dgenes` | nothing; its summary shows the model of D genes and what it found |
| Locate on the genome | `search genome` | nothing; its summary shows where the sequences lie in the genome |
| Genotype donors | `analyze genotype` | heterozygous genes per donor |
| Alleles carried together | `analyze cooccurrence` | nothing; its summary shows groups of alleles along the locus |
| Haplotypes | `analyze haplotypes` | nothing; its summary shows the stretches of the locus and their haplotypes |

Select a well to see its donor: reads, alleles and genotypes, and the
two indices by which its reads were told from those of the other wells.
Below the form of a step are its summary with charts, the tables it
wrote (to look at and to download) and the messages of the program.

A word with a dotted line under it explains itself: point at it, or
reach it with the Tab key, and a note says what the figure or the column
holds and how it was counted. The headings of a table of sequences under
"Tables" do the same, in the words of [Columns of the result
tables](columns.md).

## Several steps in a row

Every step can be run on its own, and nothing else is needed. To run
several without waiting for each, tick them: every step in the list on
the left has a box beside it.

- **Tick the steps** you want to run. A button appears under the list:
  "Run the 3 ticked steps".
- **Give each what it needs**, in its own form, as when you run it
  alone. A file that a ticked step before it will write needs nothing
  from you: the form says "What “Split reads into donors” will write".
  Under the button stands what is still needed, with the step to open.
- **Run.** The button runs the ticked steps in the order of the list,
  each as its own form is set. The page shows the step that is running,
  with its messages. A step that ends with an error stops the run: the
  steps before it are done, and the steps after it are not run.

Afterwards every step is as if it had been run alone: open it for its
summary, its tables and its messages, and run it again with other
options if you like.

A step that only adds columns writes the table it was given with its
columns added. "Chimeras" writes the table of "Find new alleles" with
the answers added, and "Locate on the genome" takes the table of
"Chimeras" when that step has run, so its table holds the alleles, the
answers on chimeras and the places in the genome together. "Genotype
donors" and "Alleles carried together" read the table of the last of
these steps that has run. Every step writes a file of its own; none
changes the file of another step.

## Excluding donors and alleles

At every step you can leave donors or alleles out of the steps that
follow: a well that did not amplify, donors of another experiment on the
same plate, a sequence that turned out to be a chimera, a wrong
assignment or a gene of another locus.

Nothing is deleted. The result of the step stays whole. Beside it the
page writes two tables, named after the result: for `alleles.tsv.gz`,

- `alleles.included.tsv.gz`, the rows that go on. The steps after this
  one read this table.
- `alleles.excluded.tsv.gz`, the rows of the excluded donors and alleles.

The rows are sorted by the program
([table exclude](commands.md#table-exclude)).

A step that has run has the tab "Excluded" beside "Summary" and
"Tables". It shows the donors of the result as the wells of a plate and
its alleles as a list.

- **Select a well** to exclude its donor with all its rows. The wells
  are shaded by their reads, so a well that gave few is pale; point at a
  well for the name of its donor. The donors that are excluded are
  listed by name beside the plate.
- **Find donors by name** with the box above the plate. Their wells are
  ringed, and one button excludes all that were found.
- **Untick an allele** to exclude it in every donor.
- **Select or tick it again** to bring it back, or use "Bring all back".

The number on the tab counts what is excluded.

The same ticks are where you look at the results. The tables of alleles
in the summaries have the column "Included", and the note of a well,
opened by selecting the well on the plate, has "Include this donor
after …" for the step that is open. On the plate the well of an excluded
donor is hatched.

What is excluded at a step is left out from there on. A donor excluded
after "Split reads into donors" is in none of the later results; an
allele excluded after "Chimeras" is still in the table of "Find new
alleles", and is not genotyped.

A step that ran before you changed what it reads is marked "out of
date" in the list of steps. The tab "Excluded" names these steps and
has a button that runs them again. Steps whose table has not changed
compute nothing.

What is excluded is kept with the analysis, and is applied again when a
step is run again with other settings.

### A name for the results

"Name of the plate", above the steps, puts a name in front of the names
of the files the steps write: with `plate7`, the reads by donor are
`plate7-reads-by-donor.tsv.gz`, the new alleles `plate7-alleles.tsv.gz`,
and so on. Without a name the files are called `reads-by-donor.tsv.gz`,
`alleles.tsv.gz` and so on. A name you typed yourself under "Name of the
result" of a step is left as it is. Changing the name of the plate does
not rename files that are already written; it names what is written from
then on, so the results of two plates, or of two libraries merged one
after the other, can stand side by side.

## Where a new sequence differs

In the summary of "Find new alleles", select the name of a sequence that
is not in the database. A row opens with the allele of the database it is
nearest to, drawn as a bar with a pin at every difference; a table of the
differences (which base changed, is missing or was added); and the bases
around each difference, the new sequence under the known one. "The whole
alignment" shows all of it.

When the nearest allele is itself one that was found, such as
`IGHV1-2*02_S1234`, and the known alleles hold the allele it is named
after, a second comparison follows: the new sequence beside
`IGHV1-2*02`.

The differences are those of the columns `db_differences` and
`named_after_differences` of the table ([Columns](columns.md)).

Whether a new sequence is a chimera, made while the DNA was amplified,
is not shown here. The step "Chimeras" answers that
([Chimeras](#chimeras)).

For V alleles of the heavy chain (`IGHV`), the framework regions (FR1
to FR3) and the complementarity-determining regions (CDR1 to CDR3) are
marked on the bar and over the bases, and the table names the region and
the codon of every difference and what it does to the protein (for
example "Ile to Asn"). Nothing has to be added for this: [the regions
are found in the allele itself](#regions).

When the step was run with "Absorb errors" (`--absorb-errors`, under
"More options"), the row also shows the reads that were counted with the
sequence although they differ from it at one further place: a line at
every such place along the sequence, as high as the reads that differ
there. Scattered low lines are errors of reading. A high line at one
place is a warning: many reads with the same further difference
([reads with a sequencing error](discover-alleles.md#reads-with-a-sequencing-error)).

When the nearest allele is itself one that was found earlier (its name
ends in `_S` and digits) and the allele without that ending is in the
database, the comparison with that allele follows the first.

### Regions

Every variable domain is held together by three residues: a cysteine in
each of its two sheets, joined by a bond, and a tryptophan that lies
against that bond. The regions lie at fixed distances from these three,
so the program reads the allele in codons from its first base, finds
them and counts (`fasta regions`; the page takes the regions from there):

| Region | Where |
|---|---|
| FR1 | up to and including the first cysteine |
| CDR1 | between the first cysteine and the tryptophan |
| FR2 | the tryptophan and the 13 residues after it |
| CDR2 | from there to FR3 |
| FR3 | 37 residues, the last of them the second cysteine |
| CDR3 | what the V allele holds after the second cysteine |

These are the boundaries of North, Lehmann and Dunbrack (J Mol Biol
2011), drawn from the shapes the loops take in known structures. The
sequences stay as they are: no gaps are put into them and nothing is
numbered against a template, so a position is always the count of bases
from the first base of the allele, and a codon the count of codons.

Of the 561 IGHV alleles of KIARVA the three residues are found in 548,
with a CDR1 of 13 to 15 and a CDR2 of 9 to 12 residues. An allele in
which one of them is changed takes the regions of another allele of its
gene with as many bases; the note under the comparison says which. An
allele whose reading frame is shifted is not marked. Regions are marked
for `IGHV` alleles only: for light chains and T-cell receptors the same
three residues are there, but the length of FR3 has not been checked
against alleles of those genes.

## Chimeras

While the DNA of a well is copied, a copy of one sequence is sometimes
left unfinished and then finished on another sequence. The result starts
like the first and ends like the second. It is a chimera: made in the
well, not carried by the donor, and easily taken for a new allele.

The step "Chimeras" gives every sequence of "Find new alleles" one
answer ([analyze chimera](commands.md#analyze-chimera)):

| Answer | What it means |
|---|---|
| Chimera | Every donor that has the sequence also has the two sequences it could be joined from, with more reads; the sequence has only a small share of their reads; and it has bases of both that copying errors do not explain. |
| Not a chimera | The sequence is never such a join; or a donor has it without the two; or it has as many reads as they have. |
| Unclear | Every donor has the two, but one thing is missing. Either the sequence has more reads beside them than a chimera usually reaches and fewer than an allele usually has; or it is so close to one of the two that a copying error gives the same sequence, and its bases cannot tell which it is. |

The summary lists the sequences that could be joined from two others,
the chimeras first, each with its answer, the two sequences, the donors
with both and without, its reads beside the rarer of the two, and the
probability that it is a chimera from its bases alone. Point at an
answer for what it means. Select a sequence to see what its answer rests
on, in three parts:

1. **How the sequence is put together.** Up to which base it is
   identical to the one sequence, from which base to the other, and the
   stretch between where the two are alike. A bar shows the three parts,
   and a table lists every position where the two differ, with the base
   each has and the base of the sequence. Under the table stands the
   probability that the sequence is a chimera, from its bases alone,
   with the reason: several bases of each of the two sequences say
   chimera; a sequence one or two bases from one of them can as well be
   a copying error. The probability is computed with the model of
   CHMMera ([how](commands.md#analyze-chimera)).
2. **The donors that have it.** A chimera needs its two sequences in the
   same well. The table lists every donor with the reads of the sequence
   and of the two, and says for each donor whether the sequence can be a
   chimera there.
3. **How many reads it has.** A chimera is a by-product and has a small
   share of the reads of the sequences it is made from; an allele has
   about as many reads as the other alleles of the donor.

The step has a switch, "Measure how often a base is copied wrong on
this plate, and use that rate in the model instead of the rates of
CHMMera". With it switched on, the probability rests on the error rate
of the plate ([how it is
measured](commands.md#the-error-rate-of-the-plate)). The summary then
shows the rate, or says that the plate has too few copies with one error
to measure it.

Under these, "On the plate" can be unfolded.

### Where a sequence lies on the plate

A few reads of a sequence in a well need not have arisen there. Reads
get into the count of another well in two ways. The reads of a plate are
sequenced together and told apart by the two indices at their ends; a
read that carries one index of its own well and one of another well is
given to the well with that pair of indices, if the sheet has one. This
is known from amplicons with such tags as tag jumping (Schnell, Bohmann
and Gilbert, Molecular Ecology Resources 2015), and the reads that move
follow the rows and columns of the table of indices (Rodríguez-Martínez
and colleagues, Molecular Ecology Resources 2022). And liquid can pass
between wells that lie next to each other on the plate.

"On the plate" shows what bears on this:

- **The plate**, with the reads of the sequence written into every well
  that has it. A dot marks the wells that have both sequences it could
  be joined from.
- **A selected well** (at first the one with most reads) is described
  beside the plate: its reads of the sequence, its forward and its
  reverse index, the other wells that have the same index, and the wells
  next to it. On the plate, a full ring marks the wells with its forward
  index and a dashed ring those with its reverse index.
- **Well by well**: every well with the sequence, its donor, its reads
  and its two indices. For a well with few reads, the last column names
  the wells that have at least ten times as many reads of the sequence
  and share an index with it or lie next to it: its reads can have come
  from there. Where no such well shares an index or lies next to it,
  the column names the well whose indices are most like its own, and
  the bases in which they differ.

The sentence at the top says what this adds up to. On a plate where
every well has a forward and a reverse index of its own, a read with one
index of another well fits no row of the sheet and is given to no donor,
and reads can then only come from a neighbouring well.

Which wells the reads of a well can have come from is worked out by the
step itself, from the index sheet
([reads from other wells](commands.md#reads-from-other-wells)). The form
of the step has the field "Index sheet" for it, and the page chooses the
sheet of the plate there when it has one. Without the sheet the plate is
drawn all the same, and the last column of "Well by well" says that the
answer is not in the table.

The indices of the wells come from the same sheet. The wells are placed
along the rows of the plate in the order of the sheet ([index
sheet](inputs.md#index-sheet-which-indices-belong-to-which-donor)); a
sheet in another order puts the wells in the wrong places, and what lies
beside what is then wrong, while shared indices are still right.

Only wells in which the sequence passed the thresholds of the step have
a row in the result and are drawn. Reads of a sequence that came from
another well are usually few, so with the usual thresholds they show
mostly in wells with few reads of their own.

## Where a sequence lies in the genome

"Locate on the genome" looks for every sequence of "Find new alleles" in
the human genome and writes its nearest place beside it
([search genome](commands.md#search-genome)). Choose the genome: GRCh38
with its latest patches, T2T-CHM13, or GRCh37. The genome is not
downloaded. The page fetches from the UCSC server only the regions that
hold immunoglobulin genes of the heavy chain and their relatives, under
a megabyte, and the search runs here; it takes a few seconds and needs a
connection. A genome file of your own (`.2bit`, or FASTA) can be added
and chosen instead.

The summary shows how many sequences lie on which chromosome and how
many the genome holds unchanged. Under it every record of the genome
with a place is a line from its first to its last place, with a mark for
every sequence, the new ones in orange; point at a mark for the sequence
and its position. The table lists the new sequences with chromosome,
position as a genome browser takes it, strand, differences from the
genome, and the nearest place on any other chromosome. A new allele of a
heavy-chain gene lies on chromosome 14, a few differences from the
genome. A sequence whose nearest place is on chromosome 15 or 16 comes
from a relative of a heavy-chain gene outside the locus; one with an
equally near place elsewhere is marked, because its origin cannot be
told from the sequence.

## The model of D genes

D genes are found differently from V and J genes: not by comparing reads
with known alleles, but by the recombination signals on both sides of the
gene ([`discover dgenes`](commands.md#discover-dgenes)). The step "Find D
genes" learns what these signals look like from the known D alleles of
the plate, and its summary draws what it learned: the model the reads
were searched with. The example plate has eight D genes, each between
signals of its own, and one D allele that is not in the database: one
base from a known allele, in eleven donors.

**The row of parts.** The model is a chain of seven parts that a read
has to pass through: nonamer, spacer and heptamer before the gene, the
gene, and heptamer, spacer and nonamer after it. The signal parts have a
fixed number of bases; the gene lasts as long as it likes, within the
lengths of the known genes. Each part is always followed by the next:
the arrows carry a 1, the probability of going on. The row may begin at
any base of a read. Point at a part or an arrow for what it is and what
was estimated for it.

**What is estimated.** Three things, all counted in the known D alleles
of the plate with their signals as the donors show them: the probability
of each base at each of the 56 positions of the signals, the probability
of each base inside a gene, and the probability of each length of a
gene. To every count 0.01 is added, so that no base and no length is
impossible. The order of the parts and the lengths of the signal parts
are given.

**What is used for what.** Where the gene lies in a read is decided by
the whole row: nonamers, spacers, heptamers, and the length and bases of
the gene. Whether a read holds a D gene at all is decided by the two
heptamers and two nonamers alone, each pair twelve bases apart: the
bases of a spacer differ from gene to gene, the model knows only those
of the known genes, and a gene it has not seen would be held against
them.

**The letters under a signal part.** For every position the model has
counted the bases in the reads of the known D alleles. The letters of a
position are stacked, the most frequent on top. "Height of a letter"
chooses what the drawing shows. With "Information" a stack is as high as
the position is certain: 2 bits when one base always stands there, 0
when all four are equally frequent; the heptamers and nonamers show tall
letters, the spacers, which differ from gene to gene, show little. With
"Probability" every stack is as high as 1 and a letter as high as the
probability of its base there. Point at a position for the numbers.

**Under the gene.** The model expects no particular bases inside a gene,
only their overall shares (the thin bar), and a length (the bars: how
many of the known genes have each length).

**The D sequences found, against the model.** Every sequence with its
donors, the reads it has in them (the median, and beside it a line with
every donor on one scale for the whole table, as for V alleles), and the
signals found beside it. Which sequence it is, and whether it is new, is
decided by the D gene alone, the bases between the two heptamers: in a
sequence that is not in the database, the bases its nearest known allele
does not have are marked in orange. Select the name of such a sequence
to see the two laid beside each other, with the place of every
difference, and whether the sequence stands between the same signals as
that allele, as another allele of the gene does.

The signals serve to find the gene. In a heptamer or nonamer a base that
is the usual one at its position is plain; one that some known genes
show is tinted; one that hardly any shows is marked in grey. Such a base
does not make a sequence new: in the example IGHD3-3*01 has a heptamer
of its own and is the known allele it is. Spacers differ from gene to
gene and are written as they are. "Signals" says how many times better
the reads fit the heptamers and nonamers of the model than random bases,
as a power of ten ([what the model says about a
read](commands.md#what-the-model-says-about-a-read)).

The model knows only the known D alleles of the plate. With few known
genes, positions that agree by accident look certain, and a real D gene
that differs there gets lower log-odds of its signals. It is still found
as long as the signals together fit better than random bases; the table
with the model (`….model.tsv`, under Tables) shows what a run went by.

## Alleles carried together

Genes that lie close on a chromosome are inherited in one piece, so
their alleles turn up in the same donors. The step "Alleles carried
together" compares every pair of alleles over the donors
([`analyze cooccurrence`](commands.md#analyze-cooccurrence)) and puts
the alleles in groups: candidates for stretches of chromosome that many
donors share. In a group every two alleles go together, and it has one
allele of a gene, as a chromosome has. A new allele that belongs to such
a group, beside known alleles of the genes next to it, is carried the
way a real allele is.

**Groups along the locus.** Every row is a group. Genes stand from left
to right as they lie on the chromosome, as far as their names tell (see
below); genes without an allele in any group are left out, and three
dots stand where genes were left out between two that are shown. Beside
its name a group says how many donors carry all its alleles, of those
that carry any.

**How the alleles are grouped** is set in the form of the step, before
it runs:

- *Go together at least this strongly (phi)* sets how strong the
  correlation between two alleles must be for them to go together
  (`phi` of the result table: 1 for alleles always in the same donors, 0
  for alleles together no more often than chance brings about). Every
  two alleles of a group reach it. Higher values give smaller groups,
  whose alleles are more often carried all at once.
- *Leave out pairs with a q-value above* drops the pairs that chance
  explains: with few donors two rare alleles land in the same donors now
  and then for no reason. The page starts with 0.05; with 1 no pair is
  left out.

To group differently, change a value and run the step again. Above the
rows, *First* orders the groups: the strongest (the mean correlation
over all pairs of a group), the largest, or along the locus.

**The chosen group.** Below the rows: how many donors carry all of its
alleles, some or none; a square per donor and allele, filled where the
donor carries the allele; and the pairs of its alleles with the number
of donors that carry both beside the number expected by chance.

**Two alleles of one gene in the same donors.** Listed below the chosen
group when there are any. A chromosome has one allele of a gene, so the
two are in no group together. Either the gene is there twice on a
chromosome, or one of the two is no allele: a copy of the other with an
error, or a sequence from another gene. Such a sequence can be
[excluded](#excluding-donors-and-alleles).

What a group does not say:

- A donor has two chromosomes and the reads do not tell them apart. A
  donor with all alleles of a group may carry them on different
  chromosomes. A group is a candidate for a shared stretch, not a phased
  haplotype.
- The common version of a stretch forms a group of its own: its alleles
  are missing together in the donors who carry the other version twice.
- A donor with few reads lacks alleles of many genes at once, which
  looks like those alleles going together. Groups at a low strength
  that hold the most common allele of many genes often come from this.
- Related donors share whole chromosomes, and donors of one origin
  share alleles of different loci. A group with alleles in two loci is
  marked: it cannot be one stretch of chromosome.

**The order of the genes.** The page has no map of any locus; it reads
the order from the names. The number after the hyphen of an
immunoglobulin V gene counts the genes from the constant end of the
locus (IGHV6-1 is the V gene next to the D genes), and a gene named
after a neighbour lies beside it (IGHV3-30-3 beside IGHV3-30). IGHV3-64D
and IGHV3-43D lie elsewhere than their numbers say and are placed where
they were found, beside IGHV5-10-1 and IGHV4-38-2. The far V genes of
the kappa locus (IGKV1D-39) mirror the near ones. T cell receptor V
genes are ordered by family and number, D and J genes by their number.
Genes whose names tell no place come last. On chromosomes that carry a
stretch twice or lack it, the true order differs.

**Another order, from a file.** In a species whose gene names do not
tell their place, or for a locus you know better than its names do, give
the order in a text file: one gene per line, from one end of the locus
to the other.

```
IGHV4-B
IGHV3-A
IGHV1-C
IGHD2-X
```

Add the file to the page and choose it under "Order of the genes", above
the groups. The genes then stand as the file has them, and genes the
file does not name come last. The choice is kept with the analysis.

- An allele (`IGHV3-A*01`) stands for its gene; empty lines and lines
  that begin with `#` are skipped.
- For several loci, or names that do not begin with the locus, write a
  table with the headings `gene` and `locus` (tab or comma between
  them): genes of one locus stay together, in the order of the file.

    ```
    gene    locus
    VH7     chr7
    VH2     chr7
    VK1     chr3
    ```

Only small text files (`.txt`, `.tsv`, `.csv`) written this way are
offered: one name per line, or a first column headed `gene`.

## Haplotypes

The step "Haplotypes" works out which alleles of neighbouring genes lie
on one chromosome ([`analyze haplotypes`](commands.md#analyze-haplotypes)).
Its summary shows every **stretch**, a run of neighbouring genes that is
inherited in one piece, as a table: a column per gene, in their order
along the chromosome, and a row per **haplotype**, one version of the
stretch.

- **Chromosomes**: how many chromosomes of the cohort are expected to
  carry the haplotype. Every donor has two.
- **Donors**: the donors whose most likely two haplotypes include it,
  and how many of them are sure. A haplotype on many chromosomes that
  several donors are sure to carry can be relied on; one on few
  chromosomes that no donor is sure to carry is a guess
  ([how far to trust it](commands.md#how-far-to-trust-it)).
- **The alleles.** In every column the allele on most chromosomes is
  plain and the others are tinted, so that versions that differ at a
  gene stand apart. "none": the chromosome has no allele of the gene.

Haplotypes on fewer chromosomes than the form asks for are in the table
of the step and are not drawn. Genes that go with no neighbour are named
below the stretches.

The order of the genes is read from their names; for a species or a
locus whose names do not tell it, choose a file with one gene per line
under "Order of the genes" in the form. The two haplotypes of every
donor are written to a second table, `haplotypes-of-donors.tsv`.

Sequences that are no alleles get haplotypes of their own beside the
allele they are copied from. [Exclude](#excluding-donors-and-alleles)
them at an earlier step, and run this step again.

## With your own files

Add files with "Add files" or drop them on the page. For the index sheet,
"Download a template" in the step "Split reads into donors" gives a
table with a row for every well of a plate to fill in. A step does not need
the steps before it: with a table from an earlier analysis you can start
at "Count known alleles", "Find new alleles" or "Genotype donors"
directly. The files are those of the command line, described in
[Input files](inputs.md).

The page fills in the files of every step where it can tell them: reads
for reads, a table for a table, a FASTA file for known alleles. It goes
by the kind of the file first and by its name second, so reads called
`plate-IGHV_R1.fastq.gz` are not taken for alleles. The two files of a
paired-end run (`…_R1…` and `…_R2…`) are offered to "Merge read pairs"
and not as the reads of the plate. Every choice can be changed in the
form of the step. When you add no FASTA file of your own, the known
alleles are those that [come with the page](#known-alleles), for the
genes the step is set to: with "Gene" on V the V alleles, on D the D
alleles, on J the J alleles. When steps are ticked to be run in a row,
the line under the button names the known alleles they will use; select
the name to change them.

Some libraries carry a further index before the forward index of the
well, the array index. "Split reads into donors" has three choices for
it under "Forward array index":

- **Find it out from the reads** (what the page starts with). The step
  looks at a sample of the reads. If they start with the forward index
  of a well, there is no array index. If an array index stands before
  it, the most common one is used. The summary of the step names the
  array index that was used, with the share of the sampled reads that
  have it and the other array indices that were seen.
- **No array index.** Nothing is looked for; the reads must start with
  the forward index.
- **Enter its sequence.** Only reads with this array index are given to
  a donor.

A plate whose library was made a second time has two or more files of
reads. Choose the first under "Reads of the plate" and the others under
"More reads of the same plate" (several can be marked, with Ctrl or Cmd
held down). The
step reads them all with the one index sheet and writes one table, so a
donor has the reads of all its libraries. The messages say how many
reads each file gave, and the array index is found out for each file.

### Known alleles

The page comes with the human IGH alleles of
[KIARVA](https://kiarva.scilifelab.se/): the V, D and J alleles found in
2486 individuals of the 1000 Genomes Project. A step that needs known
alleles uses them when you have added none: "Count known alleles" and
"Find new alleles" the V alleles, "Find D genes" the D alleles. They are
listed under "Files" as "Known alleles of the page" and can be
downloaded there.

The names of the files carry the version of KIARVA they are
(`KIARVA-1.0.0-human-IGHV.fasta`), so the version stands in every
command and in the log of a run. They are the files KIARVA's download
page offers as "Genomic coding sequence", unchanged: 561 V, 51 D and 12
J alleles in version 1.0.0.

For other genes, another species, or a database of your own, add a FASTA
file. A file you add takes the place of the page's alleles in the steps
it fits: the page goes by the name of the file (`IGKV.fasta`,
`TRBD.fa`), and a FASTA file whose name names no genes is taken for V
alleles. The field "Known alleles" of every step shows which file it
will use, and any other file can be chosen there.

KIARVA's alleles are under the licence CC BY-NC 4.0: they are not for
commercial use, and work that uses them cites Corcoran et al., Immunity
2026 ([doi:10.1016/j.immuni.2026.01.026](https://doi.org/10.1016/j.immuni.2026.01.026)).
The command-line program brings no alleles; there the database is always
a file you name.

Every form shows a few options first. "More options" holds all the others,
in the groups of the command's `--help`, each with its explanation. A
field left empty uses what the program would use; the value is shown in
grey. Under the form stands the same command as it would be typed in a
terminal.

"All commands" lists everything else the program does (`search heptamer`,
`discover dgenes`, the `table` and `fasta` commands) with the same kind of
form.

## An analysis is kept

What you set, what the steps wrote and what they said is kept on the
computer the analysis was run on, in the storage the browser has for this
page. Open the page again, in the same browser on the same computer, and
the analysis you worked on last is there as you left it: the steps that
are done, their results and their summaries. Nothing has to be run again
to look at them.

"Analysis", at the top on the left, has three things to do:

- **New analysis** puts the analysis away and gives an empty page for
  another plate.
- **Open an earlier analysis** lists the others that are kept, with the
  name of the plate, the day they were last worked on, the steps that are
  done and their size.
- **Delete this analysis** removes it from the storage of the browser,
  with all its files. It asks a second time, because what is deleted is
  gone.

A step that is run again computes nothing when its result is already
there: the same settings on the same files
([A result that is already there](commands.md#a-result-that-is-already-there)).
So an analysis can be taken up where it was left, and only what is new is
computed.

Reads that you added from your disk are not copied when they are larger
than 200 MB: they are still on your disk. The analysis names them, and
only a step that reads them needs them added again. Everything the steps
wrote is kept, whatever its size.

The storage belongs to the browser on that computer. Another browser,
another computer or a private window does not see it, and clearing the
data of the site in the browser removes it. To keep results elsewhere,
download them.

## Files and downloads

"Files", on the left, lists everything the page holds, in groups:

| Group | What is in it |
|---|---|
| Input files | What you added, and the files of the example. |
| Reads prepared | What "Merge read pairs" and "Split reads into donors" wrote. |
| Results | What every other step and command wrote, step by step. |
| Log | `immunediscover.log`, with the command and the messages of every run. |

Every file has a download button; "All as .zip" beside the name of a
group downloads the files of the group in one file. Above the summary of
a step that has run stand the files that run wrote, each a button that
downloads it. Files that together are larger than 4 GB do not fit one
.zip and are downloaded one after the other.

A table is shown by its first 300 rows. The table of reads that "Split
reads into donors" writes has an index beside it (`.gzi`); with it the
page shows rows from anywhere in the table, chosen with the slider
"Where in the table" above the rows, without unpacking the table.

## Threads

Beside the version, the page says on how many threads long work runs:
aligning reads, looking for flanks, merging pairs and searching for
alleles are spread over all cores of the computer. Reading the reads,
building tables and writing results is done by one core, so between the
long stretches a monitor of the computer shows one busy core. The
messages of a step end each long stretch with its time and the number of
threads ("Aligned 1,204,311 reads in 41.3 s on 8 threads").

When the page says "1 thread", point at it to see why:

- **The window does not let the page share memory.** Threads need
  memory that workers share, and a browser allows that only to a page
  loaded in a certain way; the page arranges it and loads itself once
  more on the first visit. Private windows of some browsers, and
  browsers set to keep no data of sites, do not go along. Reload once;
  if it stays at one thread, use an ordinary window.
- **The browser gave no shared memory of 4 GB.** The build for several
  threads works in a memory of one size. Close other tabs of the page.
- **The build for several threads is missing.** Only when you built the
  page yourself with a Rust that lacks the target:
  `rustup target add wasm32-wasip1-threads`, then `scripts/web-app.sh`.

A run of five seconds or more that had to work on one thread says so
above its results.

## When to use the command line instead

| In the browser | On the command line |
|---|---|
| All cores in a current browser; one thread in private windows of some browsers ([the page says how many and why](#threads)). | All cores of the computer. |
| At most 4 GB of memory for a step. The reads of a plate are not held in memory while a step works, so a step needs a small part of what the plate takes as text; tried with 1.8 million reads of 350 bases (splitting into donors, counting known alleles, finding new alleles). Finding new alleles needs more the more different sequences a plate holds. | The memory of the computer; the files stay on the disk. |
| `--assign-with blast` is not offered. Of the genomes at UCSC, `search genome` reads the regions with immunoglobulin genes; a whole genome has to be a file you add. | Everything. |
| Nothing is kept when the tab is closed. | Files in a folder, and a log of every run. |

For a first look, for teaching and for plates of ordinary size the browser
is enough. For routine work on many plates, [install the program](install.md).
