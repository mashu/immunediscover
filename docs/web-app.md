# In the browser

The program also runs in a web browser, with nothing to install:

**[Open immunediscover in the browser](https://mashu.github.io/immunediscover/app/)**

The page offers the steps of the usual work in their order, a form for
each, and a plate of 96 wells that fills in with the results. It is the
same program as on the command line, with the same options and the same
results. An installed program opens the same page by itself, without
the internet: see [The web app on your own computer](#the-web-app-on-your-own-computer).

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
| Merge read pairs | `preprocess merge-pairs` | nothing; only needed for paired-end runs. Its summary says what became of the pairs, shows [how the two reads of a pair agree](#how-the-two-reads-of-a-pair-agree), and the quality of the merged reads along the read as a curve |
| Split reads into donors | `preprocess demultiplex` | reads per well; wells with few reads are marked |
| Count known alleles | `search exact` | known alleles per donor; a donor that may hold reads of another well is [marked](#possible-spill-over) |
| Find new alleles | `discover alleles` | donors that carry a sequence outside the database |
| Chimeras | `analyze chimera` | nothing; its summary says which sequences are chimeras |
| Find D genes | `discover dgenes` | nothing; its summary shows the model of D genes and what it found |
| Locate on the genome | `search genome` | nothing; its summary shows where the sequences lie in the genome |
| Genotype donors | `analyze genotype` | heterozygous genes per donor; its summary counts by itself what is [undecided](commands.md#analyze-genotype), and the share of heterozygous genes is of all pairs of donor and gene |
| Haplotypes | `analyze haplotypes` | nothing; its summary shows the blocks of alleles that are inherited together |

Select a well to see its donor: reads, alleles and genotypes, and the
two indices by which its reads were told from those of the other wells.
Below the form of a step are its summary with charts, the tables it
wrote (to look at and to download) and the messages of the program. A donor whose well no table names is drawn
in a free place, and the note says so.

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
  steps before it are done, and the steps after it are not run. So does
  a step that [lets too few reads through](#a-step-that-lets-too-few-reads-through).

Afterwards every step is as if it had been run alone: open it for its
summary, its tables and its messages, and run it again with other
options if you like.

A step that only adds columns writes the table it was given with its
columns added. "Chimeras" writes the table of "Find new alleles" with
the answers added, and "Locate on the genome" takes the table of
"Chimeras" when that step has run, so its table holds the alleles, the
answers on chimeras and the places in the genome together. "Genotype
donors" and "Haplotypes" read the table of the last of these steps that
has run. Every step writes a file of its own; none
changes the file of another step.

The known alleles that "Count known alleles" counted go the same way
when no new alleles were looked for: "Chimeras", "Locate on the
genome", "Genotype donors" and "Haplotypes" take its table when "Find
new alleles" has not run. With both tables on the page, the one of
"Find new alleles" is suggested, and the other can be chosen in the
form of the step.

## Which step the page shows

A new analysis shows the step its files are for. With nothing on the
page that is the first step, "Merge read pairs". With merged reads and
their index sheet, where there are no pairs to merge, it is "Split
reads into donors". Once you select a step yourself, the page stays
with your choice.

An analysis that is opened again shows the last step, in the order of
the list, that ran to its end, with its summary.

## How well the wells were read

Once the reads are split into donors, the plate can be coloured by
more than the number of reads of a well. Choose the measure above the
plate.

- **Expected errors per read**: the median over the reads of the well.
  A well that stands out against its neighbours was read worse than
  they were.
- **Differing bases in the overlap**: for reads merged from pairs, the
  mean number of bases on which the two reads of a pair differed where
  they overlap. Every such base is a reading error of one of the two.
- **Reads with a differing base**: the share of the reads of the well
  whose two reads differed at all.

The last two are known when the pairs were merged by this page, which
writes into the name of every merged read how its two reads lay on each
other ([what the name of a merged read says](merge-pairs.md#what-the-name-of-a-merged-read-says)).
Pairs that were not merged reach no well, so a well does not show how
many of its pairs were left out.

### The colours of the plate

A measure with a good and a bad end is coloured from red to blue. Red is
the poor end: few reads, many expected errors, many differing bases,
many alleles with few reads. Blue is the good end. A well that is like
the usual well of the plate, the median, is pale grey, so that a plate
on which the wells are all alike stays pale and a well that stands out
is seen at once. Under the plate stand the values at the two ends of the
scale and the median. The ends are the wells farthest from the median,
and at least half the median away from it.

A measure that only says how much there is, such as the number of
alleles, runs through one colour: the stronger, the more. A well of
which nothing is known is an empty circle, and a well without reads has
a dashed rim.

For the reads, "Logarithmic scale" under the plate counts by factors: a
well with a tenth of the usual reads is then as far from the middle as
one with ten times as many. It shows the differences among the wells
with few reads when one well has very many.

## A step that lets too few reads through

"Merge read pairs" and "Split reads into donors" pass reads on to the
steps after them. When fewer than half of what went in comes out, the
step is shown as failed: its dot in the list is red, its note says how
much came through, and a row of ticked steps stops there. The step did
run, and its summary, tables and messages are there to find out where
the rest went. Change its settings and run it again; or, if little is
what you expect, run the next step yourself.

## What became of the pairs

The summary of "Merge read pairs" begins with the number of pairs, the
merged pairs, and the two most frequent reasons a pair was left out
for. Each of these figures has its share of all pairs as a bar. The
merged pairs are marked green when nine pairs in ten or more were
merged, amber below that, and red below half, which also fails the
step. A reason is marked amber when it takes a tenth of the pairs and
red when it takes half.

Point at the name of a reason, or at its share, for a note on it. The
note says what the reason means, which setting left these pairs out
and what it was set to in this run, and what the pairs have that were
left out. For the pairs whose reads differ too much that is the
number of bases at which they differ and the share of the overlap on
which they agree; for the reads with a base of low quality, the
quality of their least sure base. Each is given as the value in the
middle and the range of eight in ten, and drawn as a small plot: the
pairs left out and the merged pairs on one line, with the limit between
them. The dots lie as the pairs do, every dot standing for the same
number of pairs, which the plot names. Over them a box marks the middle
half, a line through it the range of eight in ten, and a mark the
median. The note on the pairs that differ too much ends
with how many pairs a lower "Min identity" would merge.

## How the two reads of a pair agree

The summary goes on with the two reads before they are merged, over
every pair whose reads overlap: the merged pairs and those left out
because their reads differ too much.

Three figures come first.

- **Overlap**: how many bases both reads cover, as the median and the
  range of eight pairs in ten, with a small chart of the pairs by
  length: a bar holds the merged pairs in green and, stacked on them in
  grey, the pairs left out for their differences; a dashed line marks
  the median. Point at a bar for its numbers. Compare the overlap
  between plates. A long overlap puts the poor ends of both reads
  inside it.
- **Bases that differ**: of the bases both reads cover, those at which
  they show different bases, and how many pairs have at least one.
- **Differences settled**: at a base where the reads differ, the one of
  higher quality is kept. The difference is settled when one read is so
  much surer that the kept base is wrong in fewer than 1 case in 100.
  The bar says in how many the R1 base is kept, in how many the R2
  base, and how many stay unsure because both bases are poor or both
  are sure of different things. Unsure bases go into the merged read
  with a low quality. Under the bar stands the mean quality of the R1
  base and of the R2 base where the two differ.

**The two reads, each from its first base** is one chart of both reads.
The sequencer reads one base after the other, and the later a base is
read, the less sure it is. Each read is therefore drawn from its own
first base: R1 from the left, and R2, which is read from the other end
of the fragment, from the right. The upper edge of the chart counts the
bases of R2, the lower edge those of R1. The two reads are set apart as
they lie in a merged read of typical length, the length of the middle
pair. In a shorter or longer fragment they lie closer together or
further apart by the difference, and their curves stay the same.

The two strips at the top say how many reads cover a base. A strip is
pale as high as the share of the reads that are long enough to have
that base, and solid as high as the share in which the other read shows
it too.
The solid part is where the overlap lies in this run, counted over the
fragments of every length: it rises steeply when the fragments are all
alike and slowly when they differ in length. A strip gets lower where
short fragments end, or where the unread end of a read is cut off.

Under the strips runs the quality of each read, and of the merged
read by its position from the first base. One line above the chart is
its key: a swatch and a few words for the lines, the bands around them,
the grey area of the overlap, the strips at the top and the rows below.
Point at an entry for what it means. The charts of the two limits have
such a key too: the curve, the dashed line of this run and the handle.

- The **line** is the median quality: half of the reads are surer at
  that base, half less sure. The line of the merged read is dashed.
- The **band** around a line holds the middle half of the reads: a
  quarter lie under it, a quarter above. A wide band means the reads
  differ much in quality at that base.
- A **dotted** line stands where fewer than a fifth of the reads have a
  base.

Where the two reads agree, the merged base is surer than either read,
so the line of the merged read lies above both in the overlap. Its band
is narrow there as long as at least three pairs in four agree; the few
pairs that differ show in the rows below. The shaded part is where both
reads have a base in a fragment of typical length.

The lower part shows how often the two reads show different bases, as a
share of the bases read twice, in three rows by what becomes of the
difference. A difference that one read settles is counted at the base
of the read that made the error. The three rows have the same scale, so
a row twice as high is twice as frequent, and lines mark round shares
on it; at the right of a row stands
how much of all differences it holds and at which bases of the read
most of them lie.

- **R1 is kept.** The R1 base is far surer than the R2 base, so R2 made
  the error. The kept base is wrong in fewer than 1 case in 100, and
  nothing is lost. The row follows the bases of R2 and usually rises
  towards its last bases.
- **R2 is kept.** The same the other way round: R1 made the error. The
  row follows the bases of R1.
- **Unsure.** Both bases are poor, or both are sure of different things.
  The better base is still kept, but it may be the wrong one. These are
  the uncertain bases that go into the merged reads: a high row here
  means the merged reads are less sure at those positions.

Point at the chart to read a base: where it stands in each read, its
quality there, the quality after merging, and how often the reads
differ and how the difference is settled. "Overlap" shows the part that
both reads cover alone, and the buttons R1, R2 and "Merged read" hide
or show a curve.

**How much the two reads may differ** is where the limit is chosen. The
curve says how many of all pairs agree on at least a share of their
overlap, which is what "Min identity" alone would merge with that value;
a dashed line marks what this run merged. When the run had "Max
differences" too, the text says how many pairs pass "Min identity" and
are held back by the number of differing bases alone. Move the handle on the curve or
with the slider, and "Merge again with Min identity …" runs the step
with that share as the only limit.

**The least sure base of a merged read** is where "Min quality" is
chosen. With this option a merged read is left out when any of its
bases has a quality below the limit. The quality is that of the merged
read: in the overlap it is worked out from both reads, so a base on
which the reads differ and that stays unsure counts. The curve says how
many of all pairs would still be merged at each limit, from none to
42, with what a quality stands for along the top. A limit of 20 keeps
the reads without a base that is wrong more than 1 time in 100. Move
the handle, and "Merge again with Min quality …" runs the step with it.
In the form the field stands with the main options, says when a value
cannot be right, and offers 10, 20 and 30 to pick.

**Pairs of this run, base by base** shows single pairs as the program
merged them. The bars count the pairs in one of two ways: by the share
of the overlap on which the two reads agree, which is what “Min
identity” limits, or by the number of bases on which they differ, which
is what “Max differences” limits. The chart opens on the measure that
limited the run, and the two buttons above it switch between them. In
either view the merged pairs are green and the pairs left out are
stacked on them in grey, and a dashed line marks the limit of the run.
Choose a bar on the chart or with the slider. Up to ten pairs of the
run from that bar are shown, picked by chance, and the same ones every
time.

Each pair is drawn as three reads, a base to a column: R1, R2 turned
around so that it reads the same way, and the merged read. A bar over
or under every base gives its quality, with a line at 20.

- The shaded columns are the overlap.
- A marked column is a base on which the reads differ. The base in bold
  is the one that was kept, the red one was not. A column where either
  read has N is not marked: as for the program, an unread base is no
  difference.
- An underlined base of the merged read stays unsure: its quality is
  under 20.

Where the reads agree, the merged base is surer than either read and
its bar is higher. Where they differ, the kept base gets a lower
quality than it had, because the other read speaks against it. Point at
a base for a note on it: the base and the quality in each read, how
often a base of that quality is wrong, and which base was kept. Where
the reads differ, one of them is wrong, and a bar splits the cases by
which one: the share in which the kept base is the wrong one is what
its new quality says. A kept base that is the wrong one 1 time in 50
has quality 17. Under the bar the note works it out step by step. Each
read gives a chance that its base is wrong, from the quality of that
one base and nothing else (quality 26 is a chance of 0.0025). From the
two chances follows the chance that the kept base is wrong, and that
chance, written as a quality, is the quality of the merged base.

A pair that was left out is shown with the read it would have given.
Under it stands which limit it misses and which it keeps, for example
that the reads differ at 8 bases where at most 5 are allowed, while the
share of the overlap that agrees would be enough. "Whole reads" shows
the reads from end to end, and a pair scrolls sideways.

"Min identity" and "Max differences" limit how much the reads may
differ. The reads must agree on 0.9 of the overlap unless you change
"Min identity". "Max differences" is empty, which means no limit on the
number of differing bases; a number there is a second limit that a pair
must keep as well. usearch has 5, which is strict for long overlaps.
[`preprocess merge-pairs`](merge-pairs.md#how-much-the-two-reads-may-differ)
has the reasoning.

## Possible spill-over

After "Count known alleles" a line above the plate says how many donors
may hold reads of another well. "Show the wells" in that line, or
"Possible spill-over" among the measures, shows where:

- **The marked wells** have an amber ring and a number: the alleles with
  few reads that were found in the well.
- **An arrow** points to a marked well from the well those alleles
  belong to.
- **The wells the reads may come from** are coloured, and they alone:
  the more reads of theirs may lie in other wells, the stronger the red.
  The reads counted are those, in the marked wells, of the alleles that
  are put down to the well. "Logarithmic scale" under the plate helps
  when one well gave far more than the others.

The other views of the plate show neither rings nor arrows.

A donor is marked when what its well shows is at least 10,000 times
likelier with some reads of one other well than without: the alleles of
that well which this donor lacks are here in few reads, most of them,
and in the other wells of the plate they are not.
[`search exact`](commands.md#possible-spill-over) has the rule in full,
and [how far to trust it](commands.md#how-far-to-trust-a-mark).

Select the marked well. Its note first goes through the rule in three
steps, and says at each step what was found for this donor: how many
alleles with few reads it has, how many times likelier they are with
reads of the likeliest other well, and which wells are named for it. Two
tables then show what the mark rests on.

"Which well explains them" lists the wells that carry some of the
donor's alleles with few reads, the likeliest first. Beside each stands
how many of these alleles it carries, and a second count: of the alleles
which that well would bring, those its donor has and this donor lacks,
how many are found here. The reads of a well bring all its alleles, so
for the well they come from nearly all are found, and for a well that
only shares some common alleles many are missing. "Times likelier" puts
both together, with how much each allele can tell. When another well
explains the alleles nearly as well as the one that is named, less than
ten times worse, the note says so: the reads may then come from that one
as well.

Under it the alleles are listed one by one, with their reads and their
share of the reads in this well and in the other. Select another well in
the first table to hold the alleles against that one. The column "Wells"
says how many wells carry the allele: an allele of one or two wells
points to them, an allele of most wells says little. "Few elsewhere"
says how often the wells that do not carry the allele show it in few
reads all the same: an allele that has few reads in many wells is read
poorly, and says little of this one. Alleles in bold are reported as
alleles of this donor, and are the ones that may not be its own; the
others have too few reads to be reported.

A well without a mark that has alleles with few reads offers the same
under "Show them", with how far it is from the limit.

A result of version 0.13 or before was marked by another rule: far more
alleles with few reads than the other donors, most of them alleles of
one other well. Such a result opens with its marks, and the note says so
and shows what the result has. Run the step again to have the wells
weighed by the rule above.

The plate can also be coloured by "Alleles with few reads", to see the
donors that have many without being marked. An allele has few reads in
a donor when it has at least three reads and less than half the reads
of the main allele of its gene there.

In the note of any well, the table of the donor's alleles marks these
alleles: the row is tinted and the allele carries the tag "few reads".
Point at the tag for the rule and for the numbers of that allele: its
reads beside those of the main allele of the gene. A line above the
table says how many of the donor's alleles with few reads are in the
table; the others have too few reads to be reported, and are listed
under "Show them".

The mark changes no result. If you decide that the well cannot be used,
[exclude the donor](#excluding-donors-and-alleles) at this step.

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
([table exclude](commands.md#table-exclude)). Until they are, the step
passes nothing on: the steps after it are never given the excluded rows
because the sorting was slow or did not work. Should it fail, the tab
"Excluded" says why and has the button "Sort them again", the next step
says that it has nothing to read from this one, and ticked steps stop
there.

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

The tick under the heading "Included" stands for all the rows of its
table. It is ticked while every row is included and shows a dash while
some are excluded. On a table with excluded rows it brings them all
back; on a table with every row included it excludes them all.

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

The known allele is taken from the FASTA file the step was run with,
read by the rules by which the program reads a database ([allele
database](inputs.md#allele-database-fasta)). A file the program refuses
is refused here too, and the row says why, with the line or the allele:
an allele without a name, a gene or a sequence, a letter other than A,
C, G, T and N, a name that stands twice, a `>` that does not begin a
line, a carriage return inside a line, text that is not UTF-8.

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

What a difference does to the protein is read from the two sequences
codon by codon: two differences in one codon are one change ("Gln to
Tyr", with the two codons beside it), a codon that becomes a stop says
so, and bases added or missing in threes add or remove amino acids
("Phe is added after codon 1", "Val is missing"). Bases added or
missing otherwise shift the reading frame; the change says from which
codon on, and up to where the frame is restored or to the end of the
sequence.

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

The page reads the sheet by the rules of the program ([index
sheet](inputs.md#index-sheet-which-indices-belong-to-which-donor)): it
is a table, separated by tabs or, when its first line holds no tab, by
commas, and its first line names the three columns; a blank line after
it is a well without indices and keeps the place of every row after it.
A sheet the program refuses is not drawn, and a note above the plate
says why: for a fault of the table, with its line (a line with a cell
too many or too few, a sheet that starts with an empty line, a cell of a
comma-separated sheet that runs over two lines, text that is not UTF-8),
and otherwise with its row (an index that is no bases, a quotation mark
in a tab-separated index among them, one index without the other,
indices without a donor or with a donor of blanks only, two rows that
one read could be given to). When the sheet
is not the one the reads were split by, so that a well was given the
reads of another donor or of other indices, the plate shows the wells
that were given reads and says which well differs. A donor that sits in
two wells is drawn in both, and the arrows and rings follow the well,
not the name of the donor.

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
told from the sequence. Where a place holds bases that were not read (an
N in the genome or in the sequence), the table says how many: nothing is
known of them, and such a sequence is not counted as unchanged.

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
fixed number of bases, a spacer 12 or 23 on each side, as the known genes
of the plate show; the gene lasts as long as it likes. The lengths of the
known genes are drawn; others are tried as well, as unlikely ones. Each part is always followed by the next:
the arrows carry a 1, the probability of going on. The row may begin at
any base of a read. Point at a part or an arrow for what it is and what
was estimated for it.

**What is estimated.** Three things, all counted in the known D genes
of the plate with their signals as the reads show them: the probability
of each base at each position of the signals, the probability of each
base inside a gene, and the probability of each length of a gene. A gene counts
once, however many donors carry it, and genes with nearly the same
signals, copies of one gene, count once together
([what the model is learned from](commands.md#what-the-model-is-learned-from)).
To every count a little is added, so that a base or a length no known
gene has is rare and not impossible. The
order of the parts and the lengths of the signal parts are given.

**What is used for what.** Where the gene lies in a read is decided by
the whole row: nonamers, spacers, heptamers, and the length and bases of
the gene. Whether a read holds a D gene at all is decided by the two
heptamers and two nonamers alone, each pair a spacer apart, and each of
the two signals must fit better than random bases do. The bases of a
spacer do not count here: they differ from gene to gene, the model knows
only those of the known genes, and a gene it has not seen would be held
against them.

**The letters under a signal part.** For every position the model has
counted the bases of the known D genes. The letters of a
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

## Haplotypes

Genes that sit close together on a chromosome are usually passed on as
one piece. The step "Haplotypes" works out which alleles of neighbouring
genes are inherited together in this way, and how many chromosomes of
the cohort carry each combination
([`analyze haplotypes`](commands.md#analyze-haplotypes)).

The summary is laid out stretch by stretch. A **stretch** is a run of
neighbouring genes that is inherited as one piece.

**Blocks.** Each row is a block: alleles of the stretch that are
inherited together ([what a block is](commands.md#blocks)). The genes of
the stretch are the columns, in their order along the chromosome. A
block has an allele under some of them and a dot under the others, where
it says nothing.

- **Chromosomes** is the number of chromosomes of the cohort that carry
  all alleles of the block. Every donor has two.
- **Support** says how far to trust the block, as a word and a number.
  The number is the donors in whom one chromosome is sure to carry all
  its alleles. Support is strong from 5 such donors, moderate for 3 or
  4, and weak for fewer. Hold the pointer over it to read what the
  number means and how often blocks with that support were real in
  simulated cohorts.
- **The alleles.** The most common allele of a gene is written plainly.
  Its other alleles are tinted, each in a colour of its own, so that
  blocks that differ at a gene stand apart. "none" means that the
  chromosome has no allele of the gene. The colours are explained above
  the first stretch.

The six blocks on most chromosomes are shown; a button below them shows
the rest. The **?** beside the introduction explains how all this is
worked out.

**Whole haplotypes.** Open this fold to see what the chromosomes carry
at every gene of the stretch: one row per **haplotype**, with the same
columns. Haplotypes on fewer chromosomes than the form asks for are in
the table of the step, and are not drawn. Genes that go with no
neighbour are named below the stretches.

**What sits on the same chromosome as an allele.** Choose an allele in a
block or a haplotype. The rows without it fade, and a table lists, for
every other gene of the stretch, the alleles found on the chromosomes
that carry the chosen one:

- **Chromosomes** and **Share** say on how many of those chromosomes the
  other allele is found as well.
- The mark on the bar, and **If unrelated**, say what would be found if
  the two alleles had nothing to do with each other. A common allele is
  beside almost anything, so a high share alone means little. A bar that
  runs well past the mark means the two are inherited together.
- **Support** counts the donors in whom the two are sure to sit on the
  same chromosome, not one on each.

Choose the allele again to return to all rows.

**Two alleles of one gene in the same donors.** Listed below the
stretches when there are any. A chromosome is taken to carry one allele
of a gene. When two alleles of one gene keep being found in the same
donors, either the gene is present twice on a chromosome, or one of the
two is not a real allele: a copy of the other with an error, or a
sequence from another gene. The haplotypes around such a gene are less
reliable. If one of the two is doubtful,
[exclude](#excluding-donors-and-alleles) it at the step that found it,
and run this step again.

**The order of the genes** is read from their names
([the rules](commands.md#the-order-of-the-genes)). For a species or a
locus whose names do not tell the order, add a text file with one gene
per line to the page, and choose it under "Order of the genes" in the
form.

Besides its table of haplotypes, the step writes four more:
`haplotypes-blocks.tsv` with the blocks,
`haplotypes-of-donors.tsv` with the two haplotypes of every donor,
`haplotypes-pairs.tsv` with the alleles that sit on the same chromosome
two at a time, and `haplotypes-same-gene.tsv` with the alleles of one
gene found in the same donors.

## With your own files

Add files with "Add files" or drop them on the page. For the index sheet,
"Download a template" in the step "Split reads into donors" gives a
table with a row for every well of a plate to fill in. A step does not need
the steps before it: with a table from an earlier analysis you can start
at "Count known alleles", "Find new alleles" or "Genotype donors"
directly. The files are those of the command line, described in
[Input files](inputs.md).

A file with the name of one you added before takes its place. A file with
the name of a result does not: the result stays, and your file is listed
with `-added` in its name (`alleles.tsv.gz` as `alleles-added.tsv.gz`).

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
terminal, quoted where a shell would read a word otherwise (a blank, a
`*`). A field that takes several values takes them separated by blanks.
A value that begins with a minus, such as a donor called `-5`, is joined
to its option with `=`, the option once for each value
(`--donors=-5 --donors=D2`), and a file whose name begins with a minus
comes after `--`; the program reads both as it reads the others.

"All commands" lists everything else the program does (`search heptamer`,
`discover dgenes`, the `table` and `fasta` commands) with the same kind of
form.

## An analysis is kept

What you set, what the steps wrote and what they said is kept on the
computer the analysis was run on, in the storage the browser has for this
page. Open the page again, in the same browser on the same computer, and
the analysis you worked on last is there as you left it: the steps that
are done, their results and their summaries. Nothing has to be run again
to look at them. It opens on [the last step that ran](#which-step-the-page-shows).

"Analysis", at the top on the left, has three things to do:

- **New analysis** puts the analysis away and gives an empty page for
  another plate.
- **Open an earlier analysis** lists the others that are kept, with the
  name of the plate, the day they were last worked on, the steps that are
  done and their size.
- **Delete this analysis** removes it from the storage of the browser,
  with all its files. It asks a second time, because what is deleted is
  gone.

The analysis on the page is kept before another takes its place. When it
cannot be kept, as when the storage is full, or when a file that a step
wrote is not among what is kept (below), nothing is thrown away: the
page stays as it is, "Analysis" says what would be lost, and **Go on
without it** or **Stay here** is for you to choose. Free some room, for
example by deleting an earlier analysis, and the next change keeps it.
The browser also asks before it closes a page with something that is not
kept yet, or with a step that is running.

While an analysis is being opened, a line at the top says so, and the
rest of the page waits; **Cancel** leaves the page as it was. No other
analysis can be opened while a step is running: stop the step, or wait
for it. What a step writes always belongs to the analysis it was
started in. The one piece of work that does not hold up the page is the
sorting of rows after a change of [what is
excluded](#excluding-donors-and-alleles): when another analysis is opened
meanwhile, its result is dropped, and the rows are sorted when the first
one is opened again. What you excluded is kept.

A step that is run again computes nothing when its result is already
there: the same settings on the same files
([A result that is already there](commands.md#a-result-that-is-already-there)).
So an analysis can be taken up where it was left, and only what is new is
computed.

Reads that you added from your disk are not copied when they are larger
than 200 MB: they are still on your disk. The analysis names them, and
only a step that reads them needs them added again. Everything the steps
wrote is kept, whatever its size, with two exceptions:

- **The work folder of the program is not kept.** "Find new alleles"
  leaves files in `.immunediscover/` that it finds again when it runs
  once more (`--work-dir`, [Files](discover-alleles.md#files)). They are
  not listed on the page and not kept; a step that needs them makes them
  again.
- **A file is kept under its own name.** A name that begins with a dot
  or a minus, has a blank at either end, holds a character that is not
  seen (a mark of the direction of writing, a space of no width, a soft
  hyphen) or is longer than 255 bytes, and a file below more than five
  folders, cannot be kept. The rest of the analysis is kept, and
  "Analysis" names such a file. The same rule holds for the [folder of a
  server](#a-folder-for-the-analyses), which takes no other names.

What an analysis holds that the page does not have when it is opened
stays part of it, and "Analysis" names each such file with the reason:

| The page says | What it means |
|---|---|
| Not kept, because larger than 200 MB (500 MB in a folder of a server) | The file was not copied. A file you added is still on your disk: add it again to run a step that reads it. A file a step wrote is there again once the step has run again. |
| Not kept, because … takes no file of its name | See above. Rename the file and add it again. |
| Kept, but could not be read when the analysis was opened | The file is still kept; the reason follows (for a folder of a server: it did not answer). Open the analysis again to try once more. |
| Kept once, and no longer in … | The file was removed from the storage or the folder by something other than the page. |
| Not the file that was kept | The file that lies there has another size than the one that was kept, so something other than the page wrote it. It is not opened, and stays where it is. Add the file again, or run the step that wrote it. |

Such a file stays named when the analysis is kept again, until it is
added again or a step writes it again, and a file that could not be read
is not removed.

**An analysis is kept as a whole or stays as it was.** Files that were
kept before are not written over. What is new is written beside them,
the description of the analysis is written last, and only then are the
files removed that it no longer needs. When the tab is closed halfway,
the storage is full or the server stops, the analysis is there as it was
kept the time before. For a moment both versions of a changed file need
room.

**One page keeps an analysis at a time.** Two tabs with the same
analysis, or with a folder of a server two browsers, would otherwise
mix the settings of one with the tables of the other. A page writes
only when the analysis is still as that page opened or last kept it.
When another page changed it since, the page changes nothing and says
"Not kept: it was changed in another tab or browser after it was opened
here", with two buttons: **Keep as a new analysis** keeps what is on
this page beside it, and **Open the kept one** puts the kept analysis on
the page (what was changed on this page since is then not kept, and the
page asks first). When another page deleted it, only the first is
offered. Looking at an analysis, without changing it, writes nothing.
Two tabs of one browser take turns. With a folder of a server, the server
sees to it: it replaces the description of an analysis only while it is
still the one the page read, so of two browsers that keep one analysis at
the same moment one is taken and the other is told.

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

A group shows its name and the number of its files until it is
selected; only the files you added are listed from the start. In "Reads
prepared" and "Results" the files are listed step by step, and a step
unfolds in the same way. Once the page holds more than a few files, a
field above the groups finds a file by its name: type one word or
several, and only the files with all of them in their name are listed.

Every file has a download button; "All as .zip" beside the name of an
open group downloads the files of the group in one file. Above the summary of
a step that has run stand the files that run wrote, each a button that
downloads it. Files that together are larger than 4 GB do not fit one
.zip and are downloaded one after the other.

A table is shown by its first 300 rows, each cell with the text the
program reads in it: the text between two tabs, as it stands in the
file, a quotation mark included ([tables](inputs.md#tables)). A table
the program refuses is not shown, and the page says why, with the line:
a line with a cell too many or too few, an empty line in a table of
several columns, a first line that is empty or names a column twice or
not at all, a carriage return that no line feed follows, text that is
not UTF-8. It can still be downloaded. The log is shown as text, by its
first lines. The table of reads that "Split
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

## When the page is updated

The page on the web changes whenever the program does. A page opened or
reloaded after a change is the new version as a whole: the page, its
code and the program change together, and the browser never runs part
of one version with part of another, whatever it kept from earlier
visits.

A tab that was open during the change still has the version it was
opened with, and the server no longer has the files of that version.
The tab finds that out itself: before it starts a step or loads the
example plate, and whenever it is shown again, it asks the server which
version the page is now. When it is another, a band at the top of the
tab says so:

> This page is of an earlier version of immunediscover than its server
> has now, so no step is started here. Reload the tab; your analysis is
> kept.

The step is not started, so nothing runs with parts of two versions.
"Reload the tab" loads the new version, and the analysis is there again
as it was ([An analysis is kept](#an-analysis-is-kept)). A step that was
already running when the page changed runs to its end: it loaded all it
needs when it started.

The page of [`immunediscover serve`](#the-web-app-on-your-own-computer)
does the same: a tab that was open while the program was updated and
started again finds that the server has another build, and says so.

When the server cannot be asked (no network, or no answer within three
seconds), the step starts as before: the question never holds up work.

An analysis kept by version 0.16.0 or before opens as it was, but the
tables its steps wrote name the donor `case`, where the tables of now
have `donor` ([Names of earlier versions](columns.md#names-of-earlier-versions)).
The page does not read such a table as if it had the new names: the
plate and the summary of the step say that the column is called
otherwise since 0.17.0. Run the step again, and the tables are of this
version. What was entered in the form of a renamed option is kept under
its new name.

## The web app on your own computer

An installed program brings the page with it. One command opens it:

```
immunediscover serve
```

```
immunediscover 0.17.0 is open at http://localhost:8765/
Press Ctrl+C to stop.
```

Open the address in a browser on the same computer. The program hands
out the page for as long as it runs; Ctrl+C in the terminal stops it.

The page is the one the program was built with. It has the version of
the program and stays as it is until the program is updated, while the
page on the web is always the newest. It needs no internet: only the
step "Locate on the genome" still asks the UCSC server for stretches of
the genome. The analyses run in the browser, exactly as on the web and
with the same limits ([When to use the command line
instead](#when-to-use-the-command-line-instead)).

A browser keeps the analyses of every address apart. The analyses kept
at `http://localhost:8765/` are there whenever the page is opened at
that address, also after the program was updated. They are not the ones
kept on the page on the web, and under another port the page starts
with none. For that reason the port is the same every time, and when it
is taken the program says so instead of choosing another. `--port` sets
another port.

### A folder for the analyses

```
immunediscover serve --work-dir analyses
```

```
immunediscover 0.13.0 is open at http://localhost:8765/
Analyses are kept in /home/you/analyses
Press Ctrl+C to stop.
```

With `--work-dir` the analyses are kept in a folder of the computer that
serves the page, and not in the storage of the browser. The folder is
made when it is not there. Every analysis has a folder of its own in
it, named after the day and the time it was begun:

```
analyses/
  2026-03-09-141502-k3x9qa/
    analysis.json                 what was set and run, the name of the plate,
                                  and the files of the analysis
    files/
      indices.tsv                 the files of the analysis, under the
      merged.fastq.gz             names the page shows them by
      merged.fastq.gz.pairs.tsv
      split/donor-01.fastq.gz
    files-1773065822114-k3x9qa2m/
      merged.fastq.gz             what was written later, or again
      immunediscover.log
```

`files/` holds what the analysis was first kept with. What a step writes
later goes to a folder of its own for each time the analysis is kept,
`files-` and the time it was written (in thousandths of a second since
1970), so that nothing that is kept is written over. A file is there
once: the older one is removed when the new one is kept. `analysis.json`
says for every file which folder it is in (`folder`; `files` where it
says none, as in analyses kept by earlier versions).

The work folder of the program (`.immunediscover/`) is not kept, and a
file whose name the folder does not take is named in `analysis.json`
and not sent ([An analysis is kept](#an-analysis-is-kept)).

These are ordinary files: copy them from there, or read them with other
programs. On the page, "Analysis" works as it is described under
[An analysis is kept](#an-analysis-is-kept). Five things differ:

- **Every browser finds the analyses.** Whoever opens the page sees the
  analyses of the folder under "Open an earlier analysis" and can open
  or delete each of them. A browser starts with the analysis it worked
  on last, and with an empty page when it has none.
- **Files are sent to the serving computer.** The files you add and
  what the steps write go to the folder. The header of the page says
  "Your files are kept on the server of this page", with an orange
  lock, where it otherwise says "Your files stay on this computer" with
  a green one.
- **A file may be 500 MB at most.** A larger file is not sent, and the
  server takes none. It stays on the page until the page is closed, and
  "Analysis" lists it. When the analysis is opened again, a file you
  added has to be added again, and a file that a step wrote is there
  again once the step has run again.
- **Opening an analysis fetches its files.** The steps run in the
  browser, so the files of an analysis come from the folder when it is
  opened. From another computer that takes as long as copying them. A
  file that does not arrive is named, and stays part of the analysis.
- **Two browsers can open one analysis.** The one that keeps it second
  changes nothing and is told, as two tabs are ([An analysis is
  kept](#an-analysis-is-kept)).

When the folder cannot be written to, or the server was stopped, the
page says under "Analysis" that the analysis was not kept, and why in
the words of the server. The next change tries again.

### What the server takes

The server reads every request whole before it does anything, and does
nothing with a request it cannot read whole and exactly. It answers
such a request with a status and a sentence that says why, and changes
nothing in the folder:

| Request | Answer |
|---|---|
| A head (the lines before the content) longer than 16 KB. A browser sends more only when the cookies it keeps for the address have grown large. | 431 |
| A head that breaks off before its end, or one that does not arrive within 30 seconds. | 400, 408 |
| A head without the name of the server (`Host`), with two names or two lengths, or with a length that is not written in digits. | 400 |
| Content sent in a coding (`Transfer-Encoding`, such as chunks) instead of with its length. | 501 |
| A file without its length, or larger than 500 MB. | 411, 413 |
| A file that arrives shorter than its length, that waits more than 30 seconds for its next piece, or that comes more slowly than 32 KB a second on the whole (500 MB in a little over four hours). | 400, 408 |
| A name the server does not answer to, or a request from a page of another site. | 403 |
| A name in the folder that is no plain name (below), or that lies more than eight folders deep. | 400 |
| A file to be written where a file of the same analysis needs to be a folder, or the other way round, and a file whose analysis was deleted while it arrived. | 409 |
| A file that is to replace one that the page read (`If-Match`), or to be the first of its name (`If-None-Match: *`), when another lies there by now. | 412 |

A plain name is at most 255 bytes, does not begin with a dot or a minus,
has no blank at either end, no `/` or `\`, and no character that is not
seen: no control character, no mark that turns the direction of writing,
no space of no width, no soft hyphen. The names the page gives its files
are kept to the same rule.

A file is written under a hidden name beside its place (`.part-…`) and
takes its name only once it has arrived whole, so a file that broke off
leaves the one that was there, and nothing of its own. An analysis that
is deleted is gone at once with all its files, and a file that is still
on its way to it is not written: the folder gets a hidden name
(`.immunediscover-deleted-…`) and is then removed from the disk. What a
stopped server left under such names is removed when the server starts
again.

A folder belongs to one server: the server holds a lock on it (the
hidden file `.serve.lock`, which says that it is a lock of
immunediscover and holds the number of its process) for as long
as it runs, and a second server started on the folder is refused before
it touches anything, with the number of the process of the first. Stop
that server first, or give the second another `--work-dir`. The lock of a
server that was stopped is replaced when the next one starts.

Every answer also tells the browser what the page may do, as a
`Content-Security-Policy`: load its own files and nothing from other
sites but the genomes of UCSC, compile its own program, run no script
that is written into a page or brought from elsewhere, and be shown in
no frame of another site (`frame-ancestors 'none'`). With it come
`X-Content-Type-Options: nosniff` (a file is taken for what the server
says it is) and `Referrer-Policy: no-referrer` (no other site learns the
address of the page). The page on the web carries the same policy in
its `index.html`, since a server of static files sends no such header;
only the part about frames cannot be said there.

The server answers 64 connections at once, or fewer when it may hold
few files open (`ulimit -n`): as many as leave every connection room
for the three files it opens at most, beside 16 for the server itself.
With `ulimit -n 40` that is 8. A further connection waits until one of
them ends, so that no request fails for want of a file. A connection
that sends nothing is closed after 30
seconds, without an answer and without a line in the terminal: browsers
open such connections ahead and close them unused. So connections that
say nothing keep a browser waiting for 30 seconds at most. When
the computer allows the server
no more open files all the same, the server says so once in its
terminal and tries again a quarter of a second later. It also prints there, for every
request it refused or could not carry out (other than one for a file
that is not there), the request, the status and the reason.

### From another computer

`--host` names the address of the computer that the page is served on,
for a program that runs on a server: `--host 0.0.0.0` stands for every
address the server has. Opened from another computer in this way, the
page works on one thread and keeps no analyses, because a browser allows
shared memory and storage only to a page of its own computer or to one
sent over `https`. With `--work-dir` the analyses are kept all the same,
since they lie in the folder of the server.

The server answers to the names it knows, and to no other: started
without `--host`, to `localhost`, `127.0.0.1` and `[::1]`; with `--host`,
also to every address of the computer written in digits
(`http://10.1.2.3:8765/`) and, when `--host` gives a name, to that name
(`--host server.lab` for `http://server.lab:8765/`). A page of another
site cannot point a name of its own at the server and so reach the
analyses (DNS rebinding). Any other name is refused with a message that
says by which address to open the page. The port is not compared, so a
tunnel may bring the page to another port.

The server asks for no password. With `--host` and `--work-dir` together,
everyone who can reach the address can open, change and delete the
analyses of the folder: use the two together only on a network you
trust. What is kept out is a page of another site that is open in the
same browser: the folder answers only requests whose `Origin` and
`Sec-Fetch-Site`, where the browser sends them, name the page of the
server, and a page of another site cannot make its browser say
otherwise. A program on the serving computer that sends neither header
is answered (a script with `curl`, say). That is no gap: a program of
yours can read and change the files of the folder directly anyway. Other users of that
computer reach the folder through the server as well, whatever its
permissions say: on a computer shared with others, serve only a folder
they may see.

A tunnel gives the page of a server without these limits, and to
nobody but those who can log in to the server. Start `immunediscover
serve` on the server without `--host`, and on your own computer run:

```
ssh -L 8765:localhost:8765 name-of-the-server
```

`http://localhost:8765/` in your browser is then the page of the server.

Either way the analysis runs in your browser, on your computer, with the
files you give it there. The server hands out the page and, with
`--work-dir`, keeps the analyses.

## When to use the command line instead

| In the browser | On the command line |
|---|---|
| All cores in a current browser; one thread in private windows of some browsers ([the page says how many and why](#threads)). | All cores of the computer. |
| At most 4 GB of memory for a step. The reads of a plate are not held in memory while a step works, so a step needs a small part of what the plate takes as text; tried with 1.8 million reads of 350 bases (splitting into donors, counting known alleles, finding new alleles). Finding new alleles needs more the more different sequences a plate holds. | The memory of the computer; the files stay on the disk. |
| `--assign-with blast` is not offered. Of the genomes at UCSC, `search genome` reads the regions with immunoglobulin genes; a whole genome has to be a file you add. | Everything. |
| The analysis is kept in the storage of the browser on that computer, reads larger than 200 MB only by name ([An analysis is kept](#an-analysis-is-kept)); with `serve --work-dir`, in a folder of the serving computer, files up to 500 MB. | Files in a folder, and a log of every run. |

For a first look, for teaching and for plates of ordinary size the browser
is enough. For routine work on many plates, [install the program](install.md).
