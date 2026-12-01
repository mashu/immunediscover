# In the browser

The program also runs in a web browser, with nothing to install:

**[Open immunediscover in the browser](https://mashu.github.io/immunediscover/app/)**

The page offers the steps of the usual work in their order, a form for
each, and a plate of 96 wells that fills in with the results. It is the
same program as on the command line, with the same options and the same
results.

## Your files stay on your computer

The program runs inside the browser tab, on your own computer. The page
opens the files you give it where they are; nothing is uploaded, and the
page loads nothing from other sites. Closing the tab ends everything, so
download the results you want to keep.

## Trying it

"Load the example plate" gives a made-up plate of 96 wells: reads, an
index sheet and a database of V alleles, with two alleles in the donors
that are not in the database and some neighbouring genes that are
inherited together. Run the steps from top to bottom:

| Step | Command behind it | What the plate shows afterwards |
|---|---|---|
| Merge read pairs | `preprocess merge-pairs` | nothing; only needed for paired-end runs |
| Split reads into donors | `preprocess demultiplex` | reads per well; wells with few reads are marked |
| Count known alleles | `search exact` | known alleles per donor |
| Find new alleles | `discover alleles` | donors that carry a sequence outside the database |
| Genotype donors | `analyze haplotype` | heterozygous genes per donor |
| Alleles carried together | `analyze cooccurrence` | nothing; its summary shows groups of alleles along the locus |

Select a well to see its donor: reads, alleles and genotypes. Below the
form of a step are its summary with charts, the tables it wrote (to look
at and to download) and the messages of the program.

## Where a new sequence differs

In the summary of "Find new alleles", select the name of a sequence that
is not in the database. A row opens with the allele of the database it is
nearest to, drawn as a bar with a pin at every difference; a table of the
differences (which base changed, is missing or was added); and the bases
around each difference, the new sequence under the known one. "The whole
alignment" shows all of it.

To have the framework regions (FR1 to FR3) and the
complementarity-determining regions (CDR1 to CDR3) marked, add a FASTA
file of the alleles **with IMGT gaps**: sequences in which every base
stands at its IMGT position, with dots where an allele has no base, as
IMGT distributes its reference sets. The page recognises such a file by
its dots; it is not an input of any step. One allele per gene is enough:
an allele that is not in the file takes the numbering of another allele
of its gene. With the regions, the table also names the region and the
IMGT codon of every difference and what it does to the protein (for
example "Cys to Phe"). The example plate comes with such a file.

When the nearest allele is itself one that was found earlier (its name
ends in `_S` and digits) and the allele without that ending is in the
database, the comparison with that allele follows the first.

## Alleles carried together

Genes that lie close on a chromosome are inherited in one piece, so
their alleles turn up in the same donors. The step "Alleles carried
together" compares every pair of alleles over the donors
([`analyze cooccurrence`](commands.md#analyze-cooccurrence)) and its
summary joins the pairs into groups: candidates for stretches of
chromosome that many donors share. A new allele that belongs to such a
group, beside known alleles of the genes next to it, is carried the way
a real allele is.

**Groups along the locus.** Every row is a group. Genes stand from left
to right as they lie on the chromosome, as far as their names tell (see
below); genes without an allele in any group are left out, and three
dots stand where genes were left out between two that are shown. The
band between two alleles is drawn through when the two go together by
themselves and dashed when they are in the group only by way of other
alleles.

**The controls above it.**

- *Go together at least this strongly* sets how strong the correlation
  between two alleles must be to join them (`rho` of the result table: 1
  for alleles always in the same donors, 0 for alleles together no more
  often than chance brings about). Low values join long chains of
  loosely connected alleles; high values leave only alleles that are
  almost never apart.
- *Leave out pairs that chance explains* drops the pairs whose `q_value`
  is above 0.05. With few donors two rare alleles land in the same
  donors now and then for no reason; this switch keeps them out.
- *First* orders the groups: the strongest (the mean correlation over
  all pairs of a group), the largest, or along the locus.

**The chosen group.** Below the rows: how many donors carry all of its
alleles, some or none; a square per donor and allele, filled where the
donor carries the allele; and the pairs of its alleles with the number
of donors that carry both beside the number expected by chance.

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

## With your own files

Add files with "Add files" or drop them on the page. A step does not need
the steps before it: with a table from an earlier analysis you can start
at "Count known alleles", "Find new alleles" or "Genotype donors"
directly. The files are those of the command line, described in
[Input files](inputs.md).

Every form shows a few options first. "More options" holds all the others,
in the groups of the command's `--help`, each with its explanation. A
field left empty uses what the program would use; the value is shown in
grey. Under the form stands the same command as it would be typed in a
terminal.

"All commands" lists everything else the program does (`search heptamer`,
`discover dgenes`, the `table` and `fasta` commands) with the same kind of
form.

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
| At most 4 GB of memory; a plate with many millions of reads will not fit. | The memory of the computer. |
| `--assign-with blast` is not offered, and `search genome` needs the genome as a file. | Everything. |
| Nothing is kept when the tab is closed. | Files in a folder, and a log of every run. |

For a first look, for teaching and for plates of ordinary size the browser
is enough. For routine work on many plates, [install the program](install.md).
