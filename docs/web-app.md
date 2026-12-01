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
that are not in the database. Run the steps from top to bottom:

| Step | Command behind it | What the plate shows afterwards |
|---|---|---|
| Merge read pairs | `preprocess merge-pairs` | nothing; only needed for paired-end runs |
| Split reads into donors | `preprocess demultiplex` | reads per well; wells with few reads are marked |
| Count known alleles | `search exact` | known alleles per donor |
| Find new alleles | `discover alleles` | donors that carry a sequence outside the database |
| Genotype donors | `analyze haplotype` | heterozygous genes per donor |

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

## When to use the command line instead

| In the browser | On the command line |
|---|---|
| All cores in a current browser; one thread in private windows of some browsers (the page says how many threads it has, beside its version). | All cores of the computer. |
| At most 4 GB of memory; a plate with many millions of reads will not fit. | The memory of the computer. |
| `--assign-with blast` is not offered, and `search genome` needs the genome as a file. | Everything. |
| Nothing is kept when the tab is closed. | Files in a folder, and a log of every run. |

For a first look, for teaching and for plates of ordinary size the browser
is enough. For routine work on many plates, [install the program](install.md).
