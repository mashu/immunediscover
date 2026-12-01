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
