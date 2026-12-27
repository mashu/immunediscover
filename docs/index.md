# immunediscover: user guide

immunediscover finds the germline alleles of immune receptor genes (V, D
and J) in amplicon libraries made from genomic DNA, one plate of donors at
a time. It tells you which known alleles every donor carries, and which
sequences in your donors are not in the database yet.

```
R1 + R2 of a plate ──merge-pairs──▶ one read per fragment ──demultiplex──▶ reads per donor ──┬─ search exact ─────▶ known alleles per donor ──▶ genotypes
(paired-end runs)                   (or a single-end run)                                    └─ discover alleles ─▶ new alleles, with evidence
```

!!! tip "New here?"
    Start with [Getting started](getting-started.md): it runs the whole
    analysis once, from the FASTQ of a plate to a list of new alleles.
    Or try it [in the browser](web-app.md) first, with nothing to install.

| Page | Read it when |
|---|---|
| [Installing](install.md) | you do not have the program yet |
| [Getting started](getting-started.md) | you want to run the whole analysis once, from FASTQ to new alleles |
| [In the browser](web-app.md) | you want to try it, or run a plate, without installing anything |
| [Merging read pairs](merge-pairs.md) | your run is paired-end (two FASTQ files per plate) |
| [Input files](inputs.md) | you are preparing the files, or a command complains about a column |
| [Commands](commands.md) | you need an option or the meaning of an output column |
| [`discover alleles` in depth](discover-alleles.md) | you are looking for new alleles and need to choose thresholds |
| [Evidence](evidence.md) | you have a list of candidates and must decide which to believe |
| [DNA from cell lines](cell-lines.md) | your DNA is that of B cell lines, such as those of the 1000 Genomes Project, and not of blood or saliva |
| [For developers](developers.md) | you want to change the code, or to know how it is built and tested |

## The commands at a glance

| Command | What it does |
|---|---|
| `preprocess merge-pairs` | Joins the two reads of each pair of a paired-end run into one read. |
| `preprocess demultiplex` | Sorts the reads of a plate into donors. |
| `search exact` | Reports the known alleles each donor carries and how many reads support them. |
| `discover alleles` | Finds sequences that resemble known alleles without being in the database. |
| `discover dgenes` | Finds D genes by their recombination signals alone. |
| `search nearest` | Reports the most similar allele of every read, with its differences. |
| `search heptamer` | Finds where each V allele ends from the heptamer that follows it. |
| `search genome` | Finds where candidates lie in the genome: chromosome, position and differences. |
| `analyze chimera` | Tells which sequences are chimeras made while the DNA was amplified. |
| `analyze genotype` | Calls each donor homozygous or heterozygous for each gene. |
| `analyze haplotypes` | Works out which alleles of neighbouring genes are inherited together on one chromosome. |
| `table ...` | Joins, filters, sorts and exports tables. |
| `fasta ...` | Merges, compares and names FASTA files. |

## Words used in this guide

| Word | Meaning |
|---|---|
| donor, case | One individual. `case` is the column name. |
| well | One position of the plate; normally one donor. |
| allele | One sequence variant of a gene, named `GENE*NUMBER`. |
| database | Your FASTA file of known alleles. |
| new (novel) allele | A sequence close to a database allele but not identical to any; named `<nearest allele>_S<digits>`. |
| count | Number of reads supporting a sequence in a donor. |
| ratio | A count relative to the best allele of the same gene in the same donor. |
| flank, surroundings, context | The bases immediately before and after the allele in the read. |
| RSS | Recombination signal sequence next to a gene: heptamer, spacer, nonamer. |
| copies | Estimated number of copies of a sequence in a donor's genome (1 = one chromosome). |
| evidence | How unlikely it is that a sequence is an artifact; see [evidence](evidence.md). |
