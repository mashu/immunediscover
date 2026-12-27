# Getting started: from the sequencer to new alleles

This page leads through one whole analysis of a plate, step by step. Each
step says what to type, what you will see, and what to check before
going on. The example is a plate of heavy-chain V genes; D and J genes
follow the same steps ([at the end](#d-and-j-genes)).

You do not need to know programming. You need a terminal (on macOS the
program *Terminal*; on Linux any terminal) and the files listed below.
Nothing but immunediscover has to be installed.

## What you need

| You have | What it is | More |
|---|---|---|
| The reads of the plate | One FASTQ file, or two for a paired-end run (`..._R1_...` and `..._R2_...`). Files ending in `.gz` are used as they are; do not unpack them. | [Reads](inputs.md#reads-from-the-sequencer) |
| The index sheet | A small table that says which pair of index sequences marks which donor. You write it yourself, for example in a spreadsheet program, and save it as tab-separated text. | [Index sheet](inputs.md#index-sheet-which-indices-belong-to-which-donor) |
| The known alleles | A FASTA file per gene type (V, D, J) with names like `IGHV1-69*01`. | [Allele database](inputs.md#allele-database-fasta) |
| immunediscover | The program. | [Installing](install.md) |

## Before the first step

Put the files of the plate into one folder and go there in the terminal:

```
cd /path/to/plate1
```

Check that the program answers:

```
immunediscover --version
```

Three things that help along the way:

- Every command explains itself, with an example:
  `immunediscover discover alleles --help`.
- The Tab key completes commands and options once
  [completion is switched on](install.md#completing-commands-with-the-tab-key).
- If a command stops with `error:`, the message names the file or the
  setting and says what to correct. Nothing has been written at that
  point; correct it and run the command again
  ([when a command stops](errors.md)).

## The steps

```
1  merge the read pairs         plate_R1 + plate_R2  ─▶  plate.fastq.gz      (paired-end runs only)
2  sort the reads into donors   plate.fastq.gz       ─▶  demux.tsv.gz
3  known alleles per donor      demux.tsv.gz         ─▶  exact.tsv.gz
4  new alleles                  demux.tsv.gz         ─▶  novel.tsv.gz
5  check and export them        novel.tsv.gz         ─▶  novel.fasta
6  genotypes with the new ones  demux.tsv.gz         ─▶  genotypes.tsv
```

Each step writes a file that the next one reads. You can stop after any
step and go on another day.

## Step 1: merge the read pairs

*Only for paired-end runs. With one FASTQ file per plate, go to step 2.*

```
immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fastq.gz
```

A paired-end run reads every fragment from both ends. This step joins the
two reads of each pair into one read that covers the whole fragment
([how](merge-pairs.md)).

**What you see.** A chart of what became of the pairs, and a chart of the
lengths of the merged reads:

```
What became of the read pairs (1,204,518 pairs)
  merged                 █████████████████████████████████████▌  1,101,377  91.4 %
  no overlap found       █▍                                         41,062  3.4 %
  reads differ too much  ██                                         60,871  5.1 %
```

**Check before going on.**

- Most pairs are merged. If not, the report names the main reason;
  [reading the report](merge-pairs.md#reading-the-report) says what each
  reason means and what can be done.
- The merged reads have the length of your amplicons (indices and
  primers included).

## Step 2: sort the reads into donors

The index sheet has three columns, in this order, with these names in the
first line:

```
forward_index	reverse_index	donor
TTGGAAATAG	CAACGGGCAC	D1
ACCTGGTTCA	GGTACATTGC	D2
```

`donor` holds your name for the donor; it is carried into every later table.

```
immunediscover preprocess demultiplex plate.fastq.gz indices.tsv demux.tsv
```

Every read that starts with a forward index and ends with the reverse
index of the same row is given to that donor. The result is
`demux.tsv.gz`, a table with one row per read.

**What you see.** How many reads were given to a donor and what became
of the others, then a chart of the reads per donor, most reads first:

```
Of 1,101,377 reads, 1,041,902 (94.6 %) were given to a donor
  - 520,430 of these (49.9 %) carry their indices when read from their other end; they were turned round, so that all reads of the table lie one way
  - 21,440 (1.9 %) carry a pair of indices but are shorter than 200 bases (--min-length) and are left out
  - 38,035 (3.5 %) carry no pair of indices of the sheet; they are written to demux.tsv.unassigned.fastq.gz
```

**Check before going on.**

- Most reads are given to a donor. In a library with fragments in both
  directions about half of them lie the other way; they are turned round
  (the second line, which is missing where all lie one way). If more than
  half of the reads carry no pair of indices, a warning says so: check the
  sheet. The reads themselves are kept in `demux.tsv.unassigned.fastq.gz`.
- Every donor of the plate is in the chart. A donor that is missing got
  no reads at all: check its two index sequences in the sheet.
- Donors marked `low` have less than a tenth of the usual number of
  reads. Their wells probably failed, and their results will be weak;
  keep that in mind when you read the later tables.
- Reads shorter than 200 bases are dropped. If your amplicons are
  shorter, set `--min-length` a little below their length.
- No read is left out for its qualities. The table has a column
  `expected_errors` for every read, which steps 3 and 4 carry into their
  tables; `--max-expected-errors 1` keeps only reads that most likely
  hold no error
  ([expected errors](merge-pairs.md#expected-errors-of-a-read)).

`demux.tsv.wells.tsv` lists the reads per well, with the donor and the two
indices of each, if you want the numbers.

## Step 3: which known alleles does each donor carry?

```
immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V
```

Every allele of the database that occurs unchanged in the reads of a
donor is reported with its number of reads. `-g V` sets the thresholds
for V genes.

**What you see.** A chart of the reads per gene, all donors together, and
in how many donors each gene was found.

**Check before going on.**

- The genes amplify about alike. A gene far below the others points to
  its primers.
- In `exact.tsv.gz` (it opens in a spreadsheet program after unpacking,
  or with `zless -S exact.tsv.gz`) each donor has one or two alleles for
  most genes. `count` is the number of reads, `ratio` the reads relative
  to the best allele of the gene in the donor.

This table already is a result: the known alleles of every donor. The
next steps look for what the database does not hold.

## Step 4: find new alleles

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V
```

Every read is compared with the known alleles and given to the nearest
one. Sequences that differ from every known allele, and are supported by
enough reads in a donor, are reported next to the known alleles
([what happens, step by step](discover-alleles.md)). On a full plate this
step takes the longest; a line shows the progress and the time left.

**What you see.** A chart of how many sequences each threshold left, and
a line with the number of known alleles and of sequences that are not in
the database.

**How to read the result.** `novel.tsv.gz` has one row per sequence
found in a donor. Sort it by `allele_name`:

- A sequence of the database is a known allele: it has the name the
  database gives it, and `db_distance` is 0.
- A sequence that is **not in the database** has `db_distance` above 0,
  or, where its nearest allele holds bases that were not read (`N`), 0
  and another name than `nearest_allele`. It is named after its nearest allele, with `_S` and digits
  (`IGHV1-69*01_S1234`), and has the same name in every donor and every
  run. The name alone does not say that a sequence is new: databases
  hold names with `_S` as well.

For each such candidate, these columns tell most:

| Column | Look for |
|---|---|
| `db_distance` | Differences from the nearest known allele. Most new alleles are 1 to 3 away; 5 or more is often another gene. |
| `copies` | About 1 for an allele on one chromosome, about 2 on both. Far below 1 for errors of PCR or sequencing. |
| `evidence` | How unlikely an error is: 2 or more is strong, 0 is none. |
| `carriers` | Donors that carry it. An allele seen in several donors is easier to believe than one seen once. |
| `segregates` | `true` when some donors carry it and others do not, as alleles do. |
| `expected_errors_median` | How well its reads were read. Compare with the other sequences of the same donor: a clearly higher value means poorer reads ([how to read it](discover-alleles.md#how-well-a-sequence-was-read)). |

[The evidence columns](evidence.md) explains them with examples. Nothing
is removed by these columns: the choice of what to believe is yours.

The tables of steps 3 and 4 are built the same way: a column they share
has the same name and the same meaning in both
([Columns of the result tables](columns.md)).

## Step 5: check and export the candidates

Write the sequences that are not in the database, and were found in at
least two donors, to a FASTA file:

```
immunediscover table to-fasta novel.tsv.gz novel.fasta --not-in IGHV.fasta --min-donors 2
```

`--not-in IGHV.fasta` leaves out every sequence that the database
holds. The sequences are compared, not the names: a name with `_S` does
not say that a sequence is new, because databases hold such names as
well. Every sequence is written once and under a name of its own, so
the file can be added to the database in step 6
([table to-fasta](commands.md#table-to-fasta)).

Open `novel.fasta` and see whether the number of sequences is what you
expected from the table: the rows whose `allele_name` is not their
`nearest_allele`, counted by sequence. A sequence that one donor has is more
often an error than an allele, so `--min-donors 2` leaves it out. Where it is
an allele, that donor will look homozygous for the gene, with
[`copies`](commands.md#analyze-genotype) near 1; add the sequence by hand
when you are sure of it. If the command warns that a
sequence is not carried the way an allele is, it is probably a gene that
the database lacks; settle what it is before step 6
([table to-fasta](commands.md#table-to-fasta)).

Optionally, see where the candidates lie in the genome (chromosome 14
for the heavy chain). Only the regions with immunoglobulin genes are
fetched from the public genome, and nothing of yours is sent:

```
immunediscover search genome novel.tsv.gz located.tsv grch38
```

Every candidate gets the chromosome, the position and the number of
differences of its nearest place. With `--chromosome 14`, candidates whose nearest
place is on another chromosome are left out and listed in a second file
([search genome](commands.md#search-genome)).

## Step 6: genotypes with the new alleles

Add the new alleles to the database, and look for all of them again in
every donor:

```
immunediscover fasta merge IGHV.fasta novel.fasta IGHV_plus.fasta
immunediscover search exact demux.tsv.gz IGHV_plus.fasta exact_plus.tsv -g V
immunediscover analyze genotype exact_plus.tsv.gz genotypes.tsv
```

`fasta merge` takes the files to merge first and the result last. It
writes every sequence once, and stops when one name stands for two
different sequences, so `IGHV_plus.fasta` can be used as a database
([fasta merge](commands.md#fasta)). On a plate without new alleles
`novel.fasta` holds no sequence, and `IGHV_plus.fasta` holds the
alleles of `IGHV.fasta`.

`genotypes.tsv` has one row per donor and gene: `homozygous`,
`heterozygous`, `undecided` or `more than two alleles`, with the alleles
and their reads. `undecided` is a donor with one allele on so few reads
that a second one may have been missed.

## D and J genes

Repeat steps 3 to 6 with the D or the J database and `-g D` or `-g J`.
Steps 1 and 2 are done once per plate: `demux.tsv.gz` serves all gene
types.

```
immunediscover search exact demux.tsv.gz IGHJ.fasta exact_J.tsv -g J
immunediscover discover alleles demux.tsv.gz IGHJ.fasta novel_J.tsv -g J
```

`immunediscover discover alleles --show-presets` lists what `-g V`,
`-g D` and `-g J` set.

A plate holds the gene types that were amplified. Where the reads show
no allele of a database, both commands stop and say so ("none of the
database sequences occurs unchanged in any read", "No allele of
IGHJ.fasta can be searched"), and write no table: the example plate of
the web app, which holds V and D genes and no J genes, does this with
the J database.

## What is written, and where

| File | Written by | Keep it? |
|---|---|---|
| `plate.fastq.gz` | step 1 | Can be made again from R1 and R2. |
| `demux.tsv.gz`, `demux.tsv.wells.tsv` | step 2 | Needed by steps 3, 4 and 6. |
| `demux.tsv.unassigned.fastq.gz` | step 2 | The reads that carry no pair of indices. Only needed to find out why; can be deleted. |
| `exact.tsv.gz`, `novel.tsv.gz`, `novel.fasta`, `genotypes.tsv` | steps 3 to 6 | Your results. |
| `demux.tsv.run.tsv`, `exact.tsv.run.tsv`, … | steps 1 to 6 | Yes, with the results: the record of the run that wrote a result, with the checksum of every file it read and wrote. With it a step that is run a second time computes nothing ([a result that is already there](commands.md#a-result-that-is-already-there)). |
| `immunediscover.log` | every step | Yes, with the results: it records every command you ran, with its settings, every message and how it ended ([the log](commands.md#the-log-of-what-was-run)). |
| `.immunediscover/` | step 4 | Intermediate files. Deleting the folder is always safe. |

Most tables are written compressed, with `.gz` added to the name you give.

## If something is not as expected

| What you see | Where to look |
|---|---|
| A command stops with `error:` | [When a command stops](errors.md) |
| Few pairs are merged in step 1 | [Reading the report](merge-pairs.md#reading-the-report) |
| Many reads carry no pair of indices in step 2 | The warning of the command; [`preprocess demultiplex`](commands.md#preprocess-demultiplex) |
| A donor has no or few reads after step 2 | Its index sequences in the sheet; `demux.tsv.wells.tsv` |
| A known allele of a donor is missing after step 4, or there are too many candidates | [Troubleshooting](discover-alleles.md#troubleshooting) |
| You want another threshold or column | [All commands](commands.md) |

## Next

- [DNA from cell lines](cell-lines.md), if yours is not from blood or saliva
- [Input files](inputs.md)
- [Merging read pairs](merge-pairs.md)
- [`discover alleles` in depth](discover-alleles.md)
- [Columns of the result tables](columns.md)
- [The evidence columns](evidence.md)
- [All commands, options and output columns](commands.md)
