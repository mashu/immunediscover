# When a command stops

Before a command starts to work it looks at the files and settings it
was given. If something is wrong it stops at once, writes nothing, and
says what is wrong. A run that passes this check will not fail an hour
later because of a mistyped file name.

## Reading the message

```
error: 2 files cannot be used:
  - alleles.fa (reads of the plate): this is a FASTA file, but a table is expected here (tab-separated, column names in the first line). It should be the file written by `immunediscover preprocess demultiplex`.
  - plate.tsv.gz (known alleles): this is a table (columns: well, case, name, genomic_sequence), but a FASTA file is expected here (every sequence under a line like ">IGHV1-69*01").

The files may have been given in the wrong order. The order is:
  immunediscover discover alleles [OPTIONS] <READS> <ALLELES> <OUTPUT>

For more information, try 'immunediscover discover alleles --help'.
```

Every line about a file has three parts:

| Part | Example | Meaning |
|---|---|---|
| the file | `alleles.fa` | as it was written on the command line |
| what it was taken for | `(reads of the plate)` | the place it was given in |
| what is wrong | `this is a FASTA file, but a table is expected here` | what the file is and what the command needs |

All unusable files are listed together, so one run shows everything
there is to correct.

## What is checked

| Check | What the message says |
|---|---|
| The file exists | `there is no such file`, with the folder the command was started from |
| It is a file | `this is a folder, not a file` |
| It holds something | `the file is empty`; `the table has column names but no rows` |
| It is of the right kind | `this is a FASTA file, but a table is expected here`. Tables, FASTA and FASTQ files are told apart by their first lines, also when gzipped |
| It can be unpacked | `the file cannot be unpacked; it seems to be damaged` |
| A table has the needed columns | `the columns well, case are missing. The table has: ...` |
| A column named with an option exists | `there is no column 'allele_nmae'. Did you mean 'allele_name'?` |
| The result can be written | `the folder results does not exist; create it first`; `this is also an input file and would be overwritten`. The file that would be written counts, not the name as it was typed: for a `table` command `t.tsv` names the result `t.tsv.gz` |
| `table collect` reads tables and not its own result | `the pattern '*.tsv.gz' also names this file, and it is not a table written by table collect`; `the table already has a column 'file'`. The result of an earlier run that the pattern names is left out, and the command says so |
| A new column has a name of its own | `the table already has a column 'count', so the number of rows of every group cannot be written under this name` (`table count`); `--new-column: the table already has a column 'gene'` (`table transform`) |
| The index sheet says where every read belongs | `row 7 of the index sheet has the forward index 'ACG[AT]TCA', and '[' is no base`; `rows 3 and 15 of the index sheet have the same pair of indices`; `row 4 of the index sheet has a forward index but no reverse index` |
| A file of reads is given once | `this file of reads is given more than once, so every read of it would be counted more than once` |
| The name of the merged reads says what to write | `the ending of the name decides what is written. Use .fastq to keep the qualities or .fasta for the sequences alone` |
| BLAST is installed, when the legacy assignment is asked for (`--assign-with blast`) | `blastn: the program was not found`, with the way to go on without BLAST |

Tables saved by a spreadsheet program are read as they are, with or
without a byte-order mark and with either kind of line ending. A table
saved as "Unicode text" (UTF-16) is refused with the advice to save it
as tab-separated text.

## Settings

A value that makes no sense is refused with what is allowed:

```
error: invalid value '10%' for '--min-ratio <SHARE>': write it as a share without the % sign: 0.1
error: invalid value '-1' for '--read-border <BASES>': it must not be negative; give 0 or a larger whole number
error: unexpected argument '--min-cuont' found

  tip: a similar argument exists: '--min-count'
```

Shares are written as numbers between 0 and 1 (0.1 for 10 %), counts as
whole numbers. `NaN`, `inf` and numbers too large to be told apart
(`1e400`) are no numbers. A pattern (regular expression), a region of a
genome and the parts of the recombination signal are checked in the same
way, before any file is opened. An option name means the same and is
checked in the same way in every command that has it.

Settings that are each allowed but contradict each other are refused
in the same way, also before any file is opened:

```
error: --min-full-count (8) is larger than --min-count (5). The reads of a sequence with the same flanks are a part of all its reads, so --min-count would never take effect. Lower --min-full-count, or raise --min-count to at least 8
error: --reference-genes names IGHV3-23 and IGHV3-23*01, which both stand for the gene IGHV3-23. The columns of a reference are named after its gene (count_IGHV3-23_ratio), so the gene can be given once: name the gene, or one of its alleles
error: --absorb-max-share has no effect without --absorb-errors
```

A setting that is allowed in itself but fits nothing in the files is
refused too, with what the files hold. A mistyped name would otherwise
give a table without rows, or one in which nothing was kept, and no
word about why:

```
error: --gene-prefix IGK: none of the 3 allele names in IGHV.fasta starts with 'IGK' (the first is 'IGHV1-18*01'). The option names the genes whose reads are a donor's reads, as opposed to control genes. Give the text their names start with, or leave the option out to count every gene
error: heptamers.json: the heptamer 'CACAGT' of IGHV is not 7 bases long
error: No record of the genome belongs to chromosome 41, so nothing can be said about the candidates. It has the chromosomes 14, 15, and 1 record that belongs to no chromosome. Check --chromosome
```

The first two are found before any read is looked at. The last one
needs the genome, which is read as a stream; it comes when the genome
has been read, and no table is written.

## Faults inside a file

Some faults only show while a file is read. They are reported with the
place:

```
error: plate.tsv.gz: line 4812 has no sequence in the column genomic_sequence
error: run.fastq.gz: read 20311: sequence and qualities are of different length. The file may be incomplete or damaged, or it is not a FASTQ file
error: plate_R2.fastq.gz: the file ends after 1,204,518 reads, but plate_R1.fastq.gz has more. The two files must hold the two reads of the same pairs, in the same order; one of them may be incomplete, or they are not from the same run
```

When `preprocess merge-pairs` stops this way, the merged reads written so
far are removed: a file that holds only part of the reads would look like
a result.

Rows of a table with too few or too many fields do not stop a command.
They are read, and a warning names the file and the first such line.
(`table collect` stops at a row with more fields than the first line
names columns: the tables it puts together must have the same columns.)

A name must stand for one sequence, because results are reported by
name. A FASTA file of known alleles that breaks this is refused, and
`fasta merge` stops instead of writing such a file:

```
error: 1 name stands for different sequences, and a name must stand for one sequence: results are reported by name.
  - IGHV1-2*02: in IGHV.fasta and novel.fasta
Rename the records so that every sequence has a name of its own. Or give --prefer-last to keep of the records of one name only the last (a later file counts more), or --add-source-prefix to keep them all, each under the name of its file followed by its name
```

`table to-fasta` does not stop for this: it writes every sequence once
and gives each a name of its own, and a warning lists the names it
changed ([table to-fasta](commands.md#table-to-fasta)).

## Looking it up later

The error a run stopped on is also in the log, `immunediscover.log`, with
the command that was run ([the log](commands.md#the-log-of-what-was-run)).
On a terminal `error:` is shown in red and `warning:` in yellow.

## Exit status

For use in scripts:

| Status | Meaning |
|---|---|
| 0 | the command finished, or it printed its result until the program reading it stopped reading (see below) |
| 1 | it stopped: a file cannot be used, or the data does not allow a result |
| 2 | the command line itself is wrong: an unknown option, a missing argument, a value that is not allowed, or settings that contradict each other |

A command that prints its result (`fasta add-hash`, `fasta diff`)
ends quietly when the program reading it has had enough:
`immunediscover fasta add-hash IGHV.fasta | head -1` prints one line and
ends with status 0, and its log says `stopped printing after 0.1 s: the
output was read no further`. A command that writes files goes on when
nobody reads its messages any more (`... 2>&1 | head -1`): it writes its
result files, and its log has every message.
